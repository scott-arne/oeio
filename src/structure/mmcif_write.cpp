/// \file mmcif_write.cpp
/// \brief Structure -> mmCIF text (spec 7.2): CIF 1.1 quoting, block layout,
/// patched carriers, the coordinate categories and oeio's private categories.
///
/// Rows of the owned and regenerated categories come from
/// mmcif_write_meta.cpp; this file merges them with Structure::extra_items and
/// extra_rows and prints them in the spec's category order.

#include "oeio/structure/mmcif_write.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <map>
#include <optional>
#include <set>
#include <sstream>

#include "cif_table.h"
#include "mmcif_carriers.h"
#include "mmcif_write_internal.h"
#include "pdb_format.h"
#include "pdb_records_internal.h"
#include "oeio/structure/pdb_records.h"

namespace oeio {
namespace structure {

namespace {

bool is_space(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }

bool is_null_marker(const std::string& v) { return v == "?" || v == "."; }

/// CIF 1.1 limits a data block code to 75 characters, and a line to 2048.
constexpr std::size_t MAX_BLOCK_CODE = 75;
constexpr std::size_t MAX_LINE = 2048;

/// gemmi (like CIF 1.1) ends a quoted string at the quote followed by
/// whitespace or a comment, so such a pair inside the value forbids that quote.
bool quote_breaks(const std::string& value, char quote) {
    for (std::size_t i = 0; i + 1 < value.size(); ++i) {
        if (value[i] == quote && (is_space(value[i + 1]) || value[i + 1] == '#')) return true;
    }
    return false;
}

bool reserved_word(const std::string& value) {
    const std::string v = lower(value);
    return v.rfind("data_", 0) == 0 || v.rfind("save_", 0) == 0 || v == "loop_" || v == "global_" ||
           v == "stop_" || v == "?" || v == ".";
}

std::string text_field(const std::string& value) { return "\n;" + value + "\n;"; }

/// A value whose later line starts with ';' would end a text field early. A
/// lone CR counts as a line end too, as CIF 1.1 readers may take it as one. A
/// trailing CR cannot survive a text field: gemmi takes "\r\n;" as the
/// terminator and drops it.
void check_representable(const std::string& value, const std::string& item) {
    for (std::size_t pos = value.find_first_of("\n\r"); pos != std::string::npos;
         pos = value.find_first_of("\n\r", pos + 1)) {
        if (pos + 1 < value.size() && value[pos + 1] == ';') {
            throw FormatError("oeio: mmCIF: value of " + item +
                              " cannot be written in CIF 1.1 (a line after the first starts with ';')");
        }
    }
    if (!value.empty() && value.back() == '\r') {
        throw FormatError("oeio: mmCIF: value of " + item +
                          " cannot be written in CIF 1.1 (it ends with a carriage return)");
    }
}

/// A quoted form even for values that could be bare, so leading and trailing
/// spaces survive (used for `_oeio_pdb_record.value`).
std::string always_quoted(const std::string& value, const std::string& item) {
    check_representable(value, item);
    if (value.find_first_of("\n\r") != std::string::npos || value.size() + 2 > MAX_LINE) return text_field(value);
    if (!quote_breaks(value, '\'')) return "'" + value + "'";
    if (!quote_breaks(value, '"')) return "\"" + value + "\"";
    return text_field(value);
}

std::string token_of(const Cell& cell, const std::string& item) {
    switch (cell.kind) {
        case Cell::ABSENT: return "?";
        case Cell::RAW: return raw_token(cell.text, item);
        case Cell::TEXT: break;
    }
    return cif_quote(cell.text, item);
}

/// Key the reader filed the row's extra items under, for categories not keyed
/// by identity_keys; the builders spell key items exactly as the carrier
/// table does.
std::string join_key(const Row& row, const std::vector<const char*>& key_items) {
    std::vector<std::string> values;
    for (const char* key_item : key_items) {
        std::string value;
        for (const auto& item : row) {
            if (item.first == key_item) value = item.second.text;
        }
        values.push_back(value);
    }
    return compose_key(values);
}

/// An extra item replaces the derived value of the same item; a filed null
/// does so only when a null reads back as the model's value. Items outside the
/// carrier's modelled set follow the modelled ones in the extra items' order
/// (the reader's filing order), then any the model derives on its own.
void merge_extra(Row& row, const std::vector<std::pair<std::string, std::string>>& extra,
                 const std::set<std::string>& modelled) {
    std::vector<std::string> names;
    std::vector<std::size_t> rank;
    for (const auto& item : row) {
        names.push_back(lower(item.first));
        rank.push_back(modelled.count(names.back()) != 0 ? 0 : 2 * (extra.size() + 1));
    }
    for (std::size_t e = 0; e < extra.size(); ++e) {
        const auto& item = extra[e];
        const std::string name = lower(item.first);
        const auto it = std::find(names.begin(), names.end(), name);
        if (it == names.end()) {
            row.emplace_back(item.first, Cell::raw(item.second));
            names.push_back(name);
            rank.push_back(e + 1);
            continue;
        }
        const std::size_t i = static_cast<std::size_t>(it - names.begin());
        if (rank[i] != 0) rank[i] = e + 1;
        Cell& cell = row[i].second;
        if (!(is_null_marker(item.second) && !cell.null_equiv)) cell = Cell::raw(item.second);
    }
    std::vector<std::size_t> order(row.size());
    for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return rank[a] < rank[b]; });
    Row sorted;
    for (std::size_t i : order) sorted.push_back(std::move(row[i]));
    row = std::move(sorted);
}

/// Rows of a position-numbered category keep the ids filed for them; a row
/// numbered by position here (no filed id: an element added, or edited out
/// of its identity) takes the next number its id's prefix has free, so it
/// cannot repeat an id written for another row ("disulf2" -> "disulf5").
void keep_ids_unique(std::vector<Row>& rows, const std::string& id_item) {
    const auto id_cell = [&id_item](Row& row) -> Cell* {
        for (auto& item : row) {
            if (lower(item.first) == lower(id_item)) return &item.second;
        }
        return nullptr;
    };
    std::set<std::string> taken;
    for (Row& row : rows) {
        const Cell* cell = id_cell(row);
        if (cell != nullptr && cell->kind == Cell::RAW) taken.insert(raw_literal(cell->text));
    }
    for (Row& row : rows) {
        Cell* cell = id_cell(row);
        if (cell == nullptr || cell->kind != Cell::TEXT) continue;
        if (taken.insert(cell->text).second) continue;
        const std::size_t digits = cell->text.find_last_not_of("0123456789") + 1;
        const std::string prefix = cell->text.substr(0, digits);
        long n = digits < cell->text.size() ? std::strtol(cell->text.c_str() + digits, nullptr, 10) : 1;
        do {
            ++n;
        } while (!taken.insert(prefix + std::to_string(n)).second);
        cell->text = prefix + std::to_string(n);
    }
}

/// \p source_items, when given, are the columns the source loop had (known
/// from its kept-whole rows): a column outside them whose every value reads
/// back the same as a null (reader defaults) is left out, so those rows do not
/// gain items they never had.
OutTable build_table(const std::string& category, const std::vector<Row>& rows,
                     const std::set<std::string>* source_items = nullptr) {
    std::vector<std::string> columns;
    std::map<std::string, std::size_t> index;    // lower-cased item -> column
    std::map<std::string, std::size_t> spelled;  // item as written in a row -> column
    std::vector<bool> has_value, needed;
    for (const Row& row : rows) {
        for (const auto& item : row) {
            // Rows repeat the same spellings, so each is lower-cased once.
            auto known = spelled.find(item.first);
            if (known == spelled.end()) {
                const std::string key = lower(item.first);
                auto it = index.find(key);
                if (it == index.end()) {
                    it = index.emplace(key, columns.size()).first;
                    columns.push_back(item.first);
                    has_value.push_back(false);
                    needed.push_back(source_items == nullptr || source_items->count(key) != 0);
                }
                known = spelled.emplace(item.first, it->second).first;
            }
            const std::size_t c = known->second;
            const Cell& cell = item.second;
            if (cell.kind != Cell::ABSENT) has_value[c] = true;
            if (cell.kind == Cell::RAW || (cell.kind == Cell::TEXT && !cell.null_equiv)) needed[c] = true;
        }
    }
    for (std::size_t c = 0; c < columns.size(); ++c) has_value[c] = has_value[c] && needed[c];
    OutTable table;
    table.name = category;
    std::vector<std::size_t> kept;
    for (std::size_t c = 0; c < columns.size(); ++c) {
        if (!has_value[c]) continue;
        kept.push_back(c);
        table.items.push_back(columns[c]);
    }
    if (kept.empty()) return table;
    // The full tag only names the item in token_of's errors; built once per column.
    std::vector<std::string> tags(columns.size());
    for (std::size_t c : kept) tags[c] = category + "." + columns[c];
    for (const Row& row : rows) {
        std::vector<const Cell*> cells(columns.size(), nullptr);
        for (const auto& item : row) cells[spelled.at(item.first)] = &item.second;
        std::vector<std::string> tokens;
        tokens.reserve(kept.size());
        for (std::size_t c : kept) tokens.push_back(cells[c] ? token_of(*cells[c], tags[c]) : "?");
        table.rows.push_back(std::move(tokens));
    }
    return table;
}

OutTable raw_table(const RawCategory& raw) {
    OutTable table;
    table.name = raw.name;
    table.items = raw.items;
    for (const auto& values : raw.rows) {
        std::vector<std::string> tokens;
        for (std::size_t i = 0; i < raw.items.size(); ++i) {
            tokens.push_back(i < values.size() ? raw_token(values[i], raw.name + "." + raw.items[i]) : "?");
        }
        table.rows.push_back(std::move(tokens));
    }
    return table;
}

/// Tokens are at most MAX_LINE long or text fields (cif_quote), so starting
/// a new line before a token that would overflow the current one keeps every
/// line but a text field's within CIF 1.1's limit.
void print_table(std::ostream& out, const OutTable& t) {
    if (t.rows.empty() || t.items.empty()) return;
    if (t.rows.size() == 1) {
        std::size_t width = 0;
        for (const std::string& item : t.items) width = std::max(width, t.name.size() + 1 + item.size());
        for (std::size_t i = 0; i < t.items.size(); ++i) {
            const std::string tag = t.name + "." + t.items[i];
            // A text field starts on its own line; padding would only trail.
            const std::string& value = t.rows[0][i];
            std::string gap(width - tag.size() + 1, ' ');
            if (value[0] == '\n') {
                gap.clear();
            } else if (tag.size() + gap.size() + value.size() > MAX_LINE) {
                gap = "\n";
            }
            out << tag << gap << value << '\n';
        }
    } else {
        out << "loop_\n";
        for (const std::string& item : t.items) out << t.name << '.' << item << '\n';
        for (const auto& row : t.rows) {
            std::size_t line = 0;  // characters on the current line
            for (std::size_t i = 0; i < row.size(); ++i) {
                const std::string& token = row[i];
                if (token[0] == '\n') {
                    out << token;
                    line = 1;  // the closing ';'
                } else if (i > 0 && line + 1 + token.size() > MAX_LINE) {
                    out << '\n' << token;
                    line = token.size();
                } else {
                    out << (i == 0 ? "" : " ") << token;
                    line += (i == 0 ? 0 : 1) + token.size();
                }
            }
            out << '\n';
        }
    }
    out << "#\n";
}

// --- patched carriers (spec 6.1) ----------------------------------------------------

RawCategory* find_raw(std::vector<RawCategory>& cats, const std::string& name) {
    for (RawCategory& c : cats) {
        if (lower(c.name) == lower(name)) return &c;
    }
    return nullptr;
}

int item_index(const RawCategory& c, const std::string& item) {
    for (std::size_t i = 0; i < c.items.size(); ++i) {
        if (lower(c.items[i]) == lower(item)) return static_cast<int>(i);
    }
    return -1;
}

/// Raw value of \p item in the first row, or nullptr.
const std::string* first_value(const RawCategory* c, const std::string& item) {
    if (c == nullptr || c->rows.empty()) return nullptr;
    const int i = item_index(*c, item);
    if (i < 0 || static_cast<std::size_t>(i) >= c->rows[0].size()) return nullptr;
    return &c->rows[0][static_cast<std::size_t>(i)];
}

/// Sets \p item of the first row, adding the column (`?` in later rows).
void set_first(RawCategory& c, const std::string& item, const std::string& value) {
    int i = item_index(c, item);
    if (i < 0) {
        c.items.push_back(item);
        for (auto& row : c.rows) row.resize(c.items.size(), "?");
        i = static_cast<int>(c.items.size()) - 1;
    }
    c.rows[0].resize(c.items.size(), "?");
    c.rows[0][static_cast<std::size_t>(i)] = value;
}

bool parses_to(const std::string* raw, double value) {
    if (raw == nullptr || is_null_marker(*raw) || raw->empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(raw->c_str(), &end);
    return end == raw->c_str() + raw->size() && v == value;
}

/// HEADER date and REMARK 2 resolution: the carrier the reader takes the value
/// from is set only when it would not read back the model's value, so equal
/// raw text ("1.50" for 1.5) is kept; without a model value the items become
/// `?`; a carrier is created only for a model value with none present.
void patch_categories(const Structure& s, std::vector<RawCategory>& cats, std::vector<RawCategory>& created) {
    const Metadata& m = s.meta;
    const std::string entry = entry_key(m).empty() ? "?" : literal_raw(entry_key(m));

    const char* DATE = "recvd_initial_deposition_date";
    RawCategory* status = find_raw(cats, "_pdbx_database_status");
    if (status != nullptr && !status->rows.empty()) {
        const std::string* now = first_value(status, DATE);
        if (!m.deposition_date.empty()) {
            const std::string date = literal_raw(m.deposition_date);
            if (now == nullptr || *now != date) set_first(*status, DATE, date);
        } else if (now != nullptr && !is_null_marker(*now)) {
            set_first(*status, DATE, "?");
        }
    } else if (!m.deposition_date.empty()) {
        created.push_back({"_pdbx_database_status", {"entry_id", DATE}, {{entry, literal_raw(m.deposition_date)}}});
    }

    const std::pair<const char*, const char*> CARRIERS[] = {
        {"_refine", "ls_d_res_high"}, {"_reflns", "d_resolution_high"}, {"_em_3d_reconstruction", "resolution"}};
    std::vector<RawCategory*> found;
    const std::string* read_back = nullptr;
    for (const auto& c : CARRIERS) {
        RawCategory* raw = find_raw(cats, c.first);
        found.push_back(raw != nullptr && !raw->rows.empty() ? raw : nullptr);
        const std::string* v = first_value(found.back(), c.second);
        if (read_back == nullptr && v != nullptr && !is_null_marker(*v)) read_back = v;
    }
    if (m.resolution) {
        if (parses_to(read_back, *m.resolution)) return;
        for (std::size_t i = 0; i < found.size(); ++i) {
            if (found[i] == nullptr) continue;
            set_first(*found[i], CARRIERS[i].second, format_real(*m.resolution));
            return;
        }
        created.push_back({"_refine",
                           {"entry_id", "pdbx_refine_id", "ls_d_res_high"},
                           {{entry, m.methods.empty() ? "?" : literal_raw(m.methods[0]), format_real(*m.resolution)}}});
    } else {
        for (std::size_t i = 0; i < found.size(); ++i) {
            const std::string* v = first_value(found[i], CARRIERS[i].second);
            if (v != nullptr && !is_null_marker(*v)) set_first(*found[i], CARRIERS[i].second, "?");
        }
    }
}

/// \brief `_pdbx_branch_scheme`, one row per residue of a branched entity in
/// models[0], in atom order, as `_pdbx_nonpoly_scheme` is regenerated.
///
/// wwPDB puts a residue's `_atom_site` author chain, component and number in
/// pdb_asym_id, pdb_mon_id and pdb_seq_num; auth_* hold the depositor's own
/// numbering, which a remediated entry keeps apart (1A14: pdb A MAN 4, auth
/// N MAN 200). The category passes through raw, so a row still describing
/// one of the residues keeps every value the model does not hold: the row
/// whose pdb_* or auth_* name the residue. The convention that names more
/// residues is tried first, then the one keeping more rows in source order,
/// pdb_* on a full tie, so a source that keeps the coordinates in auth_* is
/// not matched through its label-style pdb_*. Rows are found by component only
/// for a subchain renumbered as a whole: none of its residues or rows match
/// by name, and its residues in atom order have its rows' components in
/// source order, so they pair in order. Otherwise a residue found by neither
/// name is new, never heir to a deleted residue's row and its depositor
/// auth_* (a renumbered subchain pairs by component, above). A residue
/// renumbered to a number that another row, not already taken, names with
/// the residue's own chain and component takes that row by name, so two
/// residues of one component that trade numbers keep each other's auth_*
/// (spec 7.2, known limit). The residue then sets the subchain, entity and
/// component. A row found by pdb_* keeps its auth_*, the depositor's. A row
/// found by component names none of the residue's values, so the residue
/// sets its pdb_*; it keeps its auth_* only when the source held them apart
/// from pdb_* (a remediated row), and otherwise the residue sets them too, so
/// equal pdb_* and auth_* stay equal. Any other row takes the residue's
/// values in auth_*. A subchain whose residues are its source rows one to
/// one in order, each found by name, keeps those rows exactly, num included
/// (spec 10.1); any other subchain numbers its rows 1..n. A residue without
/// a row gets wwPDB's values: its author chain, component and number in both
/// pdb_* and auth_*, hetero `n`. Rows of deleted residues go, and so does a
/// category left without rows.
void regenerate_branch_scheme(const Structure& s, std::vector<RawCategory>& cats,
                              std::vector<RawCategory>& created) {
    if (s.models.empty()) return;
    std::set<std::string> branched;
    for (const Entity& e : s.entities) {
        if (lower(e.type) == "branched") branched.insert(e.id);
    }
    std::vector<std::pair<const Chain*, const Residue*>> residues;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (branched.count(r.entity_id) != 0 && !r.label_asym_id.empty()) residues.emplace_back(&c, &r);
        }
    }
    RawCategory* raw = find_raw(cats, "_pdbx_branch_scheme");
    if (raw == nullptr && residues.empty()) return;

    RawCategory out;
    out.name = raw != nullptr ? raw->name : "_pdbx_branch_scheme";
    if (raw != nullptr) out.items = raw->items;
    for (const char* item : {"asym_id", "entity_id", "mon_id", "num", "pdb_asym_id", "pdb_mon_id", "pdb_seq_num",
                             "auth_asym_id", "auth_mon_id", "auth_seq_num", "hetero"}) {
        if (item_index(out, item) < 0) out.items.push_back(item);
    }
    // The string a cell stands for, to compare with the model's text.
    const auto value = [](const RawCategory& c, const std::vector<std::string>& row, const char* item) {
        const int i = item_index(c, item);
        return i >= 0 && static_cast<std::size_t>(i) < row.size() ? raw_literal(row[static_cast<std::size_t>(i)])
                                                                   : std::string();
    };
    const auto mon_id = [](const Residue& r) { return r.label_comp_id.empty() ? r.name : r.label_comp_id; };

    const std::size_t source_rows = raw != nullptr ? raw->rows.size() : 0;
    std::vector<bool> used(source_rows, false);
    std::vector<std::optional<std::size_t>> match(residues.size());
    // How each residue found its row, which decides what the row keeps.
    enum class Found { NONE, BY_PDB, BY_AUTH, BY_COMPONENT };
    std::vector<Found> found(residues.size(), Found::NONE);
    const auto pass = [&](Found how, auto&& same) {
        for (std::size_t i = 0; i < residues.size(); ++i) {
            if (match[i]) continue;
            for (std::size_t row = 0; row < source_rows; ++row) {
                if (used[row] || !same(*residues[i].first, *residues[i].second, raw->rows[row])) continue;
                used[row] = true;
                match[i] = row;
                found[i] = how;
                break;
            }
        }
    };
    const auto names = [&](const char* asym, const char* mon, const char* seq) {
        return [&value, &raw, asym, mon, seq](const Chain& c, const Residue& r, const std::vector<std::string>& row) {
            return value(*raw, row, asym) == c.auth_id && value(*raw, row, seq) == std::to_string(r.seq_num) &&
                   value(*raw, row, mon) == r.name;
        };
    };
    const auto by_pdb = names("pdb_asym_id", "pdb_mon_id", "pdb_seq_num");
    const auto by_auth = names("auth_asym_id", "auth_mon_id", "auth_seq_num");

    std::map<std::string, std::vector<std::size_t>> source_order;
    for (std::size_t row = 0; row < source_rows; ++row) {
        source_order[value(*raw, raw->rows[row], "asym_id")].push_back(row);
    }
    // spec 10.2: a convention's score is its name pass run alone, then undone:
    // (residues matched, residues whose row is the k-th source row of their
    // subchain while they are its k-th residue in atom order).
    const auto score = [&](Found how, auto&& same) {
        pass(how, same);
        std::pair<std::size_t, std::size_t> matched{0, 0};
        std::map<std::string, std::size_t> seen;
        for (std::size_t i = 0; i < residues.size(); ++i) {
            const std::string& asym = residues[i].second->label_asym_id;
            const std::size_t k = seen[asym]++;
            if (!match[i]) continue;
            ++matched.first;
            const auto rows = source_order.find(asym);
            if (rows != source_order.end() && k < rows->second.size() && rows->second[k] == *match[i]) {
                ++matched.second;
            }
        }
        used.assign(source_rows, false);
        match.assign(residues.size(), std::nullopt);
        found.assign(residues.size(), Found::NONE);
        return matched;
    };
    if (score(Found::BY_AUTH, by_auth) > score(Found::BY_PDB, by_pdb)) {
        pass(Found::BY_AUTH, by_auth);
        pass(Found::BY_PDB, by_pdb);
    } else {
        pass(Found::BY_PDB, by_pdb);
        pass(Found::BY_AUTH, by_auth);
    }

    // Rows found by component. A row's subchain and component alone cannot
    // tell a renumbered residue from a deleted one replaced by another of the
    // same component, and taking the row would hand the new residue the
    // deleted one's depositor auth_*. So they pair only when the whole
    // subchain was renumbered: none of its residues or rows matched by name,
    // and its residues in atom order have its rows' components in source
    // order. Any other unnamed residue gets a new row.
    std::set<std::string> named;
    std::map<std::string, std::vector<std::size_t>> unnamed;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const std::string& asym = residues[i].second->label_asym_id;
        if (match[i]) {
            named.insert(asym);
        } else {
            unnamed[asym].push_back(i);
        }
    }
    for (std::size_t row = 0; row < source_rows; ++row) {
        if (used[row]) named.insert(value(*raw, raw->rows[row], "asym_id"));
    }
    for (const auto& [asym, members] : unnamed) {
        const std::vector<std::size_t>& rows = source_order[asym];
        if (named.count(asym) != 0 || rows.size() != members.size()) continue;
        bool same_components = true;
        for (std::size_t k = 0; k < rows.size() && same_components; ++k) {
            same_components = value(*raw, raw->rows[rows[k]], "mon_id") == mon_id(*residues[members[k]].second);
        }
        if (!same_components) continue;
        for (std::size_t k = 0; k < rows.size(); ++k) {
            used[rows[k]] = true;
            match[members[k]] = rows[k];
            found[members[k]] = Found::BY_COMPONENT;
        }
    }

    // A subchain is edited when a residue was added or renumbered, or its
    // found rows, in atom order, are not its source rows in source order (a
    // deletion or a move).
    std::map<std::string, std::vector<std::size_t>> atom_order;
    std::set<std::string> edited;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const std::string& asym = residues[i].second->label_asym_id;
        if (found[i] == Found::BY_PDB || found[i] == Found::BY_AUTH) {
            atom_order[asym].push_back(*match[i]);
        } else {
            edited.insert(asym);
        }
    }
    for (const auto& [asym, rows] : atom_order) {
        if (rows != source_order[asym]) edited.insert(asym);
    }

    std::map<std::string, long> last_num;
    for (std::size_t i = 0; i < residues.size(); ++i) {
        const auto& [c, r] = residues[i];
        std::vector<std::string> row(out.items.size(), "?");
        const bool kept = match[i].has_value();
        const auto put = [&out, &row, &value, kept](const char* item, const std::string& v) {
            // A kept row rewrites only a changed value, so an unedited row stays exact.
            if (kept && value(out, row, item) == v) return;
            row[static_cast<std::size_t>(item_index(out, item))] = literal_raw(v);
        };
        // A row found by component kept no name of its residue, so its pdb_*
        // are stale; its auth_* are the depositor's only if the source held
        // them apart from pdb_*.
        bool depositor_auth = found[i] == Found::BY_PDB;
        if (kept) {
            const std::vector<std::string>& src = raw->rows[*match[i]];
            std::copy(src.begin(), src.begin() + static_cast<std::ptrdiff_t>(std::min(src.size(), row.size())),
                      row.begin());
            if (found[i] == Found::BY_COMPONENT) {
                depositor_auth = value(*raw, src, "auth_asym_id") != value(*raw, src, "pdb_asym_id") ||
                                 value(*raw, src, "auth_mon_id") != value(*raw, src, "pdb_mon_id") ||
                                 value(*raw, src, "auth_seq_num") != value(*raw, src, "pdb_seq_num");
            }
        } else {
            put("hetero", "n");
        }
        if (!kept || found[i] == Found::BY_COMPONENT) {
            put("pdb_asym_id", c->auth_id);
            put("pdb_mon_id", r->name);
            put("pdb_seq_num", std::to_string(r->seq_num));
        }
        if (edited.count(r->label_asym_id) != 0) put("num", std::to_string(++last_num[r->label_asym_id]));
        put("asym_id", r->label_asym_id);
        put("entity_id", r->entity_id);
        put("mon_id", mon_id(*r));
        if (!depositor_auth) {
            put("auth_asym_id", c->auth_id);
            put("auth_mon_id", r->name);
            put("auth_seq_num", std::to_string(r->seq_num));
        }
        out.rows.push_back(std::move(row));
    }

    if (raw == nullptr) {
        created.push_back(std::move(out));
    } else if (out.rows.empty()) {
        cats.erase(cats.begin() + (raw - cats.data()));
    } else {
        *raw = std::move(out);
    }
}

// --- coordinates ------------------------------------------------------------------------

std::string name_token(const std::string& value, const std::string& tag) {
    return value.empty() ? "?" : cif_quote(value, tag);
}

/// `_atom_site.id` of every atom of \p m in writing order: the serials, or
/// 1..n when the model has bonds and its serials repeat, since each
/// `_oeio_bond` row must name exactly one atom.
std::vector<int> written_ids(const Model& m) {
    std::vector<int> ids;
    for (const Chain& c : m.chains) {
        for (const Residue& r : c.residues) {
            for (const Atom& a : r.atoms) ids.push_back(a.serial);
        }
    }
    if (m.bonds.empty()) return ids;
    std::vector<int> sorted = ids;
    std::sort(sorted.begin(), sorted.end());
    if (std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end()) return ids;
    for (std::size_t i = 0; i < ids.size(); ++i) ids[i] = static_cast<int>(i) + 1;
    return ids;
}

void write_atom_site(const Structure& s, std::ostream& out) {
    bool any = false;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) any = any || !r.atoms.empty();
        }
    }
    if (!any) return;
    // Item names for cif_quote's errors, built once rather than per atom.
    const std::string AUTH_COMP = "_atom_site.auth_comp_id";
    const std::string LABEL_COMP = "_atom_site.label_comp_id";
    const std::string LABEL_ASYM = "_atom_site.label_asym_id";
    const std::string LABEL_ENTITY = "_atom_site.label_entity_id";
    const std::string INS_CODE = "_atom_site.pdbx_PDB_ins_code";
    const std::string LABEL_ATOM = "_atom_site.label_atom_id";
    const std::string TYPE_SYMBOL = "_atom_site.type_symbol";
    const std::string ALT_ID = "_atom_site.label_alt_id";
    const std::string AUTH_ASYM = "_atom_site.auth_asym_id";
    static const char* const COLUMNS[] = {
        "group_PDB",       "id",           "type_symbol",       "label_atom_id",  "label_alt_id",
        "label_comp_id",   "label_asym_id", "label_entity_id",  "label_seq_id",   "pdbx_PDB_ins_code",
        "Cartn_x",         "Cartn_y",      "Cartn_z",           "occupancy",      "B_iso_or_equiv",
        "pdbx_formal_charge", "auth_seq_id", "auth_comp_id",    "auth_asym_id",   "auth_atom_id",
        "pdbx_PDB_model_num"};
    out << "loop_\n";
    for (const char* c : COLUMNS) out << "_atom_site." << c << '\n';
    char numbers[160];
    for (const Model& m : s.models) {
        const int model_number = std::max(m.number, 1);
        const std::vector<int> ids = written_ids(m);
        std::size_t next = 0;
        for (const Chain& c : m.chains) {
            // A blank PDB chain id is an empty value, not a null: the reader
            // takes label_asym_id for a null auth_asym_id.
            const std::string chain = cif_quote(c.auth_id, "_atom_site.auth_asym_id");
            for (const Residue& r : c.residues) {
                const std::string comp = name_token(r.name, AUTH_COMP);
                const std::string label_comp = name_token(r.label_comp_id, LABEL_COMP);
                const std::string asym = name_token(r.label_asym_id, LABEL_ASYM);
                const std::string entity = name_token(r.entity_id, LABEL_ENTITY);
                const std::string seq = r.label_seq_id ? std::to_string(*r.label_seq_id) : ".";
                const std::string icode = r.icode == ' ' ? "?" : name_token(std::string(1, r.icode), INS_CODE);
                for (const Atom& a : r.atoms) {
                    const std::string name = name_token(a.name, LABEL_ATOM);
                    const std::string label =
                        a.label_name.empty() ? name : name_token(a.label_name, LABEL_ATOM);
                    out << (r.het ? "HETATM" : "ATOM") << ' ' << ids[next++] << ' '
                        << name_token(a.element, TYPE_SYMBOL) << ' ' << label << ' '
                        << (a.alt_loc == ' ' ? "." : name_token(std::string(1, a.alt_loc), ALT_ID)) << ' '
                        << label_comp << ' ' << asym << ' ' << entity << ' ' << seq << ' ' << icode << ' ';
                    // "nan" and "inf" would print, but oeio's reader rejects
                    // them, so the write would succeed into an unreadable file.
                    const double values[] = {a.xyz.x, a.xyz.y, a.xyz.z, a.occupancy, a.b_iso};
                    static const char* const NAMES[] = {"Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
                                                        "B_iso_or_equiv"};
                    for (int k = 0; k < 5; ++k) {
                        if (!std::isfinite(values[k])) {
                            throw FormatError("oeio: mmCIF: atom " + a.name + " of " + r.name + " " + c.auth_id +
                                              std::to_string(r.seq_num) +
                                              (r.icode == ' ' ? "" : std::string(1, r.icode)) +
                                              " has a non-finite " + NAMES[k]);
                        }
                    }
                    std::snprintf(numbers, sizeof numbers, "%.3f %.3f %.3f %.2f %.2f", a.xyz.x, a.xyz.y,
                                  a.xyz.z, a.occupancy, a.b_iso);
                    out << numbers << ' ' << (a.charge ? std::to_string(*a.charge) : "?") << ' ' << r.seq_num
                        << ' ' << comp << ' ' << chain << ' ' << name << ' ' << model_number << '\n';
                }
            }
        }
    }
    out << "#\n";
}

// --- oeio private categories ---------------------------------------------------------------

/// \brief The name after `data_`, a valid CIF 1.1 block code: a byte that is
/// not printable ASCII (blanks, control and non-ASCII bytes) becomes '_', the
/// name is cut at 75 characters, and an empty name is "molecule". It is the
/// reader's block name, so the title check uses it too.
std::string printed_block_name(const Structure& s) {
    std::string name = s.block_name.substr(0, MAX_BLOCK_CODE);
    for (char& c : name) {
        if (static_cast<unsigned char>(c) < '!' || static_cast<unsigned char>(c) > '~') c = '_';
    }
    return name.empty() ? "molecule" : name;
}

/// The values a reader takes for \p item from the rows of \p t: tokens
/// unquoted, empty for a null; no values for a missing column.
std::vector<std::string> written_values(const OutTable& t, const std::string& item) {
    std::vector<std::string> values;
    for (std::size_t i = 0; i < t.items.size(); ++i) {
        if (lower(t.items[i]) != lower(item)) continue;
        for (const std::vector<std::string>& row : t.rows) {
            const std::string& token = row[i];
            // text_field puts the field on a line of its own.
            values.push_back(is_null_marker(token) ? std::string()
                                                   : gemmi::cif::as_string(token[0] == '\n' ? token.substr(1) : token));
        }
        break;
    }
    return values;
}

/// The value a reader takes for \p item from \p t: row 0's token unquoted,
/// empty for a null or a missing column.
std::string written_value(const OutTable& t, const std::string& item) {
    const std::vector<std::string> values = written_values(t, item);
    return values.empty() ? std::string() : values[0];
}

/// The header values a reader of the written block takes, for the title
/// check: owned rows can carry extra items overriding the model's.
struct WrittenHeader {
    std::string block_name;  ///< printed after `data_` (printed_block_name)
    std::string entry_id;    ///< `_entry.id`
    std::string title;       ///< `_struct.title`
};

/// \param conn_ids the `_struct_conn.id` written for each connection, in order.
/// \param assembly_gens the `_pdbx_struct_assembly_gen` table as written; its
/// first rows are the generators of Structure::assemblies, in order.
void write_private(const Structure& s, const WrittenHeader& header, const std::vector<std::string>& conn_ids,
                   const OutTable& assembly_gens, std::ostream& out) {
    OutTable st{"_oeio_structure", {}, {{}}};
    if (s.meta.model_numbers_explicit) {
        st.items.push_back("model_numbers_explicit");
        st.rows[0].push_back("yes");
    }
    // The reader upper-cases free text for the PDB view unless told the text
    // came verbatim from PDB records.
    if (!s.meta.pdb_text_upper) {
        st.items.push_back("pdb_text_verbatim");
        st.rows[0].push_back("yes");
    }
    // The reader derives a COMPND CHAIN token from every polymer's strand ids,
    // so a model without COMPND tokens (a PDB file without COMPND, a deleted
    // family) has to say so.
    const bool any_compnd = std::any_of(s.entities.begin(), s.entities.end(),
                                        [](const Entity& e) { return !e.compnd.empty(); });
    if (!any_compnd && has_polymer_entity(s)) {
        st.items.push_back("compnd_absent");
        st.rows[0].push_back("yes");
    }
    if (s.meta.headerless) {
        st.items.push_back("headerless");
        st.rows[0].push_back("yes");
    }
    // Provenance the mmCIF items cannot show: the title came from a PDB
    // TITLE without COMPND MOLECULE, so the molecule gets none.
    if (s.meta.pdb_title_without_molecule) {
        st.items.push_back("pdb_title_without_molecule");
        st.rows[0].push_back("yes");
    }
    // HET and water FORMUL records follow from the atoms on every read.
    if (!s.meta.het_absent.empty()) {
        st.items.push_back("het_absent");
        st.rows[0].push_back(cif_quote(s.meta.het_absent, "_oeio_structure.het_absent"));
    }
    // The HEADER line passes through in _oeio_pdb_record; this says its typed
    // fields are the ones decoded from it. A stale one is dropped with the line.
    if (!s.meta.header_verbatim.empty() && !header_verbatim_stale(s.meta)) {
        st.items.push_back("header_verbatim");
        st.rows[0].push_back(cif_quote(s.meta.header_verbatim, "_oeio_structure.header_verbatim"));
    }
    if (!s.meta.water_formul_absent.empty()) {
        st.items.push_back("water_formul_absent");
        st.rows[0].push_back(cif_quote(s.meta.water_formul_absent, "_oeio_structure.water_formul_absent"));
    }
    // Provenance: the label ids are from_oemol's, not the source's.
    if (!s.meta.labels_derived.empty()) {
        st.items.push_back("labels_derived");
        st.rows[0].push_back(cif_quote(s.meta.labels_derived, "_oeio_structure.labels_derived"));
    }
    // The reader derives the molecule title from the header and the block
    // name, which cannot hold every title ("My protein (prepared) v2").
    // The check takes the title, entry id and block name the reader will see.
    // Whether the record has PDB pairs decides only between no title and the
    // block name, so to_pdb_records runs only for a title that is one of them.
    const auto derivable = [&](const std::string& title) {
        const std::string none = derived_title(s, true, header.title, header.entry_id, header.block_name);
        const std::string named = derived_title(s, false, header.title, header.entry_id, header.block_name);
        if (title != none && title != named) return false;
        return none == named || (title == none) == written_block_has_pdb_pairs(s);
    };
    if (s.meta.molecule_title && !s.meta.headerless && !derivable(*s.meta.molecule_title)) {
        st.items.push_back("molecule_title");
        st.rows[0].push_back(cif_quote(*s.meta.molecule_title, "_oeio_structure.molecule_title"));
    }
    // The reader derives these for wwPDB blocks (NOT APPLICABLE from the
    // method; a unit cell and identity ORIGX from SCALE). A model from a PDB
    // file can disagree, and the PDB view must then not gain or lose a record.
    if (s.meta.resolution_not_applicable != resolution_not_applicable_by_method(s.meta)) {
        st.items.push_back("resolution_not_applicable");
        st.rows[0].push_back(s.meta.resolution_not_applicable ? "yes" : "no");
    }
    if (s.crystal.has_scale && !s.crystal.has_cell) {
        st.items.push_back("cell_absent");
        st.rows[0].push_back("yes");
    }
    if (s.crystal.has_scale && !s.crystal.has_origx) {
        st.items.push_back("origx_absent");
        st.rows[0].push_back("yes");
    }
    // A null Z_PDB reads as 1 (wwPDB files), so a CRYST1 without Z says so.
    if (s.crystal.has_cell && !s.crystal.z) {
        st.items.push_back("cell_z_absent");
        st.rows[0].push_back("yes");
    }
    print_table(out, st);

    // The reader numbers FORMUL components the wwPDB way; a number a PDB file
    // gave otherwise is listed. 0 asks the PDB writer to derive one, which
    // the reader's numbering does as well.
    OutTable formul{"_oeio_formul", {"comp_id", "number"}, {}};
    const std::map<std::string, int> derived = derived_formul_numbers(s);
    for (const Component& c : s.components) {
        const auto it = derived.find(c.id);
        if (c.formul_number == 0 || (it != derived.end() && c.formul_number == it->second)) continue;
        formul.rows.push_back({cif_quote(c.id, "_oeio_formul.comp_id"), std::to_string(c.formul_number)});
    }
    print_table(out, formul);

    // COMPND and SOURCE tokens the carriers cannot reproduce (an order or a
    // token wwPDB does not use, a missing CHAIN) are listed for their entity,
    // in order; a single null token says the entity has none. A token whose
    // value an item carries gets a null value, and the reader takes the
    // item's, so an edit of the item (in the model or in the file) reaches
    // the token. Every other value is listed.
    OutTable tokens{"_oeio_entity_token", {"entity_id", "record", "ordinal", "token", "value"}, {}};
    const auto list = [&](const Entity& e, const char* record, const std::vector<SpecToken>& given,
                          const std::vector<SpecToken>& derived, const std::vector<SpecToken>& carried) {
        if (given == derived) return;
        const std::string id = cif_quote(e.id, "_oeio_entity_token.entity_id");
        if (given.empty()) tokens.rows.push_back({id, record, "1", ".", "."});
        for (std::size_t i = 0; i < given.size(); ++i) {
            // A CHAIN list naming other chains than the entity's is stale (the
            // chains were edited); the item's list takes its place.
            const bool stale_chain = given[i].first == "CHAIN" && std::string(record) == "COMPND" &&
                                     !e.strand_ids.empty() && compnd_chain_ids(given[i].second) != e.strand_ids;
            // A value is always quoted, so a literal "." or "?" is told from
            // the null that stands for an item's value.
            const bool from_item =
                stale_chain || std::find(carried.begin(), carried.end(), given[i]) != carried.end();
            tokens.rows.push_back({id, record, std::to_string(i + 1),
                                   cif_quote(given[i].first, "_oeio_entity_token.token"),
                                   from_item ? "." : always_quoted(given[i].second, "_oeio_entity_token.value")});
        }
    };
    for (const Entity& e : s.entities) {
        // _entity.pdbx_description holds the description over the MOLECULE
        // token, so a description edit leaves the token stale. The token
        // stands for that item when the item would hold it without the
        // description.
        Entity tokens_only = e;
        tokens_only.description.clear();
        list(e, "COMPND", e.compnd, derived_compnd(s, e), derived_compnd(s, tokens_only));
        const std::vector<SpecToken> source = derived_source(s, e);
        list(e, "SOURCE", e.source, source, source);
    }
    print_table(out, tokens);

    // HET text (columns 31-70) has no mmCIF item; the reader derives none,
    // so only non-empty text is listed.
    OutTable het{"_oeio_het_text", {"auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "auth_comp_id", "text"}, {}};
    const std::vector<Chain> no_chains;
    for (const Chain& c : s.models.empty() ? no_chains : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            const auto text = s.het_text.find(het_key({c.auth_id, r.seq_num, r.icode, r.name}));
            if (!r.het || text == s.het_text.end() || text->second.empty()) continue;
            const std::string icode(1, r.icode);
            het.rows.push_back({cif_quote(c.auth_id, "_oeio_het_text.auth_asym_id"), std::to_string(r.seq_num),
                                r.icode == ' ' ? "." : cif_quote(icode, "_oeio_het_text.pdbx_PDB_ins_code"),
                                cif_quote(r.name, "_oeio_het_text.auth_comp_id"),
                                always_quoted(text->second, "_oeio_het_text.text")});
        }
    }
    print_table(out, het);

    // HET atom counts follow from the atoms on every read; a count the PDB
    // record gave otherwise (alternate conformers) is listed while it applies.
    OutTable counts{"_oeio_het_count",
                    {"auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "auth_comp_id", "count", "atoms"}, {}};
    for (const Chain& c : s.models.empty() ? no_chains : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            const auto count = s.het_atom_counts.find(het_key({c.auth_id, r.seq_num, r.icode, r.name}));
            const int atoms = static_cast<int>(r.atoms.size());
            if (!r.het || count == s.het_atom_counts.end() || count->second.second != atoms ||
                count->second.first == atoms) {
                continue;
            }
            const std::string icode(1, r.icode);
            counts.rows.push_back({cif_quote(c.auth_id, "_oeio_het_count.auth_asym_id"), std::to_string(r.seq_num),
                                   r.icode == ' ' ? "." : cif_quote(icode, "_oeio_het_count.pdbx_PDB_ins_code"),
                                   cif_quote(r.name, "_oeio_het_count.auth_comp_id"),
                                   std::to_string(count->second.first), std::to_string(atoms)});
        }
    }
    print_table(out, counts);

    // The PDB view writes an operator's id as its BIOMT serial unless the
    // PDB file used another (serials restart per biomolecule).
    OutTable serials{"_oeio_oper_serial", {"oper_id", "serial"}, {}};
    for (const Operator& op : s.operators) {
        if (op.pdb_serial != 0 && op.pdb_serial != op.id) {
            serials.rows.push_back({std::to_string(op.id), std::to_string(op.pdb_serial)});
        }
    }
    print_table(out, serials);

    // asym_id_list can name label subchains only, so REMARK 350 chains
    // without atoms do not reach it. A generator whose chains the reader
    // would not derive from its list as written is listed under the row's
    // written key items, which an edited or removed row no longer matches.
    OutTable chains{"_oeio_assembly_chains", {"assembly_id", "oper_expression", "asym_id_list", "auth_asym_id_list"},
                    {}};
    if (!s.assemblies.empty()) {
        const std::map<std::string, std::string> label_chains = label_asym_chains(s);
        const std::vector<std::string> ids = written_values(assembly_gens, "assembly_id");
        const std::vector<std::string> expressions = written_values(assembly_gens, "oper_expression");
        const std::vector<std::string> lists = written_values(assembly_gens, "asym_id_list");
        std::size_t row = 0;
        for (const Assembly& a : s.assemblies) {
            for (const AssemblyGen& g : a.gens) {
                const auto written = [row](const std::vector<std::string>& values) {
                    return row < values.size() ? values[row] : std::string();
                };
                ++row;
                if (derived_assembly_chains(label_chains, written(lists)) == g.chains) continue;
                std::string listed;
                for (const std::string& c : g.chains) listed += (listed.empty() ? "" : ",") + c;
                chains.rows.push_back({cif_quote(written(ids), "_oeio_assembly_chains.assembly_id"),
                                       cif_quote(written(expressions), "_oeio_assembly_chains.oper_expression"),
                                       cif_quote(written(lists), "_oeio_assembly_chains.asym_id_list"),
                                       cif_quote(listed, "_oeio_assembly_chains.auth_asym_id_list")});
            }
        }
    }
    print_table(out, chains);

    // _struct_conn has no element item, so a partner element the reader's
    // rules would not give (an absent HEM FE guessed "F" from " FE ") is
    // listed under the id the connection is written with.
    OutTable elements{"_oeio_conn_element", {"conn_id", "partner", "element"}, {}};
    if (!s.connections.empty()) {
        // The reader's own index, so both sides resolve a partner to the same atom.
        const PartnerAtoms partners(s);
        for (std::size_t i = 0; i < s.connections.size() && i < conn_ids.size(); ++i) {
            const Connection& c = s.connections[i];
            for (const auto& [partner, p] : {std::make_pair("1", &c.p1), std::make_pair("2", &c.p2)}) {
                if (p->element == derived_conn_element(*p, partners.element_of(*p))) continue;
                elements.rows.push_back({cif_quote(conn_ids[i], "_oeio_conn_element.conn_id"), partner,
                                         cif_quote(p->element, "_oeio_conn_element.element")});
            }
        }
    }
    print_table(out, elements);

    OutTable rec{"_oeio_pdb_record", {"ordinal", "tag", "value"}, {}};
    const auto position = [&s](std::size_t i) {
        return i < s.extra_pdb_positions.size() ? s.extra_pdb_positions[i] : -1;
    };
    // The PDB view regenerates an edited non-wwPDB HEADER, so its source line
    // is not carried.
    const std::size_t stale_header = stale_header_index(s);
    bool any_position = false;
    for (std::size_t i = 0; i < s.extra_pdb_records.size(); ++i) {
        any_position = any_position || (i != stale_header && position(i) >= 0);
    }
    if (any_position) rec.items.push_back("rank_position");
    for (std::size_t i = 0; i < s.extra_pdb_records.size(); ++i) {
        if (i == stale_header) continue;
        std::string tag = s.extra_pdb_records[i].first;
        tag.erase(tag.find_last_not_of(' ') + 1);
        rec.rows.push_back({std::to_string(i + 1), cif_quote(tag, "_oeio_pdb_record.tag"),
                            always_quoted(s.extra_pdb_records[i].second, "_oeio_pdb_record.value")});
        if (any_position) rec.rows.back().push_back(position(i) >= 0 ? std::to_string(position(i)) : "?");
    }
    print_table(out, rec);
}

/// TER segments of each model the reader would derive otherwise (a TER after
/// a chain's trailing HETATM residues, as Phenix writes): one row per
/// residue that starts a segment, by its ordinal among the model's written
/// residues, since only those reach `_atom_site`.
void write_segments(const Structure& s, std::ostream& out) {
    OutTable t{"_oeio_segment", {"model_num", "residue_ordinal", "segment"}, {}};
    for (const Model& m : s.models) {
        const std::vector<int> derived = derived_segments(s, m);
        std::vector<std::pair<std::size_t, int>> starts;  // written ordinal, segment
        bool differs = false;
        std::size_t index = 0, ordinal = 0;
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                const int derived_segment = derived[index++];
                if (r.atoms.empty()) continue;
                ++ordinal;
                differs = differs || r.segment != derived_segment;
                if (starts.empty() || starts.back().second != r.segment) starts.emplace_back(ordinal, r.segment);
            }
        }
        if (!differs) continue;
        const std::string model_number = std::to_string(std::max(m.number, 1));
        for (const auto& [first, segment] : starts) {
            t.rows.push_back({model_number, std::to_string(first), std::to_string(segment)});
        }
    }
    print_table(out, t);
}

/// Decision 8: the exact bond list of each model, for to_oemol to take
/// instead of perceiving one. Atoms are named by the ids written in
/// `_atom_site`, so the category needs the coordinates beside it.
void write_bonds(const Structure& s, std::ostream& out) {
    OutTable t{"_oeio_bond", {"model_num", "atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag"}, {}};
    for (const Model& m : s.models) {
        if (m.bonds.empty()) continue;
        const std::vector<int> ids = written_ids(m);
        // [chain][residue] -> position of the residue's first atom in ids.
        std::vector<std::vector<std::size_t>> first(m.chains.size());
        std::size_t n = 0;
        for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
            for (const Residue& r : m.chains[ci].residues) {
                first[ci].push_back(n);
                n += r.atoms.size();
            }
        }
        const auto id_of = [&](const AtomRef& a) -> const int* {
            if (a.chain >= m.chains.size() || a.residue >= m.chains[a.chain].residues.size() ||
                a.atom >= m.chains[a.chain].residues[a.residue].atoms.size()) {
                return nullptr;
            }
            return &ids[first[a.chain][a.residue] + a.atom];
        };
        const std::string model_number = std::to_string(std::max(m.number, 1));
        for (const Bond& b : m.bonds) {
            const int* x = id_of(b.a);
            const int* y = id_of(b.b);
            if (x == nullptr || y == nullptr) continue;
            t.rows.push_back({model_number, std::to_string(*x), std::to_string(*y), value_order_text(b.order),
                              b.aromatic ? "Y" : "N"});
        }
    }
    print_table(out, t);
}

}  // namespace

// --- shared helpers ---------------------------------------------------------------------------

std::string format_real(double v) {
    if (v == 0.0) return "0";
    char buf[64];
    // Fixed notation where it stays short: the shortest %g form of a round
    // number is an exponent form (90 -> "9e+01"), valid CIF but unlike what
    // other writers emit. Below 1e-4 or from 1e15 up, %g is the shorter text.
    // 17 significant digits always round-trip, so 4 + 17 decimals suffice.
    const double magnitude = std::fabs(v);
    if (magnitude >= 1e-4 && magnitude < 1e15) {
        for (int decimals = 0; decimals <= 21; ++decimals) {
            std::snprintf(buf, sizeof buf, "%.*f", decimals, v);
            if (std::strtod(buf, nullptr) == v) return buf;
        }
    }
    for (int precision = 1; precision <= 17; ++precision) {
        std::snprintf(buf, sizeof buf, "%.*g", precision, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    return buf;
}

std::string raw_token(const std::string& value, const std::string& item) {
    return is_null_marker(value) ? value : cif_quote(raw_literal(value), item);
}

OutTable plain_table(const std::string& category, const std::vector<Row>& rows) {
    return build_table(category, rows);
}

OutTable owned_table(const Structure& s, const std::string& category) {
    const CarrierSpec& spec = *find_carrier(category);
    std::vector<Row> rows = owned_rows(s, spec.category);
    const auto extra = s.extra_items.find(spec.category);
    if (extra != s.extra_items.end()) {
        std::set<std::string> modelled;
        for (const char* m : spec.modelled_items) modelled.insert(lower(m));
        // Rows numbered by position are filed by element identity, one key per model row.
        const std::vector<std::string> identities = identity_keys(s, spec.category);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const std::string key = i < identities.size() ? identities[i] : join_key(rows[i], spec.key_items);
            const auto items = extra->second.find(key);
            if (items != extra->second.end()) merge_extra(rows[i], items->second, modelled);
        }
    }
    std::set<std::string> source_items;
    bool kept_whole = false;
    for (const RawCategory& raw : s.extra_rows) {
        if (lower(raw.name) != lower(spec.category)) continue;
        kept_whole = true;
        for (const std::string& item : raw.items) source_items.insert(lower(item));
        for (const auto& values : raw.rows) {
            Row row;
            for (std::size_t i = 0; i < raw.items.size() && i < values.size(); ++i) {
                row.emplace_back(raw.items[i], Cell::raw(values[i]));
            }
            rows.push_back(std::move(row));
        }
    }
    if (const char* id_item = positional_id_item(spec.category)) keep_ids_unique(rows, id_item);
    return build_table(spec.category, rows, kept_whole ? &source_items : nullptr);
}

void drop_unwritten_extra_items(Structure& s) {
    // Every key is computed before anything is erased: identity_keys consults
    // the filed items of its own category.
    std::map<std::string, std::set<std::string>> live;
    for (const auto& [category, rows_by_key] : s.extra_items) {
        const CarrierSpec* spec = find_carrier(category);
        if (spec == nullptr || spec->patched || !is_owned_category(category)) continue;
        std::set<std::string>& keys = live[category];
        const std::vector<Row> rows = owned_rows(s, spec->category);
        const std::vector<std::string> identities = identity_keys(s, spec->category);
        for (std::size_t i = 0; i < rows.size(); ++i) {
            keys.insert(i < identities.size() ? identities[i] : join_key(rows[i], spec->key_items));
        }
    }
    for (auto& [category, keys] : live) {
        auto& rows_by_key = s.extra_items[category];
        for (auto it = rows_by_key.begin(); it != rows_by_key.end();) {
            it = keys.count(it->first) != 0 ? std::next(it) : rows_by_key.erase(it);
        }
        if (rows_by_key.empty()) s.extra_items.erase(category);
    }
}

// --- public API ---------------------------------------------------------------------------------

std::string cif_quote(const std::string& value, const std::string& item) {
    check_representable(value, item);
    if (value.empty()) return "''";
    const bool single = value.find('\'') != std::string::npos;
    const bool dbl = value.find('"') != std::string::npos;
    if (value.find_first_of("\n\r") != std::string::npos || (single && dbl)) return text_field(value);
    // gemmi, like CIF 1.1, reads a bare value only as printable ASCII ('!'..'~');
    // any other byte (a space, a control character, a Latin-1 or UTF-8 byte) is
    // accepted only inside quotes.
    const bool bare_chars = std::all_of(value.begin(), value.end(), [](char c) {
        return static_cast<unsigned char>(c) >= '!' && static_cast<unsigned char>(c) <= '~';
    });
    static const std::string LEADING = "_#$'\"[];";
    const bool bare = bare_chars && LEADING.find(value[0]) == std::string::npos && !reserved_word(value);
    // A token longer than a line cannot be written within the limit; a text
    // field at least keeps everything else off its line.
    if (value.size() + (bare ? 0 : 2) > MAX_LINE) return text_field(value);
    if (bare) return value;
    // A value with an apostrophe ("it's") reads more naturally double-quoted.
    if (!single) return "'" + value + "'";
    if (!quote_breaks(value, '"')) return "\"" + value + "\"";
    return text_field(value);
}

void BlockNames::release(const std::string& name) { used_.erase(lower(name)); }

std::string make_block_name(const std::string& title, BlockNames& names) {
    std::string base = title;
    for (char& c : base) {
        if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-')) c = '_';
    }
    if (base.empty()) base = "molecule";
    const auto fitted = [&base](const std::string& suffix) {
        return base.substr(0, MAX_BLOCK_CODE - suffix.size()) + suffix;
    };
    std::string name = fitted("");
    if (names.used_.count(lower(name)) != 0) {
        // Suffixes before the counter are taken, so each repeat of a title
        // costs one probe; a literal title such as "mol_3" can still take a
        // suffixed name early, which the probe then steps over.
        int& n = names.next_suffix_.emplace(lower(name), 2).first->second;
        do {
            name = fitted("_" + std::to_string(n++));
        } while (names.used_.count(lower(name)) != 0);
    }
    names.used_.insert(lower(name));
    return name;
}

bool written_block_has_pdb_pairs(const Structure& s) {
    const std::string entry_id = written_value(owned_table(s, "_entry"), "id");
    const std::string title = written_value(owned_table(s, "_struct"), "title");
    if (title == s.meta.title && entry_id == entry_key(s.meta)) return !to_pdb_records(s).empty();
    // Rare: an extra item overrides the title or the entry id.
    Structure read_back = s;
    read_back.meta.title = title;
    read_back.meta.entry_id = entry_id;
    read_back.meta.id_code = entry_id.size() == 4 ? entry_id : std::string();
    return !to_pdb_records(read_back).empty();
}

void write_mmcif_block(const Structure& s, std::ostream& out, bool include_atoms) {
    std::ostringstream text;
    const std::string name = printed_block_name(s);
    text << "data_" << name << "\n#\n";

    std::vector<RawCategory> extra = s.extra_categories;
    std::vector<RawCategory> created;
    patch_categories(s, extra, created);
    regenerate_branch_scheme(s, extra, created);

    // Spec 7.2: entry, audit_conform, then the owned carriers in table order
    // with the regenerated categories beside their related ones.
    const OutTable entry = owned_table(s, "_entry");
    const WrittenHeader header{name, written_value(entry, "id"), written_value(owned_table(s, "_struct"), "title")};
    print_table(text, entry);
    RawCategory* conform = find_raw(extra, "_audit_conform");
    if (conform != nullptr) print_table(text, raw_table(*conform));
    std::vector<std::string> conn_ids;
    OutTable assembly_gens;
    for (const CarrierSpec& spec : carrier_specs()) {
        const std::string cat = spec.category;
        if (spec.patched || spec.key_items.empty() || cat == "_entry") continue;
        const OutTable table = owned_table(s, cat);
        // Rows of the connections come first, then rows kept whole from the
        // source; the same holds for the assembly generators.
        if (cat == "_struct_conn") conn_ids = written_values(table, "id");
        if (cat == "_pdbx_struct_assembly_gen") assembly_gens = table;
        print_table(text, table);
        if (cat == "_entity_poly") {
            print_table(text, plain_table("_struct_asym", regenerated_rows(s, "_struct_asym")));
        } else if (cat == "_pdbx_poly_seq_scheme") {
            print_table(text, plain_table("_pdbx_nonpoly_scheme", regenerated_rows(s, "_pdbx_nonpoly_scheme")));
        } else if (cat == "_chem_comp") {
            print_table(text, plain_table("_chem_comp_atom", regenerated_rows(s, "_chem_comp_atom")));
            print_table(text, plain_table("_chem_comp_bond", regenerated_rows(s, "_chem_comp_bond")));
        }
    }
    if (include_atoms) {
        print_table(text, plain_table("_atom_type", regenerated_rows(s, "_atom_type")));
        write_atom_site(s, text);
    }
    for (const RawCategory& c : extra) {
        if (&c != conform) print_table(text, raw_table(c));
    }
    for (const RawCategory& c : created) print_table(text, raw_table(c));
    write_private(s, header, conn_ids, assembly_gens, text);
    if (include_atoms) {
        write_segments(s, text);
        write_bonds(s, text);
    } else {
        print_table(text, entity_atom_chains_table(s));
        print_table(text, seqres_names_table(s));
    }

    out << text.str();
}

}  // namespace structure
}  // namespace oeio
