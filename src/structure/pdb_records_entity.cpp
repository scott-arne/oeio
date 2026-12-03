/// \file pdb_records_entity.cpp
/// \brief PDB-record codec: COMPND and SOURCE.

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

constexpr std::size_t FIRST_TEXT_WIDTH = 70;  // columns 11-80
constexpr std::size_t NEXT_TEXT_WIDTH = 69;   // columns 12-80

/// One MOL_ID block of a COMPND or SOURCE record.
struct Block {
    std::string id;
    std::vector<SpecToken> tokens;
};

/// End of a "TOKEN: " prefix at \p pos, or npos when the text there is not one.
std::size_t token_end(const std::string& text, std::size_t pos) {
    std::size_t i = pos;
    // Digits are excluded on purpose: "; 3D: MODEL" is value text, not a token.
    while (i < text.size() &&
           (std::isupper(static_cast<unsigned char>(text[i])) || text[i] == '_')) {
        ++i;
    }
    if (i == pos || i + 1 >= text.size() || text[i] != ':' || text[i + 1] != ' ') {
        return std::string::npos;
    }
    return i + 2;
}

/// Joins the continuation lines of one tag into a single text.
///
/// Returns false when a record carries no text, since writing the family back
/// would drop it.
bool join_text(const std::vector<const PdbRecord*>& records, std::string& text) {
    text.clear();
    for (const PdbRecord* r : records) {
        const std::string line = join_line(*r);
        const std::string part = col(line, col(line, 8, 10).empty() ? 11 : 12, 80);
        if (part.empty()) return false;
        // PDB fixed-width text cannot mark a hard-split word, and wwPDB lines
        // that end exactly at column 80 would otherwise merge two words.
        if (!text.empty()) text += ' ';
        text += part;
    }
    return !text.empty();
}

/// Splits \p text into MOL_ID blocks of "TOKEN: value;" pairs.
///
/// Returns false for anything the writer would not regenerate faithfully:
/// text not made of pairs, text not led by MOL_ID, a repeated MOL_ID, a block
/// with no tokens, or a terminating semicolon (wwPDB omits the last one).
bool parse_blocks(const std::string& text, std::vector<Block>& blocks) {
    blocks.clear();
    std::size_t pos = 0;
    while (pos < text.size()) {
        const std::size_t name_end = token_end(text, pos);
        if (name_end == std::string::npos) return false;
        const std::string name = text.substr(pos, name_end - 2 - pos);

        // A value ends at the first ';' that is followed by the next pair.
        std::size_t value_end = std::string::npos;
        std::size_t next = text.size();
        for (std::size_t j = text.find(';', name_end); j != std::string::npos;
             j = text.find(';', j + 1)) {
            std::size_t k = text.find_first_not_of(' ', j + 1);
            if (k == std::string::npos) return false;
            if (token_end(text, k) != std::string::npos) {
                value_end = j;
                next = k;
                break;
            }
        }
        if (value_end == std::string::npos) value_end = text.size();
        std::string value = text.substr(name_end, value_end - name_end);
        const std::size_t first = value.find_first_not_of(' ');
        value = first == std::string::npos ? std::string() : value.substr(first);
        while (!value.empty() && value.back() == ' ') value.pop_back();

        if (name == "MOL_ID") {
            if (value.empty()) return false;
            for (const Block& b : blocks) {
                if (b.id == value) return false;
            }
            if (!blocks.empty() && blocks.back().tokens.empty()) return false;
            blocks.push_back({value, {}});
        } else {
            if (blocks.empty()) return false;
            blocks.back().tokens.push_back({name, value});
        }
        pos = next;
    }
    return !blocks.empty() && !blocks.back().tokens.empty();
}

constexpr const char* NAME_COM = "_entity_name_com";

/// Upper-cased text with ends trimmed and every whitespace run (space, tab,
/// newline) collapsed to one space, the form COMPND gives a name.
std::string normalized_name(const std::string& text) {
    std::string out;
    bool gap = false;
    for (char ch : text) {
        if (std::isspace(static_cast<unsigned char>(ch))) {
            gap = !out.empty();
            continue;
        }
        if (gap) out += ' ';
        gap = false;
        out += static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    }
    return out;
}

/// False when \p name holds ';' followed (after spaces) by a COMPND token,
/// which would end the SYNONYM value early when the family is parsed back.
///
/// Tested upper-cased, since the PDB view upper-cases mmCIF text
/// (Metadata::pdb_text_upper) and "; molecule: " then becomes a token.
bool compnd_safe(std::string name) {
    for (char& ch : name) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    for (std::size_t semi = name.find(';'); semi != std::string::npos; semi = name.find(';', semi + 1)) {
        std::size_t at = semi + 1;
        while (at < name.size() && name[at] == ' ') ++at;
        if (token_end(name, at) != std::string::npos) return false;
    }
    return true;
}

/// Applies \p f(category, row, name) to each `_entity_name_com` row of
/// Structure::extra_rows that belongs to entity \p id and holds a non-empty
/// name COMPND can carry; \p category indexes Structure::extra_rows.
///
/// The mmCIF reader models an entity's first name as its SYNONYM token and
/// keeps the entity's other name rows whole there, so these are the names
/// past the first. A name that fails compnd_safe is left out everywhere, so
/// COMPND never lists it and its row passes through mmCIF untouched.
template <typename F>
void for_each_extra_name(const Structure& s, const std::string& id, F f) {
    for (std::size_t c = 0; c < s.extra_rows.size(); ++c) {
        const RawCategory& raw = s.extra_rows[c];
        if (lower(raw.name) != NAME_COM) continue;
        std::size_t entity = raw.items.size(), name = raw.items.size();
        for (std::size_t i = 0; i < raw.items.size(); ++i) {
            if (lower(raw.items[i]) == "entity_id") entity = i;
            if (lower(raw.items[i]) == "name") name = i;
        }
        if (entity == raw.items.size() || name == raw.items.size()) continue;
        for (std::size_t r = 0; r < raw.rows.size(); ++r) {
            const std::vector<std::string>& row = raw.rows[r];
            if (row.size() <= std::max(entity, name) || raw_is_null(row[entity]) || raw_is_null(row[name])) continue;
            if (text_from_raw(row[entity]) != id) continue;
            const std::string text = text_from_raw(row[name]);
            if (!text.empty() && compnd_safe(text)) f(c, r, text);
        }
    }
}

/// Names of entity \p id past the first, in row order.
std::vector<std::string> extra_names(const Structure& s, const std::string& id) {
    std::vector<std::string> names;
    for_each_extra_name(s, id,
                        [&names](std::size_t, std::size_t, const std::string& name) { names.push_back(name); });
    return names;
}

/// ", " and each name, as COMPND SYNONYM lists them after the first name.
std::string names_suffix(const std::vector<std::string>& names) {
    std::string suffix;
    for (const std::string& name : names) suffix += ", " + name;
    return suffix;
}

/// Gives the named `_entity_name_com` rows of entity \p id in
/// Structure::extra_rows the names \p names, in order, or removes them when
/// \p names is empty. \p names is empty or has one name per row.
void set_extra_names(Structure& s, const std::string& id, const std::vector<std::string>& names) {
    std::vector<std::pair<std::size_t, std::size_t>> rows;
    for_each_extra_name(s, id, [&rows](std::size_t c, std::size_t r, const std::string&) { rows.emplace_back(c, r); });
    if (rows.empty()) return;
    // One counter across categories, so each category takes its own share of \p names.
    std::size_t k = 0;
    for (std::size_t c = 0; c < s.extra_rows.size(); ++c) {
        RawCategory& raw = s.extra_rows[c];
        if (lower(raw.name) != NAME_COM) continue;
        std::size_t name = 0;
        while (name < raw.items.size() && lower(raw.items[name]) != "name") ++name;
        std::vector<std::vector<std::string>> kept;
        for (std::size_t r = 0; r < raw.rows.size(); ++r) {
            const bool named = k < rows.size() && rows[k] == std::make_pair(c, r);
            if (named && !names.empty()) raw.rows[r][name] = raw_from_text(names[k]);
            if (!named || !names.empty()) kept.push_back(std::move(raw.rows[r]));
            if (named) ++k;
        }
        raw.rows = std::move(kept);
    }
    s.extra_rows.erase(std::remove_if(s.extra_rows.begin(), s.extra_rows.end(),
                                      [](const RawCategory& raw) {
                                          return lower(raw.name) == NAME_COM && raw.rows.empty();
                                      }),
                       s.extra_rows.end());
}

/// Appends one entity's block lines; each token starts a new line.
///
/// For COMPND, \p synonym_suffix follows the SYNONYM value: wwPDB lists an
/// entity's names in one comma-separated SYNONYM, mmCIF gives each its own
/// `_entity_name_com` row.
void emit_block(const Metadata& meta, const Entity& e, const std::vector<SpecToken>& tokens,
                const std::string& synonym_suffix, bool last_block, std::vector<std::string>& lines) {
    std::vector<std::pair<std::string, std::string>> items = {{"MOL_ID", e.id}};
    for (const SpecToken& t : tokens) {
        // CHAIN lists chain ids, which may be lower case; every other value is text.
        const std::string value = t.first == "SYNONYM" ? t.second + synonym_suffix : t.second;
        items.emplace_back(t.first, t.first == "CHAIN" ? value : pdb_free_text(meta, value));
    }
    for (std::size_t i = 0; i < items.size(); ++i) {
        const bool final_token = last_block && i + 1 == items.size();
        const std::string text = items[i].first + ": " + items[i].second + (final_token ? "" : ";");
        const std::size_t first_width = lines.empty() ? FIRST_TEXT_WIDTH : NEXT_TEXT_WIDTH;
        const std::vector<std::string> wrapped = wrap_words(text, first_width, NEXT_TEXT_WIDTH);
        lines.insert(lines.end(), wrapped.begin(), wrapped.end());
    }
}

/// Appends the continued COMPND or SOURCE records of every entity with tokens.
void emit_family(const std::string& tag, bool is_compnd, const Structure& s,
                 std::vector<PdbRecord>& out) {
    std::vector<const Entity*> with_tokens;
    for (const Entity& e : s.entities) {
        if (!(is_compnd ? e.compnd : e.source).empty()) with_tokens.push_back(&e);
    }
    std::vector<std::string> lines;
    for (std::size_t i = 0; i < with_tokens.size(); ++i) {
        const Entity& e = *with_tokens[i];
        emit_block(s.meta, e, is_compnd ? e.compnd : e.source, is_compnd ? names_suffix(extra_names(s, e.id)) : "",
                   i + 1 == with_tokens.size(), lines);
    }
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (i == 0) {
            out.push_back({tag, "    " + lines[i]});
        } else {
            out.push_back({tag, " " + rjust(std::to_string(i + 1), 3) + " " + lines[i]});
        }
    }
}

Entity& find_or_create(Structure& s, const std::string& id) {
    for (Entity& e : s.entities) {
        if (e.id == id) return e;
    }
    s.entities.emplace_back();
    s.entities.back().id = id;
    return s.entities.back();
}

/// True when \p blocks, mapped by id onto \p s, appear in the writer's entity order.
bool in_entity_order(const std::vector<Block>& blocks, const Structure& s) {
    std::size_t previous = 0;
    std::size_t created = 0;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const auto it = std::find_if(s.entities.begin(), s.entities.end(),
                                     [&](const Entity& e) { return e.id == blocks[i].id; });
        const std::size_t index = it != s.entities.end()
                                      ? static_cast<std::size_t>(it - s.entities.begin())
                                      : s.entities.size() + created++;
        if (i > 0 && index <= previous) return false;
        previous = index;
    }
    return true;
}

}  // namespace

void write_compnd_source(const Structure& s, std::vector<PdbRecord>& out) {
    emit_family("COMPND", true, s, out);
    emit_family("SOURCE", false, s, out);
}

void read_compnd_source(const std::vector<PdbRecord>& records, Structure& s) {
    std::vector<PdbRecord> compnd, source;
    for (const PdbRecord& r : records) (col(r.first, 1, 6) == "COMPND" ? compnd : source).push_back(r);
    for (Entity& e : s.entities) {
        e.compnd.clear();
        e.source.clear();
    }
    // Names past the first that a decoded COMPND gives each entity holding
    // such rows and listing a SYNONYM: the end of the SYNONYM when that
    // spells the rows' names (in any letter case, since the PDB view may
    // upper-case them), else none. Without a SYNONYM the rows stay, as the
    // view did not list them.
    std::map<std::string, std::vector<std::string>> names_from_compnd;
    // Entities are written in vector order, so the blocks must follow it.
    const auto decode = [&s, &names_from_compnd](bool is_compnd) {
        return [&s, &names_from_compnd, is_compnd](const std::vector<PdbRecord>& group) {
            std::vector<const PdbRecord*> lines;
            for (const PdbRecord& r : group) lines.push_back(&r);
            std::string text;
            std::optional<std::vector<Block>> blocks(std::vector<Block>{});
            if (!join_text(lines, text) || !parse_blocks(text, *blocks) || !in_entity_order(*blocks, s)) {
                blocks.reset();
                return blocks;
            }
            if (!is_compnd) return blocks;
            // The inverse of emit_block: a SYNONYM ending with the entity's
            // other names keeps them as rows and models the rest.
            names_from_compnd.clear();
            for (Block& b : *blocks) {
                const std::vector<std::string> rows = extra_names(s, b.id);
                if (rows.empty()) continue;
                const std::string suffix = lower(names_suffix(rows));
                for (SpecToken& t : b.tokens) {
                    if (t.first != "SYNONYM") continue;
                    std::vector<std::string>& names = names_from_compnd[b.id];
                    if (t.second.size() >= suffix.size() &&
                        lower(t.second.substr(t.second.size() - suffix.size())) == suffix) {
                        const std::size_t start = t.second.size() - suffix.size();
                        // lower() keeps lengths, so each name sits where its row's did.
                        std::size_t at = start;
                        for (const std::string& row : rows) {
                            at += 2;  // ", "
                            names.push_back(t.second.substr(at, row.size()));
                            at += row.size();
                        }
                        t.second.resize(start);
                        break;
                    }
                    // COMPND collapses whitespace runs and trims, so a row
                    // spaced otherwise can only match in that form; its text
                    // cannot be recovered from the view, so the row keeps its own.
                    const std::string wanted = normalized_name(names_suffix(rows));
                    for (std::size_t start = t.second.size(); start-- > 0;) {
                        if (normalized_name(t.second.substr(start)) != wanted) continue;
                        names = rows;
                        t.second.resize(start);
                        break;
                    }
                    break;
                }
            }
            return blocks;
        };
    };
    // The family as the writer would give it once the blocks are applied,
    // verbatim since the records are.
    const auto renderer = [&s, &names_from_compnd](bool is_compnd) {
        return [&s, &names_from_compnd, is_compnd](const std::vector<Block>& blocks, std::vector<PdbRecord>& out) {
            Structure scratch;
            scratch.entities = s.entities;
            if (is_compnd) {
                scratch.extra_rows = s.extra_rows;
                for (const auto& [id, names] : names_from_compnd) set_extra_names(scratch, id, names);
            }
            for (const Block& b : blocks) (is_compnd ? find_or_create(scratch, b.id).compnd
                                                     : find_or_create(scratch, b.id).source) = b.tokens;
            emit_family(is_compnd ? "COMPND" : "SOURCE", is_compnd, scratch, out);
        };
    };
    std::vector<Block> blocks;
    if (!compnd.empty() && map_or_pass(compnd, decode(true), renderer(true), blocks, s)) {
        for (const auto& [id, names] : names_from_compnd) set_extra_names(s, id, names);
        for (const Block& b : blocks) {
            Entity& e = find_or_create(s, b.id);
            e.compnd = b.tokens;
            e.strand_ids.clear();
            for (const SpecToken& t : b.tokens) {
                if (t.first == "CHAIN") {
                    const std::vector<std::string> chains = compnd_chain_ids(t.second);
                    e.strand_ids.insert(e.strand_ids.end(), chains.begin(), chains.end());
                }
            }
        }
    }
    if (!source.empty() && map_or_pass(source, decode(false), renderer(false), blocks, s)) {
        for (const Block& b : blocks) find_or_create(s, b.id).source = b.tokens;
    }
}

std::vector<PdbRecord> repair_oechem_compnd(std::vector<PdbRecord> records) {
    const auto text_of = [](const PdbRecord& r) {
        const std::string line = join_line(r);
        return col(line, col(line, 8, 10).empty() ? 11 : 12, 80);
    };
    const auto is_compnd = [](const PdbRecord& r) { return col(r.first, 1, 6) == "COMPND"; };
    std::size_t first = 0;
    while (first < records.size() &&
           !(is_compnd(records[first]) && text_of(records[first]).compare(0, 10, "MOLECULE: ") == 0)) {
        ++first;
    }
    // The value may wrap; its last line is the one before the next token line.
    for (std::size_t i = first; i + 1 < records.size() && is_compnd(records[i + 1]); ++i) {
        if (token_end(text_of(records[i + 1]), 0) == std::string::npos) continue;
        std::string& value = records[i].second;
        while (!value.empty() && value.back() == ' ') value.pop_back();
        if (!value.empty() && value.back() != ';') value += ';';
        break;
    }
    return records;
}

}  // namespace structure
}  // namespace oeio
