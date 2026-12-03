/// \file mmcif_read_meta.cpp
/// \brief mmCIF metadata carriers (spec section 6.1) read into Structure.
///
/// Each PDB-record family is read from its carrier categories. Every value of
/// an owned category's row ends up in exactly one place: a Structure field
/// that holds it for that row, Structure::extra_items under the row key the
/// writer regenerates when the row is represented but that value is not held
/// (see RowLedger and the key functions in mmcif_carriers.h), or
/// Structure::extra_rows when the row itself is not represented. Patched
/// categories stay whole in Structure::extra_categories, and every category no
/// adapter consumes passes through in file order. Free text keeps the file's
/// letter case (Metadata::pdb_text_upper makes the PDB view upper-case it);
/// dates and author names stay in mmCIF form for the codec.

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <initializer_list>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "cif_table.h"
#include "mmcif_carriers.h"
#include "oeio/structure/pdb_records.h"
#include "pdb_format.h"

namespace oeio {
namespace structure {

namespace {

std::string upper(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

bool starts_with(const std::string& s, const std::string& prefix) {
    return s.compare(0, prefix.size(), prefix) == 0;
}

char first_char_or_space(const std::string& s) { return s.empty() ? ' ' : s[0]; }

std::vector<std::string> split_list(const std::string& text, char sep) {
    std::vector<std::string> out;
    std::size_t pos = 0;
    while (pos <= text.size()) {
        std::size_t end = text.find(sep, pos);
        if (end == std::string::npos) end = text.size();
        const std::string item = col(text.substr(pos, end - pos), 1, static_cast<int>(text.size()));
        if (!item.empty()) out.push_back(item);
        pos = end + 1;
    }
    return out;
}

std::string join(const std::vector<std::string>& parts, const std::string& sep) {
    std::string out;
    for (std::size_t i = 0; i < parts.size(); ++i) out += (i == 0 ? "" : sep) + parts[i];
    return out;
}

bool parse_int(const std::string& text, int& out) {
    if (text.empty() || !std::all_of(text.begin(), text.end(), [](char c) {
            return std::isdigit(static_cast<unsigned char>(c)) != 0;
        })) {
        return false;
    }
    out = std::atoi(text.c_str());
    return true;
}

/// The twelve items of a 3x3 matrix plus translation, as read_transform reads them.
std::vector<std::string> transform_items(const std::string& matrix, const std::string& vector) {
    std::vector<std::string> items;
    for (int i = 1; i <= 3; ++i) {
        for (int j = 1; j <= 3; ++j) {
            items.push_back(matrix + "[" + std::to_string(i) + "][" + std::to_string(j) + "]");
        }
        items.push_back(vector + "[" + std::to_string(i) + "]");
    }
    return items;
}

// --- block access -------------------------------------------------------------

/// Category part of an item tag ("_cell.length_a" -> "_cell").
std::string category_of(const std::string& tag) {
    const std::size_t dot = tag.find('.');
    return dot == std::string::npos ? tag : tag.substr(0, dot);
}

/// Categories of a block in file order, each with its item names (without
/// the category prefix, as written) in file order.
struct CategoryItems {
    std::string name;
    std::vector<std::string> items;
};

std::vector<CategoryItems> categories_in_order(const gemmi::cif::Block& block) {
    std::vector<CategoryItems> out;
    std::map<std::string, std::size_t> index;
    auto add = [&](const std::string& tag) {
        const std::string category = category_of(tag);
        const std::string key = lower(category);
        auto it = index.find(key);
        if (it == index.end()) {
            it = index.emplace(key, out.size()).first;
            out.push_back({category, {}});
        }
        out[it->second].items.push_back(
            tag.size() > category.size() ? tag.substr(category.size() + 1) : std::string());
    };
    for (const gemmi::cif::Item& item : block.items) {
        if (item.type == gemmi::cif::ItemType::Pair) {
            add(item.pair[0]);
        } else if (item.type == gemmi::cif::ItemType::Loop) {
            for (const std::string& tag : item.loop.tags) add(tag);
        }
    }
    return out;
}

bool contains_ci(const std::vector<const char*>& names, const std::string& name) {
    const std::string l = lower(name);
    return std::any_of(names.begin(), names.end(),
                       [&](const char* n) { return lower(n) == l; });
}

/// What became of each row of the owned categories (spec 6.1, value-level
/// guarantee). A skipped row is one the model cannot represent; it passes
/// through whole in Structure::extra_rows, because extra_items attached to a
/// row key the writer never produces would be lost. For every other row the
/// readers record the items whose values the model holds for that row, and
/// collect_extra_items files every other item in Structure::extra_items. A
/// declared modelled item is therefore excluded from extra_items only where
/// the model actually stores (or exactly determines) its value. A null is
/// never held: `.` and `?` are distinct markers, and the model stores either
/// as an empty or absent value.
class RowLedger {
public:
    void skip(const std::string& category, std::size_t row) { skipped_[lower(category)].insert(row); }
    bool skipped(const std::string& category, std::size_t row) const {
        const auto it = skipped_.find(lower(category));
        return it != skipped_.end() && it->second.count(row) != 0;
    }
    const std::set<std::size_t>* skipped_rows(const std::string& category) const {
        const auto it = skipped_.find(lower(category));
        return it == skipped_.end() ? nullptr : &it->second;
    }
    /// Rows after the first of a category the model holds once.
    void skip_after_first(const Table& t) {
        for (std::size_t row = 1; row < t.rows(); ++row) skip(t.category, row);
    }

    /// Records that the model holds \p item of \p row, when \p held and the
    /// value is not null.
    void hold(const Table& t, std::size_t row, const std::string& item, bool held = true) {
        const std::optional<std::string> v = t.raw(row, item);
        if (held && !(v && is_null(*v))) held_[lower(t.category)].insert({row, lower(item)});
    }
    void hold(const Table& t, std::size_t row, std::initializer_list<const char*> items) {
        for (const char* item : items) hold(t, row, item);
    }
    void hold(const Table& t, std::size_t row, const std::vector<std::string>& items) {
        for (const std::string& item : items) hold(t, row, item);
    }
    /// Holds \p item when the model's value \p stored is the one written.
    void hold_eq(const Table& t, std::size_t row, const std::string& item, const std::string& stored) {
        hold(t, row, item, t.str(row, item, "") == stored);
    }
    /// Numeric items are held only when they parse: the model keeps a
    /// default for other text, which must not take the source value's place.
    void hold_int(const Table& t, std::size_t row, const std::string& item) {
        hold(t, row, item, t.integer_if(row, item).has_value());
    }
    void hold_num(const Table& t, std::size_t row, const std::string& item) {
        hold(t, row, item, t.num_if(row, item).has_value());
    }
    /// Insertion codes and alternate locations are one character in the model.
    void hold_char(const Table& t, std::size_t row, const std::string& item) {
        hold(t, row, item, t.str(row, item, "").size() <= 1);
    }
    /// The four items read by residue_at.
    void hold_residue(const Table& t, std::size_t row, const std::string& comp,
                      const std::string& asym, const std::string& seq, const std::string& ins) {
        hold(t, row, comp);
        hold(t, row, asym);
        hold_int(t, row, seq);
        hold_char(t, row, ins);
    }
    bool holds(const std::string& category, std::size_t row, const std::string& item) const {
        const auto it = held_.find(lower(category));
        return it != held_.end() && it->second.count({row, lower(item)}) != 0;
    }
    /// Every (row, lower-cased item) of \p category that holds() accepts, or
    /// nullptr for none; for a loop over a whole category.
    const std::set<std::pair<std::size_t, std::string>>* held_items(const std::string& category) const {
        const auto it = held_.find(lower(category));
        return it == held_.end() ? nullptr : &it->second;
    }

    /// Records the key the writer regenerates for \p row (one value per key
    /// item, see mmcif_carriers.h); its extra_items are filed under it.
    void rekey(const Table& t, std::size_t row, std::vector<std::string> key) {
        keys_[lower(t.category)][row] = std::move(key);
    }
    /// rekey, unless an earlier row of the category claimed the same key:
    /// the writer would emit both rows under it, and their extra_items would
    /// overwrite each other, so the caller keeps such a row whole instead.
    bool claim(const Table& t, std::size_t row, std::vector<std::string> key) {
        if (!claimed_[lower(t.category)].insert(compose_key(key)).second) return false;
        rekey(t, row, std::move(key));
        return true;
    }
    const std::vector<std::string>* key_of(const std::string& category, std::size_t row) const {
        const auto it = keys_.find(lower(category));
        if (it == keys_.end()) return nullptr;
        const auto k = it->second.find(row);
        return k == it->second.end() ? nullptr : &k->second;
    }
    /// The keys key_of() gives for the rows of \p category, or nullptr.
    const std::map<std::size_t, std::vector<std::string>>* keys(const std::string& category) const {
        const auto it = keys_.find(lower(category));
        return it == keys_.end() ? nullptr : &it->second;
    }

    /// Records that \p row became model row \p element of a category whose
    /// extra_items are keyed by identity_keys (mmcif_carriers.h). The key
    /// given to rekey still decides which raw key items are filed.
    void identify(const Table& t, std::size_t row, std::size_t element) {
        elements_[lower(t.category)][row] = element;
    }
    std::optional<std::size_t> element_of(const std::string& category, std::size_t row) const {
        const auto it = elements_.find(lower(category));
        if (it == elements_.end()) return std::nullopt;
        const auto e = it->second.find(row);
        return e == it->second.end() ? std::nullopt : std::optional<std::size_t>(e->second);
    }
    /// The elements element_of() gives for the rows of \p category, or nullptr.
    const std::map<std::size_t, std::size_t>* elements(const std::string& category) const {
        const auto it = elements_.find(lower(category));
        return it == elements_.end() ? nullptr : &it->second;
    }

private:
    std::map<std::string, std::set<std::size_t>> skipped_;
    std::map<std::string, std::set<std::pair<std::size_t, std::string>>> held_;
    std::map<std::string, std::map<std::size_t, std::vector<std::string>>> keys_;
    std::map<std::string, std::set<std::string>> claimed_;
    std::map<std::string, std::map<std::size_t, std::size_t>> elements_;
};

/// Rows of \p t whose \p item value repeats an earlier row's (a key the
/// dictionary makes unique), which the readers keep whole: only the first
/// row of a key is the model's.
std::set<std::size_t> repeated_keys(const Table& t, const std::string& item) {
    std::set<std::string> seen;
    std::set<std::size_t> out;
    for (std::size_t row = 0; row < t.rows(); ++row) {
        if (!seen.insert(t.str(row, item, "")).second) out.insert(row);
    }
    return out;
}

/// Raw values of one row, `?` for an item the row lacks.
std::vector<std::string> raw_row(const Table& t, std::size_t row, const std::vector<std::string>& items) {
    std::vector<std::string> values;
    for (const std::string& item : items) values.push_back(t.raw(row, item).value_or("?"));
    return values;
}

/// Item names of an owned category in the order the writer emits them: the
/// carrier's modelled items in table order, then every other item in file
/// order. extra_items and extra_rows keep this order, so a written and re-read
/// block files them exactly as the first read did.
std::vector<std::string> writer_order(const CarrierSpec& spec, const std::vector<std::string>& items) {
    std::vector<std::string> out;
    for (const char* m : spec.modelled_items) {
        const auto it = std::find_if(items.begin(), items.end(),
                                     [&](const std::string& i) { return lower(i) == lower(m); });
        if (it != items.end()) out.push_back(*it);
    }
    for (const std::string& item : items) {
        if (!contains_ci(spec.modelled_items, item)) out.push_back(item);
    }
    return out;
}

/// Items of the kept rows of every owned category that the model does not
/// hold, keyed by the row key the writer regenerates, in writer_order. A row
/// no reader re-keys is written with the key text the model stores, a null
/// as empty. A raw key value the writer would not reproduce (a null
/// included) is filed so the writer emits it instead. Every other item the
/// ledger does not hold is filed whatever its value, `?` and `.` included,
/// modelled or not. Rows numbered by position are filed under their model
/// element's identity key instead (identity_keys), so their items stay with
/// the element when an earlier one is deleted.
void collect_extra_items(const gemmi::cif::Block& block, const std::vector<CategoryItems>& cats,
                         const RowLedger& ledger, Structure& s) {
    // The ledger's lookups and the item-name comparisons are case-blind and
    // the same for every row of a category, so they are made once per
    // category: thousands of scheme and connection rows each have a dozen
    // items.
    struct ItemFacts {
        std::string name;    ///< as written
        std::string folded;  ///< lower-cased, as the ledger stores it
        std::optional<std::size_t> key;  ///< index among spec.key_items
        bool positional = false;
    };
    for (const CategoryItems& cat : cats) {
        if (!is_owned_category(cat.name)) continue;
        const CarrierSpec& spec = *find_carrier(cat.name);
        const Table t = find_table(block, cat.name);
        const char* id_item = positional_id_item(spec.category);
        std::vector<ItemFacts> items;
        for (const std::string& item : writer_order(spec, cat.items)) {
            ItemFacts f{item, lower(item), std::nullopt, false};
            const auto key_item = std::find_if(spec.key_items.begin(), spec.key_items.end(),
                                               [&](const char* k) { return lower(k) == f.folded; });
            if (key_item != spec.key_items.end()) {
                f.key = static_cast<std::size_t>(key_item - spec.key_items.begin());
            }
            f.positional = id_item != nullptr && f.folded == lower(id_item);
            items.push_back(std::move(f));
        }
        const std::vector<std::string> identities = identity_keys(s, spec.category);
        const std::set<std::size_t>* skipped = ledger.skipped_rows(cat.name);
        const std::set<std::pair<std::size_t, std::string>>* held = ledger.held_items(cat.name);
        const std::map<std::size_t, std::vector<std::string>>* keys = ledger.keys(cat.name);
        const std::map<std::size_t, std::size_t>* elements = ledger.elements(cat.name);
        for (std::size_t row = 0; row < t.rows(); ++row) {
            if (skipped != nullptr && skipped->count(row) != 0) continue;
            std::vector<std::string> stored;
            const std::vector<std::string>* regenerated = nullptr;
            if (keys != nullptr) {
                const auto k = keys->find(row);
                if (k != keys->end()) regenerated = &k->second;
            }
            if (regenerated == nullptr) {
                for (const char* k : spec.key_items) stored.push_back(t.str(row, k, ""));
                regenerated = &stored;
            }
            const std::vector<std::string>& key = *regenerated;
            std::vector<std::pair<std::string, std::string>> extra;
            for (const ItemFacts& item : items) {
                const std::optional<std::string> v = t.raw(row, item.name);
                if (!v) continue;
                if (item.key) {
                    // A null key is filed too: the writer leaves out a
                    // column the model has no value for. A position-numbered
                    // id is filed even when it is the position, so it stays
                    // with its row when an earlier row is deleted.
                    if (*v != literal_raw(key[*item.key]) || item.positional) extra.emplace_back(item.name, *v);
                    continue;
                }
                if (held != nullptr && held->count({row, item.folded}) != 0) continue;
                extra.emplace_back(item.name, *v);
            }
            if (extra.empty()) continue;
            std::optional<std::size_t> element;
            if (elements != nullptr) {
                const auto e = elements->find(row);
                if (e != elements->end()) element = e->second;
            }
            const std::string row_key =
                element && *element < identities.size() ? identities[*element] : compose_key(key);
            s.extra_items[spec.category][row_key] = std::move(extra);
        }
    }
}

/// Skipped rows of owned categories, whole and in file order, items in
/// writer_order.
void collect_extra_rows(const gemmi::cif::Block& block, const std::vector<CategoryItems>& cats,
                        const RowLedger& ledger, Structure& s) {
    for (const CategoryItems& cat : cats) {
        const std::set<std::size_t>* rows = ledger.skipped_rows(cat.name);
        if (rows == nullptr || !is_owned_category(cat.name)) continue;
        const Table t = find_table(block, cat.name);
        RawCategory raw{cat.name, writer_order(*find_carrier(cat.name), cat.items), {}};
        for (std::size_t row : *rows) raw.rows.push_back(raw_row(t, row, raw.items));
        s.extra_rows.push_back(std::move(raw));
    }
}

bool is_private_category(const std::string& category) {
    return starts_with(lower(category), "_oeio_");
}

/// Categories no adapter consumes, as raw tables in file order.
void collect_extra_categories(const gemmi::cif::Block& block,
                              const std::vector<CategoryItems>& cats, Structure& s) {
    for (const CategoryItems& cat : cats) {
        if (is_owned_category(cat.name) || is_regenerated_category(cat.name) ||
            is_private_category(cat.name)) {
            continue;
        }
        const Table t = find_table(block, cat.name);
        RawCategory raw;
        raw.name = cat.name;
        raw.items = cat.items;
        for (std::size_t row = 0; row < t.rows(); ++row) raw.rows.push_back(raw_row(t, row, cat.items));
        s.extra_categories.push_back(std::move(raw));
    }
}

/// Value as written, or "" for a missing or null cell.
std::string text_of(const Table& t, std::size_t row, const std::string& item) {
    return t.str(row, item, "");
}

/// `_oeio_structure.<item>` in lower case, or "" when the block has none.
std::string private_flag(const gemmi::cif::Block& block, const std::string& item) {
    const Table st = find_table(block, "_oeio_structure");
    return st.rows() > 0 ? lower(st.str(0, item, "")) : std::string();
}

/// Author value of a residue field, else the label one (files such as
/// Schrodinger exports carry label columns only).
std::string auth_or_label(const Table& t, std::size_t row, const std::string& auth,
                          const std::string& label) {
    const std::string v = t.str(row, auth, "");
    return v.empty() ? t.str(row, label, "") : v;
}

/// Residue identity read from the given name, chain, number and insertion-code items.
ResidueId residue_at(const Table& t, std::size_t row, const std::string& comp,
                     const std::string& asym, const std::string& seq, const std::string& ins) {
    ResidueId id;
    id.name = t.str(row, comp, "");
    id.chain = t.str(row, asym, "");
    id.seq_num = t.integer_if(row, seq).value_or(0);
    id.icode = first_char_or_space(t.str(row, ins, ""));
    return id;
}

/// Reads a 3x3 matrix plus translation; missing items keep identity values.
/// A written "-0.00000" reads as 0, as wwPDB's PDB files print it.
bool read_transform(const Table& t, std::size_t row, const std::string& matrix,
                    const std::string& vector, Transform& out) {
    bool any = false;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const auto v = t.num(row, matrix + "[" + std::to_string(i + 1) + "][" +
                                          std::to_string(j + 1) + "]");
            if (v) out.m[i][j] = *v == 0.0 ? 0.0 : *v;
            any = any || v.has_value();
        }
        const auto v = t.num(row, vector + "[" + std::to_string(i + 1) + "]");
        if (v) out.t[i] = *v == 0.0 ? 0.0 : *v;
        any = any || v.has_value();
    }
    return any;
}

/// Lookups into models[0] shared by several carriers.
struct ModelIndex {
    std::map<std::string, std::string> label_asym_chain;           ///< label_asym_id -> auth chain
    std::map<std::string, const Residue*> by_label;                ///< "asym|seq" -> residue
    /// residue + Atom::name key -> element, from models[0], then for atoms
    /// only a later model has, from the first model that has them
    std::unordered_map<std::string, std::string> atom_element;
    /// residue + label_atom_id key -> Atom::name, filled like atom_element
    std::unordered_map<std::string, std::string> label_atom_name;
    std::map<std::string, const Chain*> residue_chain;             ///< "asym|seq" -> chain
    std::vector<std::pair<std::string, std::string>> entity_chain; ///< (entity, chain), first seen
    std::vector<std::pair<std::string, std::string>> entity_asym;  ///< (entity, label asym), first seen

    static std::string atom_key(const std::string& chain, int seq, char icode,
                                const std::string& name, const std::string& atom) {
        return residue_key(chain, seq, icode, name) + atom;
    }
    /// atom_key without its atom name, shared by a residue's atoms.
    static std::string residue_key(const std::string& chain, int seq, char icode, const std::string& name) {
        std::string key = chain;
        key += '|';
        key += std::to_string(seq);
        key += '|';
        key += icode;
        key += '|';
        key += name;
        key += '|';
        return key;
    }

    /// \param partner_atoms fill atom_element and label_atom_name, which only
    /// connection partners read; every atom of every model costs two keys.
    ModelIndex(const Structure& s, bool partner_atoms) {
        if (s.models.empty()) return;
        // Consecutive residues nearly always repeat the last pair noted, so
        // that check spares most scans of the list.
        auto note = [](std::vector<std::pair<std::string, std::string>>& v, const std::string& a,
                       const std::string& b) {
            if (!v.empty() && v.back().first == a && v.back().second == b) return;
            if (std::find(v.begin(), v.end(), std::make_pair(a, b)) == v.end()) v.emplace_back(a, b);
        };
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) {
                label_asym_chain.emplace(r.label_asym_id, c.auth_id);
                if (r.label_seq_id) {
                    const std::string key = r.label_asym_id + "|" + std::to_string(*r.label_seq_id);
                    by_label.emplace(key, &r);
                    residue_chain.emplace(key, &c);
                }
                if (!r.entity_id.empty()) {
                    note(entity_chain, r.entity_id, c.auth_id);
                    if (!r.label_asym_id.empty()) note(entity_asym, r.entity_id, r.label_asym_id);
                }
            }
        }
        if (!partner_atoms) return;
        // A partner names its atom by label_atom_id; models[0] decides the
        // author name, and an atom it lacks takes one from a later model.
        std::size_t atoms = 0;
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) atoms += r.atoms.size();
        }
        label_atom_name.reserve(atoms);
        atom_element.reserve(atoms);
        for (std::size_t mi = 0; mi < s.models.size(); ++mi) {
            for (const Chain& c : s.models[mi].chains) {
                for (const Residue& r : c.residues) {
                    const std::string prefix = residue_key(c.auth_id, r.seq_num, r.icode, r.name);
                    for (const Atom& a : r.atoms) {
                        std::string key = prefix + a.name;
                        // Most atoms have no label name of their own, so
                        // both maps take the same key.
                        const bool own_label = !a.label_name.empty() && a.label_name != a.name;
                        const bool added =
                            label_atom_name.emplace(own_label ? prefix + a.label_name : key, a.name).second;
                        if (mi == 0 || added) atom_element.emplace(std::move(key), a.element);
                    }
                }
            }
        }
    }
};

/// Model number as PDB records cite it: wwPDB writes 0 for single-model entries.
int pdb_model_number(const Structure& s, const Table& t, std::size_t row, const std::string& item) {
    return s.models.size() > 1 ? t.integer(row, item).value_or(0) : 0;
}

// --- header families ------------------------------------------------------------

void read_header(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    Metadata& m = s.meta;
    // Entry, keywords and title are held once; later rows are kept whole.
    const Table entry = find_table(block, "_entry");
    if (entry.rows() > 0) {
        m.entry_id = entry.str(0, "id", "");
        // Only a PDB id fits HEADER's idCode column; longer ids (Schrodinger's
        // "SYNTHETIC - 1") are not codes.
        if (m.entry_id.size() == 4) m.id_code = m.entry_id;
        ledger.rekey(entry, 0, {entry_key(m)});
    }
    ledger.skip_after_first(entry);
    const Table kw = find_table(block, "_struct_keywords");
    if (kw.rows() > 0) {
        m.classification = text_of(kw, 0, "pdbx_keywords");
        m.keywords = text_of(kw, 0, "text");
        ledger.hold(kw, 0, {"pdbx_keywords", "text"});
        ledger.rekey(kw, 0, {entry_key(m)});
    }
    ledger.skip_after_first(kw);
    const Table st = find_table(block, "_struct");
    if (st.rows() > 0) {
        m.title = text_of(st, 0, "title");
        ledger.hold(st, 0, "title");
        ledger.rekey(st, 0, {entry_key(m)});
    }
    ledger.skip_after_first(st);
    const Table status = find_table(block, "_pdbx_database_status");
    if (status.rows() > 0) m.deposition_date = status.str(0, "recvd_initial_deposition_date", "");
    // A row without a method or name is not one of the model's list entries,
    // nor is a repeated method, whose key the first row has.
    const Table exptl = find_table(block, "_exptl");
    for (std::size_t i = 0; i < exptl.rows(); ++i) {
        const std::string method = text_of(exptl, i, "method");
        if (method.empty() || !ledger.claim(exptl, i, {entry_key(m), method})) {
            ledger.skip(exptl.category, i);
        } else {
            m.methods.push_back(method);
        }
    }
    const Table authors = find_table(block, "_audit_author");
    for (std::size_t i = 0; i < authors.rows(); ++i) {
        const std::string name = authors.str(i, "name", "");
        if (name.empty()) {
            ledger.skip(authors.category, i);
        } else {
            m.authors.push_back(name);
            ledger.hold(authors, i, "name");
            ledger.rekey(authors, i, {ordinal_key(m.authors.size() - 1)});
            ledger.identify(authors, i, m.authors.size() - 1);
        }
    }

    // REMARK 2 precedence: refinement, then data collection, then EM.
    const Table refine = find_table(block, "_refine");
    const Table reflns = find_table(block, "_reflns");
    const Table em = find_table(block, "_em_3d_reconstruction");
    if (refine.rows() > 0) m.resolution = refine.num(0, "ls_d_res_high");
    if (!m.resolution && reflns.rows() > 0) m.resolution = reflns.num(0, "d_resolution_high");
    if (!m.resolution && em.rows() > 0) m.resolution = em.num(0, "resolution");
    // wwPDB has no carrier for NOT APPLICABLE, so it follows from the method,
    // unless oeio wrote a model that disagrees (a PDB file whose REMARK 2 was
    // not decoded, or that had none).
    const std::string flag = private_flag(block, "resolution_not_applicable");
    m.resolution_not_applicable = flag.empty() ? resolution_not_applicable_by_method(m) : flag == "yes";
}

void read_private(const gemmi::cif::Block& block, Structure& s) {
    const Table st = find_table(block, "_oeio_structure");
    if (st.rows() > 0) {
        const std::string v = lower(st.str(0, "model_numbers_explicit", ""));
        s.meta.model_numbers_explicit = v == "yes" || v == "y" || v == "true" || v == "1";
        s.meta.headerless = lower(st.str(0, "headerless", "")) == "yes";
        s.meta.pdb_title_without_molecule = lower(st.str(0, "pdb_title_without_molecule", "")) == "yes";
        s.meta.het_absent = st.str(0, "het_absent", "");
        s.meta.header_verbatim = st.str(0, "header_verbatim", "");
        s.meta.water_formul_absent = st.str(0, "water_formul_absent", "");
        s.meta.labels_derived = st.str(0, "labels_derived", "");
        // An empty title ('') is a title of its own.
        const std::optional<std::string> title = st.raw(0, "molecule_title");
        if (title && !is_null(*title)) s.meta.molecule_title = raw_literal(*title);
    }
    const Table het = find_table(block, "_oeio_het_text");
    for (std::size_t i = 0; i < het.rows(); ++i) {
        const std::string icode = het.str(i, "pdbx_PDB_ins_code", "");
        const ResidueId id{het.str(i, "auth_asym_id", ""), het.integer(i, "auth_seq_id").value_or(0),
                           icode.empty() ? ' ' : icode[0], het.str(i, "auth_comp_id", "")};
        s.het_text[het_key(id)] = het.str(i, "text", "");
    }
    const Table counts = find_table(block, "_oeio_het_count");
    for (std::size_t i = 0; i < counts.rows(); ++i) {
        const std::string icode = counts.str(i, "pdbx_PDB_ins_code", "");
        const ResidueId id{counts.str(i, "auth_asym_id", ""), counts.integer(i, "auth_seq_id").value_or(0),
                           icode.empty() ? ' ' : icode[0], counts.str(i, "auth_comp_id", "")};
        const std::optional<int> count = counts.integer(i, "count");
        const std::optional<int> atoms = counts.integer(i, "atoms");
        if (count && atoms) s.het_atom_counts[het_key(id)] = {*count, *atoms};
    }
    // mmCIF text keeps its case in the model and the PDB view upper-cases it,
    // unless oeio wrote the block from verbatim PDB text and said so.
    s.meta.pdb_text_upper =
        st.rows() == 0 || lower(st.str(0, "pdb_text_verbatim", "")) != "yes";
    // Every row comes back, mapped tags included: the writer emits only the
    // records no adapter could decode (a duplicate HET, a free-text COMPND),
    // so none of them repeats what the categories produce.
    const Table rec = find_table(block, "_oeio_pdb_record");
    struct Row {
        int ordinal;
        PdbRecord record;
        int position;
    };
    std::vector<Row> rows;
    for (std::size_t i = 0; i < rec.rows(); ++i) {
        PdbRecord r{fixed(rec.str(i, "tag", ""), 6), rec.str(i, "value", "")};
        rows.push_back({rec.integer(i, "ordinal").value_or(static_cast<int>(i) + 1), std::move(r),
                        rec.integer(i, "rank_position").value_or(-1)});
    }
    std::stable_sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) { return a.ordinal < b.ordinal; });
    const bool any_position = std::any_of(rows.begin(), rows.end(), [](const Row& r) { return r.position >= 0; });
    if (any_position) s.extra_pdb_positions.resize(s.extra_pdb_records.size(), -1);
    for (Row& r : rows) {
        s.extra_pdb_records.push_back(std::move(r.record));
        if (any_position) s.extra_pdb_positions.push_back(r.position);
    }
}

// --- entities, COMPND, SOURCE, SEQRES ---------------------------------------------

/// One of the three SOURCE carriers.
struct SourceTable {
    Table table;
    std::size_t position;    ///< index of the category in the block
};

/// Index of \p category among the block's categories; their count when absent.
std::size_t position_of(const std::vector<CategoryItems>& cats, const std::string& category) {
    const std::string name = lower(category);
    for (std::size_t i = 0; i < cats.size(); ++i) {
        if (lower(cats[i].name) == name) return i;
    }
    return cats.size();
}

/// Makes row \p row of \p src the modelled source row of \p e.
void take_source(const SourceTable& src, std::size_t row, RowLedger& ledger, Entity& e) {
    const Table& t = src.table;
    const auto value = [&t, row](const std::string& item) { return text_of(t, row, item); };
    e.source = derive_source(t.category, "", value);
    for (const TokenCarrier& tc : *source_token_carriers(t.category)) ledger.hold(t, row, tc.item, !value(tc.item).empty());
    e.source_category = t.category;
    e.source_id = t.str(row, "pdbx_src_id", "");
    ledger.rekey(t, row, {e.id, source_row_id(e)});
}

/// `_pdbx_poly_seq_scheme` is written as one row per (subchain, position) of
/// each entity, with author fields from the observed residue (`?` when
/// unobserved). A row is represented when it names such a position, once;
/// its entity and, for an observed residue, its author fields are held when
/// they match the model. Everything else (ndb_seq_num, hetero, the numbering
/// of unobserved residues) is filed in extra_items.
void read_scheme(const gemmi::cif::Block& block, const ModelIndex& index, RowLedger& ledger,
                 const Structure& s) {
    const Table scheme = find_table(block, "_pdbx_poly_seq_scheme");
    std::map<std::string, const Entity*> by_subchain;
    for (const Entity& e : s.entities) {
        for (const std::string& sc : e.subchains) by_subchain.emplace(sc, &e);
    }
    std::set<std::pair<std::string, std::string>> seen;
    for (std::size_t row = 0; row < scheme.rows(); ++row) {
        const std::string asym_id = scheme.str(row, "asym_id", "");
        const std::string seq_id = scheme.str(row, "seq_id", "");
        const auto e = by_subchain.find(asym_id);
        int pos = 0;
        if (e == by_subchain.end() || !parse_int(seq_id, pos) || pos < 1 ||
            static_cast<std::size_t>(pos) > e->second->sequence.size() ||
            e->second->sequence[static_cast<std::size_t>(pos) - 1] != scheme.str(row, "mon_id", "") ||
            !seen.insert({asym_id, seq_id}).second) {
            ledger.skip(scheme.category, row);
            continue;
        }
        ledger.hold_eq(scheme, row, "entity_id", e->second->id);
        ledger.rekey(scheme, row, {asym_id, std::to_string(pos), scheme.str(row, "mon_id", "")});
        const std::string key = asym_id + "|" + std::to_string(pos);
        const auto r = index.by_label.find(key);
        if (r == index.by_label.end()) continue;
        const Residue& res = *r->second;
        for (const char* item : {"pdb_seq_num", "auth_seq_num"}) {
            ledger.hold_eq(scheme, row, item, std::to_string(res.seq_num));
        }
        for (const char* item : {"pdb_mon_id", "auth_mon_id"}) ledger.hold_eq(scheme, row, item, res.name);
        ledger.hold_eq(scheme, row, "pdb_strand_id", index.residue_chain.at(key)->auth_id);
        ledger.hold_eq(scheme, row, "pdb_ins_code", res.icode == ' ' ? "" : std::string(1, res.icode));
    }
}

void read_entities(const gemmi::cif::Block& block, const std::vector<CategoryItems>& cats,
                   const ModelIndex& index, RowLedger& ledger, Structure& s) {
    const Table entity = find_table(block, "_entity");
    const Table poly = find_table(block, "_entity_poly");
    const Table seq = find_table(block, "_entity_poly_seq");
    const Table name_com = find_table(block, "_entity_name_com");
    const Table asym = find_table(block, "_struct_asym");
    // An entity's first source row in file order is the modelled one; the
    // Entity records which, so the writer can give its other items back.
    std::vector<SourceTable> sources = {
        {find_table(block, "_entity_src_gen"), 0},
        {find_table(block, "_entity_src_nat"), 0},
        {find_table(block, "_pdbx_entity_src_syn"), 0},
    };
    for (SourceTable& src : sources) src.position = position_of(cats, src.table.category);
    std::stable_sort(sources.begin(), sources.end(),
                     [](const SourceTable& a, const SourceTable& b) { return a.position < b.position; });

    // Rows the model takes. Every other row of these carriers (orphans, rows
    // of non-polymers, repeats) is kept whole.
    std::set<std::size_t> poly_taken, seq_taken, name_taken;
    std::set<std::pair<std::size_t, std::size_t>> source_taken;  // (source table, row)
    std::set<std::pair<std::string, std::string>> seen_positions;
    // Every polymer has _entity_poly.pdbx_strand_id, from which a CHAIN token
    // would follow, so oeio says when the model had no COMPND tokens at all.
    const Table private_flags = find_table(block, "_oeio_structure");
    const bool with_compnd =
        private_flags.rows() == 0 || lower(private_flags.str(0, "compnd_absent", "")) != "yes";
    const std::set<std::size_t> repeated_entities = repeated_keys(entity, "id");
    for (std::size_t row = 0; row < entity.rows(); ++row) {
        if (repeated_entities.count(row) != 0) {
            ledger.skip(entity.category, row);
            continue;
        }
        Entity e;
        e.id = entity.str(row, "id", "");
        e.type = entity.str(row, "type", "");
        e.description = entity.str(row, "pdbx_description", "");
        ledger.hold(entity, row, {"type", "pdbx_description"});
        bool strands_given = false;
        for (std::size_t p = 0; p < poly.rows(); ++p) {
            if (poly.str(p, "entity_id", "") != e.id || poly_taken.count(p) != 0) continue;
            e.polymer_type = poly.str(p, "type", "");
            const std::string strands = poly.str(p, "pdbx_strand_id", "");
            strands_given = !strands.empty();
            e.strand_ids = split_list(strands, ',');
            ledger.hold(poly, p, {"type", "pdbx_strand_id"});
            poly_taken.insert(p);
            break;
        }
        // Heterogeneous positions list several mon_ids under one num; the
        // first is the one the sequence keeps.
        for (std::size_t p = 0; p < seq.rows(); ++p) {
            if (seq.str(p, "entity_id", "") != e.id) continue;
            if (!seen_positions.insert({e.id, seq.str(p, "num", "")}).second) continue;
            e.sequence.push_back(seq.str(p, "mon_id", ""));
            ledger.rekey(seq, p, {e.id, ordinal_key(e.sequence.size() - 1), e.sequence.back()});
            seq_taken.insert(p);
        }
        const bool polymer = lower(e.type) == "polymer";
        if (polymer && !strands_given) {
            for (const auto& ec : index.entity_chain) {
                if (ec.first == e.id) e.strand_ids.push_back(ec.second);
            }
        }
        for (const auto& ea : index.entity_asym) {
            if (ea.first == e.id) e.subchains.push_back(ea.second);
        }
        for (std::size_t a = 0; a < asym.rows(); ++a) {
            const std::string id = asym.str(a, "id", "");
            if (asym.str(a, "entity_id", "") == e.id &&
                std::find(e.subchains.begin(), e.subchains.end(), id) == e.subchains.end()) {
                e.subchains.push_back(id);
            }
        }

        // wwPDB lists only polymer entities under COMPND and SOURCE MOL_IDs,
        // so only a polymer's row holds the COMPND-only items.
        const std::string method = lower(entity.str(row, "src_method", ""));
        if (polymer && with_compnd) {
            std::string synonym;
            for (std::size_t n = 0; n < name_com.rows(); ++n) {
                if (name_com.str(n, "entity_id", "") != e.id || name_taken.count(n) != 0) continue;
                const std::string name = text_of(name_com, n, "name");
                if (name.empty()) continue;
                synonym = name;
                ledger.hold(name_com, n, "name");
                name_taken.insert(n);
                break;
            }
            CompndItems items;
            items.description = e.description;
            items.chains = join(e.strand_ids, ", ");
            items.fragment = text_of(entity, row, "pdbx_fragment");
            items.synonym = synonym;
            items.ec = text_of(entity, row, "pdbx_ec");
            items.src_method = method;
            items.mutation = entity.str(row, "pdbx_mutation", "");
            items.details = text_of(entity, row, "details");
            e.compnd = derive_compnd(items);
            for (const char* item : {"pdbx_fragment", "pdbx_ec", "details"}) {
                ledger.hold(entity, row, item, !text_of(entity, row, item).empty());
            }
        }
        if (polymer) {
            bool any = false;
            for (std::size_t k = 0; k < sources.size() && !any; ++k) {
                const Table& t = sources[k].table;
                for (std::size_t r = 0; r < t.rows(); ++r) {
                    if (t.str(r, "entity_id", "") != e.id || source_taken.count({k, r}) != 0) continue;
                    take_source(sources[k], r, ledger, e);
                    source_taken.insert({k, r});
                    any = true;
                    break;
                }
            }
            if (!any) e.source = derive_source("", method, [](const std::string&) { return std::string(); });
        }
        s.entities.push_back(std::move(e));
    }

    // Token lists the carriers cannot reproduce, which oeio wrote in order.
    // A null value stands for the value derived above from the token's item,
    // so an edit of that item reaches the token; a literal "." or "?" is
    // written quoted, which raw values keep apart from a null.
    struct GivenToken {
        int ordinal;
        SpecToken token;
        bool from_item;
    };
    const Table given = find_table(block, "_oeio_entity_token");
    std::map<std::pair<std::string, std::string>, std::vector<GivenToken>> lists;
    for (std::size_t row = 0; row < given.rows(); ++row) {
        auto& list = lists[{given.str(row, "entity_id", ""), upper(given.str(row, "record", ""))}];
        const std::string name = given.str(row, "token", "");
        if (name.empty()) continue;  // the entity has no tokens
        const std::optional<std::string> value = given.raw(row, "value");
        const bool from_item = !value || is_null(*value);
        list.push_back({given.integer(row, "ordinal").value_or(static_cast<int>(row) + 1),
                        {name, from_item ? std::string() : raw_literal(*value)}, from_item});
    }
    for (auto& [key, list] : lists) {
        std::stable_sort(list.begin(), list.end(),
                         [](const GivenToken& a, const GivenToken& b) { return a.ordinal < b.ordinal; });
        for (Entity& e : s.entities) {
            if (e.id != key.first || (key.second != "COMPND" && key.second != "SOURCE")) continue;
            std::vector<SpecToken>& tokens = key.second == "COMPND" ? e.compnd : e.source;
            const std::vector<SpecToken> derived = std::move(tokens);
            tokens.clear();
            for (const GivenToken& t : list) {
                if (!t.from_item) {
                    tokens.push_back(t.token);
                    continue;
                }
                // An item edited to null drops its token.
                const auto d = std::find_if(derived.begin(), derived.end(),
                                            [&t](const SpecToken& x) { return x.first == t.token.first; });
                if (d != derived.end()) tokens.push_back(*d);
            }
        }
    }

    for (std::size_t p = 0; p < poly.rows(); ++p) {
        if (poly_taken.count(p) == 0) ledger.skip(poly.category, p);
    }
    for (std::size_t p = 0; p < seq.rows(); ++p) {
        if (seq_taken.count(p) == 0) ledger.skip(seq.category, p);
    }
    for (std::size_t n = 0; n < name_com.rows(); ++n) {
        if (name_taken.count(n) == 0) ledger.skip(name_com.category, n);
    }
    for (std::size_t k = 0; k < sources.size(); ++k) {
        for (std::size_t r = 0; r < sources[k].table.rows(); ++r) {
            if (source_taken.count({k, r}) == 0) ledger.skip(sources[k].table.category, r);
        }
    }
    read_scheme(block, index, ledger, s);
}

// --- DBREF, SEQADV, MODRES ----------------------------------------------------------

void read_references(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    const Table ref = find_table(block, "_struct_ref");
    const Table seq = find_table(block, "_struct_ref_seq");
    // A _struct_ref row is held through the DbRefs of the alignments citing
    // it; its accession only while every one of them keeps it. DbRef does
    // not hold ref_id itself, so that stays in extra_items.
    std::vector<bool> cited(ref.rows(), false), accession_held(ref.rows(), true);
    for (std::size_t row = 0; row < seq.rows(); ++row) {
        DbRef d;
        const std::string ref_id = seq.str(row, "ref_id", "");
        std::size_t cited_row = ref.rows();
        for (std::size_t r = 0; r < ref.rows(); ++r) {
            if (ref.str(r, "id", "") != ref_id) continue;
            d.db_name = ref.str(r, "db_name", "");
            d.db_id_code = ref.str(r, "db_code", "");
            d.db_accession = ref.str(r, "pdbx_db_accession", "");
            ledger.hold(ref, r, {"db_name", "db_code"});
            cited[r] = true;
            cited_row = r;
            break;
        }
        ledger.rekey(seq, row, {ordinal_key(row)});
        ledger.identify(seq, row, row);
        ledger.hold(seq, row, {"pdbx_PDB_id_code", "pdbx_strand_id", "pdbx_auth_seq_align_beg",
                               "pdbx_auth_seq_align_end", "pdbx_db_accession", "db_align_beg",
                               "db_align_end"});
        for (const char* ins : {"pdbx_seq_align_beg_ins_code", "pdbx_seq_align_end_ins_code",
                                "pdbx_db_align_beg_ins_code", "pdbx_db_align_end_ins_code"}) {
            ledger.hold_char(seq, row, ins);
        }
        d.id_code = seq.str(row, "pdbx_PDB_id_code", "");
        d.chain = seq.str(row, "pdbx_strand_id", "");
        d.seq_begin = seq.integer(row, "pdbx_auth_seq_align_beg").value_or(0);
        d.ins_begin = first_char_or_space(seq.str(row, "pdbx_seq_align_beg_ins_code", ""));
        d.seq_end = seq.integer(row, "pdbx_auth_seq_align_end").value_or(0);
        d.ins_end = first_char_or_space(seq.str(row, "pdbx_seq_align_end_ins_code", ""));
        const std::string accession = seq.str(row, "pdbx_db_accession", "");
        if (!accession.empty()) d.db_accession = accession;
        if (cited_row < ref.rows() && ref.str(cited_row, "pdbx_db_accession", "") != d.db_accession) {
            accession_held[cited_row] = false;
        }
        d.db_seq_begin = seq.integer(row, "db_align_beg").value_or(0);
        d.db_ins_begin = first_char_or_space(seq.str(row, "pdbx_db_align_beg_ins_code", ""));
        d.db_seq_end = seq.integer(row, "db_align_end").value_or(0);
        d.db_ins_end = first_char_or_space(seq.str(row, "pdbx_db_align_end_ins_code", ""));
        // Values that overflow the DBREF columns take the DBREF1/DBREF2 form.
        d.long_form = d.db_accession.size() > 8 || d.db_id_code.size() > 12 ||
                      d.db_seq_begin > 99999 || d.db_seq_end > 99999;
        s.dbrefs.push_back(d);
    }
    for (std::size_t r = 0; r < ref.rows(); ++r) {
        if (cited[r]) {
            ledger.hold(ref, r, "pdbx_db_accession", accession_held[r]);
        } else {
            ledger.skip(ref.category, r);
        }
    }

    const Table dif = find_table(block, "_struct_ref_seq_dif");
    for (std::size_t row = 0; row < dif.rows(); ++row) {
        ledger.hold(dif, row, {"pdbx_pdb_id_code", "mon_id", "pdbx_pdb_strand_id", "pdbx_auth_seq_num",
                               "pdbx_seq_db_name", "pdbx_seq_db_accession_code", "db_mon_id",
                               "pdbx_seq_db_seq_num", "details"});
        ledger.hold_char(dif, row, "pdbx_pdb_ins_code");
        ledger.rekey(dif, row, {ordinal_key(row)});
        ledger.identify(dif, row, row);
        SeqAdv a;
        a.id_code = dif.str(row, "pdbx_pdb_id_code", "");
        a.res.name = dif.str(row, "mon_id", "");
        a.res.chain = dif.str(row, "pdbx_pdb_strand_id", "");
        a.res.seq_num = dif.integer(row, "pdbx_auth_seq_num").value_or(0);
        a.res.icode = first_char_or_space(dif.str(row, "pdbx_pdb_ins_code", ""));
        a.db_name = dif.str(row, "pdbx_seq_db_name", "");
        a.db_accession = dif.str(row, "pdbx_seq_db_accession_code", "");
        a.db_res = dif.str(row, "db_mon_id", "");
        const auto db_seq = dif.integer(row, "pdbx_seq_db_seq_num");
        if (db_seq) a.db_seq = *db_seq;
        a.conflict = text_of(dif, row, "details");
        s.seqadvs.push_back(a);
    }

    const Table mod = find_table(block, "_pdbx_struct_mod_residue");
    for (std::size_t row = 0; row < mod.rows(); ++row) {
        ModRes m;
        m.id_code = s.meta.id_code;
        m.res = residue_at(mod, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
        m.std_res = mod.str(row, "parent_comp_id", "");
        m.comment = text_of(mod, row, "details");
        ledger.hold_residue(mod, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
        ledger.hold(mod, row, {"parent_comp_id", "details"});
        ledger.rekey(mod, row, {ordinal_key(row)});
        ledger.identify(mod, row, row);
        s.modres.push_back(m);
    }
}

// --- HET groups ---------------------------------------------------------------------

/// FORMUL numbers as wwPDB assigns them (derived_formul_numbers), except for
/// the components oeio listed in `_oeio_formul` (a PDB file that numbered its
/// FORMUL records otherwise).
void assign_formul_numbers(const gemmi::cif::Block& block, Structure& s) {
    std::map<std::string, int> numbers = derived_formul_numbers(s);
    const Table given = find_table(block, "_oeio_formul");
    for (std::size_t row = 0; row < given.rows(); ++row) {
        const std::optional<int> n = given.integer(row, "number");
        if (n) numbers[given.str(row, "comp_id", "")] = *n;
    }
    for (Component& c : s.components) {
        const auto it = numbers.find(c.id);
        if (it != numbers.end()) c.formul_number = it->second;
    }
}

/// Fills Component templates from `_chem_comp_atom` and `_chem_comp_bond`.
/// Both categories are regenerated (spec 6.1), so only the items the writer
/// emits are read and nothing goes to extra_items. A template whose comp_id
/// has no `_chem_comp` row gets a Component of its own, so the template still
/// reaches to_oemol and the written file.
void read_templates(const gemmi::cif::Block& block, Structure& s) {
    std::map<std::string, std::size_t> index;
    for (std::size_t i = 0; i < s.components.size(); ++i) index.emplace(s.components[i].id, i);
    const auto component = [&](const std::string& id) -> Component& {
        auto it = index.find(id);
        if (it == index.end()) {
            s.components.emplace_back();
            s.components.back().id = id;
            it = index.emplace(id, s.components.size() - 1).first;
        }
        Component& c = s.components[it->second];
        c.has_template = true;
        return c;
    };
    const Table atoms = find_table(block, "_chem_comp_atom");
    for (std::size_t row = 0; row < atoms.rows(); ++row) {
        Component& c = component(atoms.str(row, "comp_id", ""));
        c.atoms.push_back({atoms.str(row, "atom_id", ""), atoms.str(row, "type_symbol", ""),
                           atoms.integer(row, "charge")});
    }
    const Table bonds = find_table(block, "_chem_comp_bond");
    for (std::size_t row = 0; row < bonds.rows(); ++row) {
        Component& c = component(bonds.str(row, "comp_id", ""));
        const std::string order = bonds.str(row, "value_order", "");
        const bool aromatic =
            upper(bonds.str(row, "pdbx_aromatic_flag", "")) == "Y" || lower(order) == "arom";
        c.bonds.push_back({bonds.str(row, "atom_id_1", ""), bonds.str(row, "atom_id_2", ""),
                           value_order_number(order), aromatic});
    }
}

void read_components(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    const Table comp = find_table(block, "_chem_comp");
    const std::set<std::size_t> repeated = repeated_keys(comp, "id");
    for (std::size_t row = 0; row < comp.rows(); ++row) {
        if (repeated.count(row) != 0) {
            ledger.skip(comp.category, row);
            continue;
        }
        ledger.hold(comp, row, {"type", "name", "pdbx_synonyms"});
        Component c;
        c.id = comp.str(row, "id", "");
        c.type = comp.str(row, "type", "");
        c.name = text_of(comp, row, "name");
        c.synonyms = text_of(comp, row, "pdbx_synonyms");
        const std::string formula = comp.str(row, "formula", "");
        c.formula = pdb_formula(formula);
        // The formula is held in PDB form; only one the writer converts back
        // exactly is held, any other ("Zn +2", "(C6 H10 O5)n") stays raw.
        ledger.hold(comp, row, "formula", mmcif_formula(c.formula) == formula);
        s.components.push_back(std::move(c));
    }
    read_templates(block, s);
    assign_formul_numbers(block, s);
}

// --- HELIX, SHEET ---------------------------------------------------------------------

void read_helices(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    const Table conf = find_table(block, "_struct_conf");
    std::set<std::string> helix_types;  // as written; the writer lists these
    for (std::size_t row = 0; row < conf.rows(); ++row) {
        // Other conformation types (turns, strands in old files) are not HELIX.
        const std::string type = upper(conf.str(row, "conf_type_id", "HELX_P"));
        if (!starts_with(type, "HELX")) {
            ledger.skip(conf.category, row);
            continue;
        }
        helix_types.insert(conf.str(row, "conf_type_id", "HELX_P"));
        Helix h;
        h.serial = static_cast<int>(s.helices.size()) + 1;
        h.id = conf.str(row, "pdbx_PDB_helix_id", conf.str(row, "id", ""));
        h.begin = residue_at(conf, row, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                             "pdbx_beg_PDB_ins_code");
        h.end = residue_at(conf, row, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                           "pdbx_end_PDB_ins_code");
        h.helix_class = conf.integer_if(row, "pdbx_PDB_helix_class").value_or(1);
        h.comment = text_of(conf, row, "details");
        h.length = conf.integer_if(row, "pdbx_PDB_helix_length").value_or(0);
        s.helices.push_back(h);
        ledger.rekey(conf, row, {helix_conf_id(s.helices.size() - 1)});
        ledger.identify(conf, row, s.helices.size() - 1);
        // Helix keeps no conformation type, so conf_type_id stays in extra_items.
        ledger.hold(conf, row, {"pdbx_PDB_helix_id", "details"});
        ledger.hold_int(conf, row, "pdbx_PDB_helix_class");
        ledger.hold_int(conf, row, "pdbx_PDB_helix_length");
        ledger.hold_residue(conf, row, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                            "pdbx_beg_PDB_ins_code");
        ledger.hold_residue(conf, row, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                            "pdbx_end_PDB_ins_code");
    }
    const Table types = find_table(block, "_struct_conf_type");
    for (std::size_t row = 0; row < types.rows(); ++row) {
        if (helix_types.count(types.str(row, "id", "")) == 0) ledger.skip(types.category, row);
    }
}

void read_sheets(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    const Table sheet = find_table(block, "_struct_sheet");
    const Table order = find_table(block, "_struct_sheet_order");
    const Table range = find_table(block, "_struct_sheet_range");
    const Table hbond = find_table(block, "_pdbx_struct_sheet_hbond");
    const auto find_sheet = [&s](const std::string& id) -> Sheet& {
        for (Sheet& sh : s.sheets) {
            if (sh.id == id) return sh;
        }
        s.sheets.emplace_back();
        s.sheets.back().id = id;
        return s.sheets.back();
    };
    const std::set<std::size_t> repeated = repeated_keys(sheet, "id");
    for (std::size_t row = 0; row < sheet.rows(); ++row) {
        if (repeated.count(row) != 0) {
            ledger.skip(sheet.category, row);
            continue;
        }
        find_sheet(sheet.str(row, "id", "")).num_strands =
            sheet.integer_if(row, "number_strands").value_or(0);
        ledger.hold_int(sheet, row, "number_strands");
    }
    // Order and hydrogen-bond rows are held by the strand they describe; rows
    // naming no strand of the sheet, and repeats, are kept whole.
    std::set<std::size_t> order_taken, hbond_taken;
    for (std::size_t row = 0; row < range.rows(); ++row) {
        const std::string sheet_id = range.str(row, "sheet_id", "");
        const std::string range_id = range.str(row, "id", "");
        Sheet& sh = find_sheet(sheet_id);
        Strand st;
        const int number = std::atoi(range_id.c_str());
        st.strand = number > 0 ? number : static_cast<int>(sh.strands.size()) + 1;
        st.begin = residue_at(range, row, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                              "pdbx_beg_PDB_ins_code");
        st.end = residue_at(range, row, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                            "pdbx_end_PDB_ins_code");
        ledger.hold_residue(range, row, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                            "pdbx_beg_PDB_ins_code");
        ledger.hold_residue(range, row, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                            "pdbx_end_PDB_ins_code");
        ledger.rekey(range, row, {sheet_id, strand_range_id(st)});
        // A strand's sense and registration are stated relative to the strand
        // before it, in the first row whose second range is this strand. The
        // writer states them for every strand but the first, so rows naming
        // the first strand of a sheet are kept whole.
        const std::string prev_id = sh.strands.empty() ? std::string() : strand_range_id(sh.strands.back());
        for (std::size_t o = 0; o < order.rows() && !sh.strands.empty(); ++o) {
            if (order.str(o, "sheet_id", "") != sheet_id ||
                order.str(o, "range_id_2", "") != range_id) {
                continue;
            }
            const std::string sense = order.str(o, "sense", "");
            st.sense = lower(sense) == "parallel" ? 1 : lower(sense) == "anti-parallel" ? -1 : 0;
            // Only the dictionary's spelling comes back from the sense number.
            ledger.hold(order, o, "sense", sense == "parallel" || sense == "anti-parallel");
            ledger.rekey(order, o, {sheet_id, prev_id, strand_range_id(st)});
            order_taken.insert(o);
            break;
        }
        for (std::size_t b = 0; b < hbond.rows() && !sh.strands.empty(); ++b) {
            if (hbond.str(b, "sheet_id", "") != sheet_id ||
                hbond.str(b, "range_id_2", "") != range_id) {
                continue;
            }
            st.cur_atom = auth_or_label(hbond, b, "range_2_auth_atom_id", "range_2_label_atom_id");
            st.cur = residue_at(hbond, b, "range_2_auth_comp_id", "range_2_auth_asym_id",
                                "range_2_auth_seq_id", "range_2_PDB_ins_code");
            st.prev_atom = auth_or_label(hbond, b, "range_1_auth_atom_id", "range_1_label_atom_id");
            st.prev = residue_at(hbond, b, "range_1_auth_comp_id", "range_1_auth_asym_id",
                                 "range_1_auth_seq_id", "range_1_PDB_ins_code");
            ledger.hold_eq(hbond, b, "range_2_auth_atom_id", st.cur_atom);
            ledger.hold_eq(hbond, b, "range_1_auth_atom_id", st.prev_atom);
            ledger.hold_residue(hbond, b, "range_2_auth_comp_id", "range_2_auth_asym_id",
                                "range_2_auth_seq_id", "range_2_PDB_ins_code");
            ledger.hold_residue(hbond, b, "range_1_auth_comp_id", "range_1_auth_asym_id",
                                "range_1_auth_seq_id", "range_1_PDB_ins_code");
            ledger.rekey(hbond, b, {sheet_id, prev_id, strand_range_id(st)});
            hbond_taken.insert(b);
            break;
        }
        sh.strands.push_back(st);
    }
    for (std::size_t o = 0; o < order.rows(); ++o) {
        if (order_taken.count(o) == 0) ledger.skip(order.category, o);
    }
    for (std::size_t b = 0; b < hbond.rows(); ++b) {
        if (hbond_taken.count(b) == 0) ledger.skip(hbond.category, b);
    }
}

// --- SSBOND, LINK, CISPEP, SITE ------------------------------------------------------------

ConnPartner read_partner(const Table& t, std::size_t row, const std::string& n,
                         const ModelIndex& index, RowLedger& ledger) {
    const std::string p = "ptnr" + n + "_";
    const std::string x = "pdbx_ptnr" + n + "_";
    ConnPartner c;
    if (t.str(row, p + "auth_seq_id", "").empty()) {
        // Label-only partners (Schrodinger exports) resolve through the atoms.
        const std::string key =
            t.str(row, p + "label_asym_id", "") + "|" + t.str(row, p + "label_seq_id", "");
        const auto it = index.by_label.find(key);
        if (it != index.by_label.end()) {
            c.res = {index.residue_chain.at(key)->auth_id, it->second->seq_num, it->second->icode,
                     it->second->name};
        } else {
            c.res.chain = t.str(row, p + "label_asym_id", "");
            c.res.name = t.str(row, p + "label_comp_id", "");
            c.res.seq_num = t.integer(row, p + "label_seq_id").value_or(0);
        }
        // Author items beside a null auth_seq_id count only where they agree.
        ledger.hold_eq(t, row, p + "auth_asym_id", c.res.chain);
        ledger.hold_eq(t, row, p + "auth_comp_id", c.res.name);
        ledger.hold_eq(t, row, x + "PDB_ins_code", c.res.icode == ' ' ? "" : std::string(1, c.res.icode));
    } else {
        c.res = residue_at(t, row, p + "auth_comp_id", p + "auth_asym_id", p + "auth_seq_id",
                           x + "PDB_ins_code");
        ledger.hold_residue(t, row, p + "auth_comp_id", p + "auth_asym_id", p + "auth_seq_id",
                            x + "PDB_ins_code");
    }
    // The partner names its atom by label_atom_id, but the model resolves
    // atoms by Atom::name (auth_atom_id): translate where the two differ and
    // file the label value so the written row keeps it.
    c.atom = t.str(row, p + "label_atom_id", "");
    const auto named = index.label_atom_name.find(
        ModelIndex::atom_key(c.res.chain, c.res.seq_num, c.res.icode, c.res.name, c.atom));
    if (named != index.label_atom_name.end()) c.atom = named->second;
    c.alt_loc = first_char_or_space(t.str(row, x + "label_alt_id", ""));
    const std::string symmetry = t.str(row, p + "symmetry", "");
    c.symmetry = symmetry;
    c.symmetry.erase(std::remove(c.symmetry.begin(), c.symmetry.end(), '_'), c.symmetry.end());
    ledger.hold_eq(t, row, p + "label_atom_id", c.atom);
    ledger.hold_char(t, row, x + "label_alt_id");
    // "1555" gives back only the dictionary form "1_555".
    const std::size_t digits = c.symmetry.size();
    ledger.hold(t, row, p + "symmetry",
                symmetry.empty() ||
                    (digits > 3 && symmetry == c.symmetry.substr(0, digits - 3) + "_" +
                                                   c.symmetry.substr(digits - 3)));
    const auto el = index.atom_element.find(
        ModelIndex::atom_key(c.res.chain, c.res.seq_num, c.res.icode, c.res.name, c.atom));
    c.element = derived_conn_element(c, el == index.atom_element.end() ? nullptr : &el->second);
    return c;
}

/// Model numbers are held for multi-model entries; a single-model entry
/// holds only the number of its one model (records cite it as 0).
void hold_model_number(RowLedger& ledger, const Structure& s, const Table& t, std::size_t row,
                       const std::string& item) {
    const int only = s.models.empty() ? 1 : s.models[0].number;
    ledger.hold(t, row, item, s.models.size() > 1 || t.str(row, item, "") == std::to_string(only));
}

void read_connections(const gemmi::cif::Block& block, const ModelIndex& index, RowLedger& ledger,
                      Structure& s) {
    const Table conn = find_table(block, "_struct_conn");
    int disulfides = 0;
    std::vector<std::string> written_ids;  // _struct_conn.id of each connection
    for (std::size_t row = 0; row < conn.rows(); ++row) {
        Connection c;
        c.type = lower(conn.str(row, "conn_type_id", ""));
        ledger.hold_eq(conn, row, "conn_type_id", c.type);
        ledger.hold(conn, row, "pdbx_dist_value");
        c.p1 = read_partner(conn, row, "1", index, ledger);
        c.p2 = read_partner(conn, row, "2", index, ledger);
        if (c.type == "disulf") {
            // Alternate-location rows of one bridge share its SSBOND serial.
            const auto same = std::find_if(
                s.connections.begin(), s.connections.end(), [&c](const Connection& o) {
                    return o.type == "disulf" && same_residue(o.p1.res, c.p1.res) &&
                           same_residue(o.p2.res, c.p2.res);
                });
            c.serial = same == s.connections.end() ? ++disulfides : same->serial;
        }
        c.distance = conn.num(row, "pdbx_dist_value");
        s.connections.push_back(c);
        written_ids.push_back(conn.str(row, "id", ""));
        ledger.rekey(conn, row, {conn_id(s.connections, s.connections.size() - 1)});
        ledger.identify(conn, row, s.connections.size() - 1);
    }
    // A partner element the name rules above would not give (an absent HEM FE).
    const Table elements = find_table(block, "_oeio_conn_element");
    for (std::size_t row = 0; row < elements.rows(); ++row) {
        const auto k = std::find(written_ids.begin(), written_ids.end(), elements.str(row, "conn_id", ""));
        if (k == written_ids.end()) continue;
        Connection& c = s.connections[static_cast<std::size_t>(k - written_ids.begin())];
        const std::string partner = elements.str(row, "partner", "");
        if (partner == "1") c.p1.element = elements.str(row, "element", "");
        if (partner == "2") c.p2.element = elements.str(row, "element", "");
    }
    // The writer lists the connection types in use.
    const Table conn_type = find_table(block, "_struct_conn_type");
    for (std::size_t row = 0; row < conn_type.rows(); ++row) {
        const std::string id = lower(conn_type.str(row, "id", ""));
        if (std::none_of(s.connections.begin(), s.connections.end(),
                         [&id](const Connection& c) { return c.type == id; })) {
            ledger.skip(conn_type.category, row);
        } else {
            ledger.rekey(conn_type, row, {id});
        }
    }

    const Table cis = find_table(block, "_struct_mon_prot_cis");
    for (std::size_t row = 0; row < cis.rows(); ++row) {
        CisPep c;
        c.serial = cis.integer(row, "pdbx_id").value_or(static_cast<int>(row) + 1);
        c.pep1 = residue_at(cis, row, "auth_comp_id", "auth_asym_id", "auth_seq_id",
                            "pdbx_PDB_ins_code");
        c.pep2 = residue_at(cis, row, "pdbx_auth_comp_id_2", "pdbx_auth_asym_id_2",
                            "pdbx_auth_seq_id_2", "pdbx_PDB_ins_code_2");
        c.model = pdb_model_number(s, cis, row, "pdbx_PDB_model_num");
        c.angle = cis.num(row, "pdbx_omega_angle").value_or(0.0);
        s.cispeps.push_back(c);
        ledger.hold_residue(cis, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code");
        ledger.hold_residue(cis, row, "pdbx_auth_comp_id_2", "pdbx_auth_asym_id_2",
                            "pdbx_auth_seq_id_2", "pdbx_PDB_ins_code_2");
        ledger.hold(cis, row, "pdbx_omega_angle");
        hold_model_number(ledger, s, cis, row, "pdbx_PDB_model_num");
        ledger.rekey(cis, row, {std::to_string(c.serial)});
        ledger.identify(cis, row, s.cispeps.size() - 1);
    }

    const Table site = find_table(block, "_struct_site");
    const Table gen = find_table(block, "_struct_site_gen");
    const auto find_site = [&s](const std::string& id) -> Site& {
        for (Site& st : s.sites) {
            if (st.id == id) return st;
        }
        s.sites.emplace_back();
        s.sites.back().id = id;
        return s.sites.back();
    };
    const std::set<std::size_t> repeated_sites = repeated_keys(site, "id");
    for (std::size_t row = 0; row < site.rows(); ++row) {
        if (repeated_sites.count(row) != 0) {
            ledger.skip(site.category, row);
            continue;
        }
        Site& st = find_site(site.str(row, "id", ""));
        st.evidence = site.str(row, "pdbx_evidence_code", "");
        st.description = site.str(row, "details", "");
        ledger.hold(site, row, {"pdbx_evidence_code", "details"});
    }
    // The writer numbers site residues 1..n site by site.
    std::vector<std::pair<std::size_t, std::size_t>> gen_slot;  // (site, residue) per row
    for (std::size_t row = 0; row < gen.rows(); ++row) {
        Site& st = find_site(gen.str(row, "site_id", ""));
        st.residues.push_back(residue_at(gen, row, "auth_comp_id", "auth_asym_id", "auth_seq_id",
                                         "pdbx_auth_ins_code"));
        gen_slot.emplace_back(static_cast<std::size_t>(&st - s.sites.data()), st.residues.size() - 1);
        ledger.hold(gen, row, "site_id");
        ledger.hold_residue(gen, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "pdbx_auth_ins_code");
    }
    std::vector<std::size_t> first(s.sites.size(), 0);
    for (std::size_t i = 1; i < s.sites.size(); ++i) first[i] = first[i - 1] + s.sites[i - 1].residues.size();
    for (std::size_t row = 0; row < gen.rows(); ++row) {
        const std::size_t element = first[gen_slot[row].first] + gen_slot[row].second;
        ledger.rekey(gen, row, {ordinal_key(element)});
        ledger.identify(gen, row, element);
    }
}

// --- CRYST1, ORIGX, SCALE, MTRIX --------------------------------------------------------------

void read_crystal(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    Crystal& c = s.crystal;
    const Table cell = find_table(block, "_cell");
    const Table sites = find_table(block, "_atom_sites");
    const Table sym = find_table(block, "_symmetry");
    if (cell.rows() > 0) {
        c.has_cell = true;
        c.a = cell.num_if(0, "length_a").value_or(c.a);
        c.b = cell.num_if(0, "length_b").value_or(c.b);
        c.c = cell.num_if(0, "length_c").value_or(c.c);
        c.alpha = cell.num_if(0, "angle_alpha").value_or(c.alpha);
        c.beta = cell.num_if(0, "angle_beta").value_or(c.beta);
        c.gamma = cell.num_if(0, "angle_gamma").value_or(c.gamma);
        c.z = cell.integer_if(0, "Z_PDB");
        if (!c.z && private_flag(block, "cell_z_absent") != "yes") c.z = 1;
        for (const char* item : {"length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"}) {
            ledger.hold_num(cell, 0, item);
        }
        ledger.hold_int(cell, 0, "Z_PDB");
        if (sym.rows() > 0) ledger.hold(sym, 0, "space_group_name_H-M");
        const Table group = find_table(block, "_space_group");
        c.space_group = sym.rows() > 0 ? sym.str(0, "space_group_name_H-M", "") : std::string();
        // Schrodinger exports carry only the DDL2 _space_group category.
        if (c.space_group.empty() && group.rows() > 0) c.space_group = group.str(0, "name_H-M_alt", "");
    } else if (sites.rows() > 0 && private_flag(block, "cell_absent") != "yes") {
        // wwPDB writes a unit CRYST1 for entries without a cell (NMR), next
        // to the SCALE rows that _atom_sites carries. A PDB file need not, so
        // oeio says when its model has SCALE without CRYST1.
        c.has_cell = true;
        c.space_group = "P 1";
    }
    const Table origx = find_table(block, "_database_PDB_matrix");
    if (origx.rows() > 0) {
        c.has_origx = read_transform(origx, 0, "origx", "origx_vector", c.origx);
        ledger.hold(origx, 0, transform_items("origx", "origx_vector"));
    } else {
        // wwPDB files always carry ORIGX; without _database_PDB_matrix it is
        // the identity (3HTB). The same flag rule as for the cell applies.
        c.has_origx = sites.rows() > 0 && private_flag(block, "origx_absent") != "yes";
    }
    if (sites.rows() > 0) {
        c.has_scale = read_transform(sites, 0, "fract_transf_matrix", "fract_transf_vector", c.scale);
        ledger.hold(sites, 0, transform_items("fract_transf_matrix", "fract_transf_vector"));
    }
    // The crystal is held once, and a carrier row with nothing for the model
    // to hold is one the writer would not produce.
    for (const Table* t : {&cell, &sym, &origx, &sites}) {
        if (t->rows() > 0) ledger.rekey(*t, 0, {entry_key(s.meta)});
    }
    ledger.skip_after_first(cell);
    ledger.skip_after_first(sym);
    ledger.skip_after_first(origx);
    ledger.skip_after_first(sites);
    if (sym.rows() > 0 && !c.has_cell) ledger.skip(sym.category, 0);
    if (origx.rows() > 0 && !c.has_origx) ledger.skip(origx.category, 0);
    if (sites.rows() > 0 && !c.has_scale) ledger.skip(sites.category, 0);
    const Table ncs = find_table(block, "_struct_ncs_oper");
    for (std::size_t row = 0; row < ncs.rows(); ++row) {
        Crystal::Ncs n;
        const int id = std::atoi(ncs.str(row, "id", "").c_str());
        n.serial = id > 0 ? id : static_cast<int>(row) + 1;
        read_transform(ncs, row, "matrix", "vector", n.op);
        const std::string code = ncs.str(row, "code", "");
        n.given = lower(code) == "given";
        c.ncs.push_back(n);
        ledger.rekey(ncs, row, {std::to_string(n.serial)});
        ledger.hold(ncs, row, transform_items("matrix", "vector"));
        // The given flag gives back only the dictionary's two codes.
        ledger.hold(ncs, row, "code", code == "given" || code == "generate");
    }
}

// --- REMARK 350, 465, 470 ----------------------------------------------------------------------

/// Operator ids of an oper_expression such as "1", "(1-60)" or "(1,2,6)";
/// false for products ("(X0)(1-60)") and non-numeric ids, which REMARK 350
/// cannot express.
bool parse_oper_expression(std::string expr, std::vector<int>& ids) {
    if (!expr.empty() && expr.front() == '(' && expr.back() == ')') {
        expr = expr.substr(1, expr.size() - 2);
    }
    if (expr.find_first_of("()") != std::string::npos) return false;
    for (const std::string& part : split_list(expr, ',')) {
        const std::size_t dash = part.find('-');
        int first = 0, last = 0;
        if (dash == std::string::npos) {
            if (!parse_int(part, first)) return false;
            last = first;
        } else if (!parse_int(part.substr(0, dash), first) || !parse_int(part.substr(dash + 1), last) ||
                   last < first) {
            return false;
        }
        for (int id = first; id <= last; ++id) ids.push_back(id);
    }
    return !ids.empty();
}

/// Sub-assemblies of icosahedral, point and helical entries have no REMARK
/// 350 form; wwPDB PDB files list only the complete assembly.
bool is_sub_assembly(const std::string& details) {
    const std::string d = lower(details);
    for (const char* prefix : {"icosahedral", "crystal asymmetric unit", "point asymmetric unit",
                               "helical asymmetric unit"}) {
        if (starts_with(d, prefix)) return true;
    }
    return false;
}

void read_assemblies(const gemmi::cif::Block& block, const ModelIndex& index, RowLedger& ledger,
                     Structure& s) {
    const Table opers = find_table(block, "_pdbx_struct_oper_list");
    for (std::size_t row = 0; row < opers.rows(); ++row) {
        Operator op;
        if (!parse_int(opers.str(row, "id", ""), op.id)) {
            ledger.skip(opers.category, row);
            continue;
        }
        read_transform(opers, row, "matrix", "vector", op.op);
        op.type = opers.str(row, "type", "");
        s.operators.push_back(op);
        ledger.rekey(opers, row, {std::to_string(op.id)});
        ledger.hold(opers, row, "type");
        ledger.hold(opers, row, transform_items("matrix", "vector"));
    }
    // BIOMT serials a PDB file gave operators whose id it could not be.
    const Table serials = find_table(block, "_oeio_oper_serial");
    for (std::size_t row = 0; row < serials.rows(); ++row) {
        const std::optional<int> id = serials.integer(row, "oper_id");
        const std::optional<int> serial = serials.integer(row, "serial");
        for (Operator& op : s.operators) {
            if (id && serial && op.id == *id) op.pdb_serial = *serial;
        }
    }
    const auto known = [&s](int id) {
        return std::any_of(s.operators.begin(), s.operators.end(),
                           [id](const Operator& o) { return o.id == id; });
    };

    const Table assembly = find_table(block, "_pdbx_struct_assembly");
    const Table gen = find_table(block, "_pdbx_struct_assembly_gen");
    const Table prop = find_table(block, "_pdbx_struct_assembly_prop");
    const Table carried = find_table(block, "_oeio_assembly_chains");
    for (std::size_t row = 0; row < assembly.rows(); ++row) {
        const std::string details = assembly.str(row, "details", "");
        if (is_sub_assembly(details)) {
            ledger.skip(assembly.category, row);
            continue;
        }
        Assembly a;
        a.id = assembly.str(row, "id", "");
        const std::string d = lower(details);
        // Assembly holds the REMARK 350 texts derived from these items, not
        // the items: details never verbatim, the other two only when they
        // became an author or software text.
        const bool author = d.find("author") != std::string::npos;
        const bool software = d.find("software") != std::string::npos;
        if (author) a.author_unit = text_of(assembly, row, "oligomeric_details");
        if (software) {
            a.software_unit = text_of(assembly, row, "oligomeric_details");
            a.software = text_of(assembly, row, "method_details");
        }
        ledger.hold(assembly, row, "oligomeric_details", author || software);
        ledger.hold(assembly, row, "method_details", software);
        bool expressible = true;
        std::vector<std::size_t> gen_rows;
        for (std::size_t g = 0; g < gen.rows(); ++g) {
            if (gen.str(g, "assembly_id", "") != a.id) continue;
            AssemblyGen ag;
            expressible = expressible &&
                          parse_oper_expression(gen.str(g, "oper_expression", ""), ag.oper_ids) &&
                          std::all_of(ag.oper_ids.begin(), ag.oper_ids.end(), known);
            // REMARK 350 names author chains; label subchains map through the
            // atoms, unless the writer carried chains the list cannot name
            // (without atoms). The carrier applies only to the row it was
            // written for: all three key items as written.
            const std::string asym_id_list = gen.str(g, "asym_id_list", "");
            ag.chains = derived_assembly_chains(index.label_asym_chain, asym_id_list);
            for (std::size_t c = 0; c < carried.rows(); ++c) {
                if (carried.str(c, "assembly_id", "") == a.id &&
                    carried.str(c, "oper_expression", "") == gen.str(g, "oper_expression", "") &&
                    carried.str(c, "asym_id_list", "") == asym_id_list) {
                    ag.chains = split_list(carried.str(c, "auth_asym_id_list", ""), ',');
                    break;
                }
            }
            a.gens.push_back(std::move(ag));
            gen_rows.push_back(g);
        }
        if (!expressible) {
            ledger.skip(assembly.category, row);
            continue;
        }
        // The writer rebuilds both lists from the model (author chains back to
        // label subchains); raw lists it would not reproduce are filed. Rows
        // whose label subchains share author chains rebuild to one key, so
        // only the first of them is the model's.
        std::vector<AssemblyGen> claimed;
        for (std::size_t i = 0; i < gen_rows.size(); ++i) {
            if (ledger.claim(gen, gen_rows[i], {a.id, oper_expression(a.gens[i].oper_ids),
                                                assembly_asym_ids(s, a.gens[i].chains)})) {
                claimed.push_back(std::move(a.gens[i]));
            } else {
                ledger.skip(gen.category, gen_rows[i]);
            }
        }
        a.gens = std::move(claimed);
        for (std::size_t p = 0; p < prop.rows(); ++p) {
            if (prop.str(p, "biol_id", "") != a.id) continue;
            const auto value = prop.num(p, "value");
            if (value) {
                a.properties.emplace_back(prop.str(p, "type", ""), *value);
                ledger.hold(prop, p, "value");
            } else {
                ledger.skip(prop.category, p);
            }
        }
        s.assemblies.push_back(std::move(a));
    }
    // Generator and property rows of assemblies the model does not hold.
    std::set<std::string> kept;
    for (const Assembly& a : s.assemblies) kept.insert(a.id);
    for (std::size_t g = 0; g < gen.rows(); ++g) {
        if (kept.count(gen.str(g, "assembly_id", "")) == 0) ledger.skip(gen.category, g);
    }
    for (std::size_t p = 0; p < prop.rows(); ++p) {
        if (kept.count(prop.str(p, "biol_id", "")) == 0) ledger.skip(prop.category, p);
    }
}

/// True for rows REMARK 465/470 list: polymer residues that were not observed
/// (zero-occupancy rows belong to other remarks).
bool unobserved_polymer(const Table& t, std::size_t row) {
    return upper(t.str(row, "polymer_flag", "Y")) == "Y" && t.str(row, "occupancy_flag", "1") == "1";
}

/// Items of a REMARK 465/470 row: the residue, the model number, and the
/// flags, which every kept row has as Y and 1 (only that spelling comes back).
void hold_missing(RowLedger& ledger, const Structure& s, const Table& t, std::size_t row) {
    ledger.hold_residue(t, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
    hold_model_number(ledger, s, t, row, "PDB_model_num");
    ledger.hold_eq(t, row, "polymer_flag", "Y");
    ledger.hold_eq(t, row, "occupancy_flag", "1");
}

void read_missing(const gemmi::cif::Block& block, RowLedger& ledger, Structure& s) {
    const Table res = find_table(block, "_pdbx_unobs_or_zero_occ_residues");
    for (std::size_t row = 0; row < res.rows(); ++row) {
        if (!unobserved_polymer(res, row)) {
            ledger.skip(res.category, row);
            continue;
        }
        hold_missing(ledger, s, res, row);
        MissingResidue m;
        m.model = pdb_model_number(s, res, row, "PDB_model_num");
        m.res = residue_at(res, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
        s.missing_residues.push_back(m);
        ledger.rekey(res, row, {ordinal_key(s.missing_residues.size() - 1)});
        ledger.identify(res, row, s.missing_residues.size() - 1);
    }
    const Table atoms = find_table(block, "_pdbx_unobs_or_zero_occ_atoms");
    std::size_t kept_atoms = 0;
    for (std::size_t row = 0; row < atoms.rows(); ++row) {
        if (!unobserved_polymer(atoms, row)) {
            ledger.skip(atoms.category, row);
            continue;
        }
        hold_missing(ledger, s, atoms, row);
        ledger.rekey(atoms, row, {ordinal_key(kept_atoms)});
        ledger.identify(atoms, row, kept_atoms++);
        ledger.hold(atoms, row, "auth_atom_id");
        MissingAtoms m;
        m.model = pdb_model_number(s, atoms, row, "PDB_model_num");
        m.res = residue_at(atoms, row, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
        const std::string atom = atoms.str(row, "auth_atom_id", "");
        if (!s.missing_atoms.empty()) {
            MissingAtoms& last = s.missing_atoms.back();
            if (last.model == m.model && last.res.chain == m.res.chain &&
                last.res.seq_num == m.res.seq_num && last.res.icode == m.res.icode &&
                last.res.name == m.res.name) {
                last.atoms.push_back(atom);
                continue;
            }
        }
        m.atoms.push_back(atom);
        s.missing_atoms.push_back(std::move(m));
    }
}

/// True when \p text, after blank and comment lines, opens with a data_ header.
bool opens_with_data_header(const std::string& text) {
    std::size_t pos = 0;
    while (pos < text.size()) {
        const std::size_t start = text.find_first_not_of(" \t\r\n", pos);
        if (start == std::string::npos) return false;
        if (text[start] != '#') return lower(text.substr(start, 5)) == "data_";
        pos = text.find('\n', start);
        if (pos == std::string::npos) return false;
    }
    return false;
}

}  // namespace

void read_metadata_text(const std::string& text, Structure& s) { ParsedMetadata(text).read_into(s); }

struct ParsedMetadata::Impl {
    gemmi::cif::Document doc;
};

ParsedMetadata::ParsedMetadata(const std::string& text) : impl_(std::make_unique<Impl>()) {
    // OEChem's readers and to_oemol store the block with its data_ header; a
    // block set by other code may lack one, which gemmi would reject.
    const std::string doc_text = opens_with_data_header(text) ? text : "data_molecule\n" + text;
    try {
        impl_->doc = gemmi::cif::read_memory(doc_text.data(), doc_text.size(), "MMCIF block", 0);
    } catch (const std::exception& e) {
        throw FormatError(std::string("oeio: MMCIF block syntax error: ") + e.what());
    }
}

ParsedMetadata::~ParsedMetadata() = default;

void ParsedMetadata::read_into(Structure& s) const {
    if (impl_->doc.blocks.empty()) return;
    if (s.block_name.empty()) s.block_name = impl_->doc.blocks[0].name;
    read_metadata(impl_->doc.blocks[0], s);
}

void ParsedMetadata::read_entities_into(Structure& s) const {
    if (impl_->doc.blocks.empty()) return;
    const gemmi::cif::Block& block = impl_->doc.blocks[0];
    // The ledger only collects what read_metadata files as extra items, and
    // the partner atoms only serve connections, so neither changes the
    // entities.
    const ModelIndex index(s, false);
    RowLedger ledger;
    read_entities(block, categories_in_order(block), index, ledger, s);
}

std::map<std::string, std::string> ParsedMetadata::nonpoly_components() const {
    if (impl_->doc.blocks.empty()) return {};
    const gemmi::cif::Block& block = impl_->doc.blocks[0];
    // Every (component, entity) pair either category lists; the scheme only
    // speaks for entities `_pdbx_entity_nonpoly` leaves out.
    std::set<std::pair<std::string, std::string>> pairs;
    std::set<std::string> listed;
    const Table nonpoly = find_table(block, "_pdbx_entity_nonpoly");
    for (std::size_t row = 0; row < nonpoly.rows(); ++row) {
        const std::string entity = nonpoly.str(row, "entity_id", "");
        const std::string comp = nonpoly.str(row, "comp_id", "");
        if (entity.empty() || comp.empty()) continue;
        pairs.emplace(comp, entity);
        listed.insert(entity);
    }
    const Table scheme = find_table(block, "_pdbx_nonpoly_scheme");
    for (std::size_t row = 0; row < scheme.rows(); ++row) {
        const std::string entity = scheme.str(row, "entity_id", "");
        const std::string comp = scheme.str(row, "mon_id", "");
        if (entity.empty() || comp.empty() || listed.count(entity) != 0) continue;
        pairs.emplace(comp, entity);
    }
    std::map<std::string, int> per_comp, per_entity;
    for (const auto& [comp, entity] : pairs) {
        ++per_comp[comp];
        ++per_entity[entity];
    }
    std::map<std::string, std::string> out;
    for (const auto& [comp, entity] : pairs) {
        if (per_comp[comp] == 1 && per_entity[entity] == 1) out.emplace(comp, entity);
    }
    return out;
}

void read_metadata(const gemmi::cif::Block& block, Structure& s) {
    const ModelIndex index(s, find_table(block, "_struct_conn").rows() > 0);
    const std::vector<CategoryItems> cats = categories_in_order(block);
    RowLedger ledger;
    read_header(block, ledger, s);
    read_private(block, s);
    read_entities(block, cats, index, ledger, s);
    read_references(block, ledger, s);
    read_components(block, ledger, s);
    read_helices(block, ledger, s);
    read_sheets(block, ledger, s);
    read_connections(block, index, ledger, s);
    read_crystal(block, ledger, s);
    read_assemblies(block, index, ledger, s);
    read_missing(block, ledger, s);
    collect_extra_items(block, cats, ledger, s);
    collect_extra_rows(block, cats, ledger, s);
    collect_extra_categories(block, cats, s);
}

std::vector<RawCategory> raw_categories(const gemmi::cif::Block& block) {
    std::vector<RawCategory> out;
    for (const CategoryItems& cat : categories_in_order(block)) {
        const Table t = find_table(block, cat.name);
        RawCategory raw{cat.name, cat.items, {}};
        for (std::size_t row = 0; row < t.rows(); ++row) raw.rows.push_back(raw_row(t, row, cat.items));
        out.push_back(std::move(raw));
    }
    return out;
}

}  // namespace structure
}  // namespace oeio
