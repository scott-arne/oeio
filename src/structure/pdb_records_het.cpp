/// \file pdb_records_het.cpp
/// \brief PDB-record codec: HET, HETNAM, HETSYN and FORMUL.
///
/// These records are partly derived from the atoms of models[0]: HET lines and
/// atom counts, FORMUL counts and the set of components that get a group. The
/// reader therefore maps only records the writer will regenerate (atom-derived
/// values win over the file's); every other record passes through unchanged so
/// it is neither lost nor written twice.

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

constexpr std::size_t HETNAM_FIRST_WIDTH = 55;  // columns 16-70
constexpr std::size_t HETNAM_NEXT_WIDTH = 54;   // columns 17-70
constexpr std::size_t FORMUL_WIDTH = 51;        // columns 20-70
constexpr std::size_t HET_TEXT_WIDTH = 40;      // columns 31-70

bool is_water(const std::string& name) { return name == "HOH" || name == "DOD"; }

char chain_char(const std::string& chain) { return chain.empty() ? ' ' : chain[0]; }

bool is_numeric(const std::string& text) {
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

template <typename... Args>
std::string format_line(const char* fmt, Args... args) {
    char buffer[256];
    std::snprintf(buffer, sizeof(buffer), fmt, args...);
    return buffer;
}

/// A HETATM residue of models[0] that is not water.
struct HetResidue {
    ResidueId id;
    std::size_t atom_count = 0;
};

/// Per-component facts the writer derives from the atoms.
struct HetGroup {
    const Component* component = nullptr;
    std::size_t count = 0;        ///< HETATM residues of this component
    std::string entity_id;        ///< entity of its first residue
    int number = 0;               ///< FORMUL number, explicit or derived
};

const Chain* first_model_chains(const Structure& s, std::size_t& count) {
    count = s.models.empty() ? 0 : s.models[0].chains.size();
    return count == 0 ? nullptr : s.models[0].chains.data();
}

std::vector<HetResidue> het_residues(const Structure& s) {
    std::vector<HetResidue> out;
    std::size_t n = 0;
    const Chain* chains = first_model_chains(s, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const Residue& r : chains[i].residues) {
            if (!r.het || is_water(r.name)) continue;
            out.push_back({{chains[i].auth_id, r.seq_num, r.icode, r.name}, r.atoms.size()});
        }
    }
    return out;
}

/// Names of HETATM residues of models[0] in first-appearance order.
struct HetName {
    std::string name;
    std::size_t count = 0;
    std::string entity_id;
};

std::vector<HetName> het_names(const Structure& s) {
    std::vector<HetName> out;
    std::size_t n = 0;
    const Chain* chains = first_model_chains(s, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const Residue& r : chains[i].residues) {
            if (!r.het) continue;
            auto it = std::find_if(out.begin(), out.end(),
                                   [&](const HetName& h) { return h.name == r.name; });
            if (it == out.end()) {
                out.push_back({r.name, 0, r.entity_id});
                it = out.end() - 1;
            }
            ++it->count;
        }
    }
    return out;
}

/// Fingerprint of the water (\p water) or non-water HETATM residues of
/// models[0], in model order: FNV-1a over their HET keys, and for water also
/// the water components' formulas (the one FORMUL input besides the atoms).
/// It tells write_het whether what a source without HET or water FORMUL
/// records had is still what the model holds; any added, removed or renamed
/// residue, or a water formula edit, changes it.
std::string residue_fingerprint(const Structure& s, bool water) {
    std::uint64_t hash = 14695981039346656037ULL;
    const auto add = [&hash](const std::string& text) {
        for (char c : text) hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
    };
    std::size_t n = 0;
    const Chain* chains = first_model_chains(s, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (const Residue& r : chains[i].residues) {
            if (!r.het || is_water(r.name) != water) continue;
            add(het_key({chains[i].auth_id, r.seq_num, r.icode, r.name}) + "\n");
        }
    }
    // An empty formula adds nothing, so fingerprints from before formulas
    // counted still match.
    for (const Component& c : s.components) {
        if (water && is_water(c.id) && !c.formula.empty()) add("formula " + c.id + " " + c.formula + "\n");
    }
    char text[17];
    std::snprintf(text, sizeof(text), "%016llx", static_cast<unsigned long long>(hash));
    return text;
}

const Component* find_component(const Structure& s, const std::string& id) {
    for (const Component& c : s.components) {
        if (c.id == id) return &c;
    }
    return nullptr;
}

/// Components with a HETATM residue in order of first appearance, as wwPDB
/// lists HETNAM, HETSYN and FORMUL (entry 1JJ2 numbers them 31, 40, 42, 14,
/// 46 in that order).
std::vector<HetGroup> het_groups(const Structure& s) {
    std::vector<HetGroup> groups;
    for (const HetName& h : het_names(s)) {
        const Component* c = find_component(s, h.name);
        if (c != nullptr) groups.push_back({c, h.count, h.entity_id, c->formul_number});
    }
    int highest = 0;
    // Reserve every number a group may take from its entity so a fallback never collides.
    for (const Entity& e : s.entities) {
        if (is_numeric(e.id)) highest = std::max(highest, std::atoi(e.id.c_str()));
    }
    std::set<int> taken;
    for (const HetGroup& g : groups) {
        highest = std::max(highest, g.number);
        if (g.number != 0) taken.insert(g.number);
    }
    for (HetGroup& g : groups) {
        if (g.number != 0) continue;
        for (const Entity& e : s.entities) {
            // Water has an entity number in wwPDB files, so it counts as a non-polymer here.
            const bool non_polymer = e.type == "non-polymer" || e.type == "water";
            if (non_polymer && e.id == g.entity_id && is_numeric(e.id)) {
                g.number = std::atoi(e.id.c_str());
                break;
            }
        }
        // An entity number another group already has (partial entity data) is not reused.
        if (g.number == 0 || taken.count(g.number) != 0) g.number = highest + 1;
        highest = std::max(highest, g.number);
        taken.insert(g.number);
    }
    return groups;
}

/// Writes \p text as one continued HETNAM or HETSYN record.
void emit_named(const std::string& tag, const std::string& id, const std::string& text,
                std::vector<PdbRecord>& out) {
    const std::vector<std::string> lines = wrap_words(text, HETNAM_FIRST_WIDTH, HETNAM_NEXT_WIDTH);
    // wwPDB right-justifies shorter ids ("      CA CALCIUM ION"), as HET and FORMUL do.
    const std::string field = rjust(id.substr(0, 3), 3);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        if (i == 0) {
            out.push_back(split_line(fixed(tag, 6) + "     " + field + " " + lines[i]));
        } else {
            out.push_back(split_line(fixed(tag, 6) + "  " + rjust(std::to_string(i + 1), 2) + " " +
                                     field + "  " + lines[i]));
        }
    }
}

std::string formul_text(const HetGroup& g) {
    const std::string& formula = g.component->formula;
    if (is_water(g.component->id)) {
        return "(" + (formula.empty() ? std::string("H2 O") : formula) + ")";
    }
    return formula;
}

void emit_formul(const HetGroup& g, std::vector<PdbRecord>& out) {
    const bool water = is_water(g.component->id);
    std::string text = formul_text(g);
    if (water || g.count > 1) {
        text = std::to_string(g.count) + (water ? text : "(" + text + ")");
    }
    const std::vector<std::string> lines = wrap_words(text, FORMUL_WIDTH, FORMUL_WIDTH);
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const std::string head = format_line("FORMUL  %2d  %3s ", g.number, g.component->id.c_str());
        out.push_back(split_line(head + (i == 0 ? "  " : rjust(std::to_string(i + 1), 2)) +
                                 (water && i == 0 ? "*" : " ") + lines[i]));
    }
}

// --- reading ----------------------------------------------------------------

/// Continuation lines of one (tag, id) pair, as indices into the record list.
struct RecordGroup {
    std::string tag, id;
    std::vector<std::size_t> indices;
};

/// Joined text of a group's lines, or false when the writer would not
/// regenerate it: the first line must carry no continuation number and later
/// ones exactly 2, 3, ....
bool group_text(const std::vector<PdbRecord>& lines, int cont_first, int cont_last,
                int first_col, int next_col, std::string& text) {
    text.clear();
    for (std::size_t i = 0; i < lines.size(); ++i) {
        const std::string line = join_line(lines[i]);
        const std::string expected = i == 0 ? std::string() : rjust(std::to_string(i + 1), 2);
        const std::string field = col_raw(line, cont_first, cont_last);
        if (i == 0 ? !col(line, cont_first, cont_last).empty() : field != expected) return false;
        const std::string part = col(line, i == 0 ? first_col : next_col, 80);
        if (part.empty()) return false;
        if (!text.empty()) text += ' ';
        text += part;
    }
    return !text.empty();
}

/// Splits "N(formula)" into the formula; any other text is the formula itself.
std::string formula_of(const std::string& text) {
    std::size_t i = 0;
    while (i < text.size() && std::isdigit(static_cast<unsigned char>(text[i]))) ++i;
    if (i > 0 && i + 1 < text.size() && text[i] == '(' && text.back() == ')') {
        return text.substr(i + 1, text.size() - i - 2);
    }
    return text;
}

Component& find_or_create(Structure& s, const std::string& id) {
    for (Component& c : s.components) {
        if (c.id == id) return c;
    }
    s.components.emplace_back();
    s.components.back().id = id;
    return s.components.back();
}

/// The HETATM residue a HET line names (columns 8-18), or null.
const HetResidue* residue_named(const std::vector<HetResidue>& residues, const std::string& line) {
    for (const HetResidue& r : residues) {
        if (r.id.name == col(line, 8, 10) && r.id.seq_num == std::atoi(col(line, 14, 17).c_str()) &&
            r.id.icode == col_raw(line, 18, 18)[0] && chain_char(r.id.chain) == col_raw(line, 13, 13)[0]) {
            return &r;
        }
    }
    return nullptr;
}

/// The decoded HET lines: text column and source counts per het_key.
struct HetLines {
    std::map<std::string, std::string> text;
    std::map<std::string, std::pair<int, int>> counts;
};

/// The HET line of every non-water HETATM residue of models[0], in model order.
void render_het_lines(const Structure& s, const std::map<std::string, std::string>& texts,
                      const std::map<std::string, std::pair<int, int>>& counts, std::vector<PdbRecord>& out) {
    for (const HetResidue& r : het_residues(s)) {
        const std::string key = het_key(r.id);
        const auto text = texts.find(key);
        const auto count = counts.find(key);
        const bool kept = count != counts.end() && count->second.second == static_cast<int>(r.atom_count);
        out.push_back(split_line(
            format_line("HET    %3s  %c%4d%c  %5d     ", r.id.name.c_str(), chain_char(r.id.chain), r.id.seq_num,
                        r.id.icode, kept ? count->second.first : static_cast<int>(r.atom_count)) +
            fixed(text == texts.end() ? std::string() : text->second, HET_TEXT_WIDTH)));
    }
}

}  // namespace

void write_het(const Structure& s, std::vector<PdbRecord>& out) {
    // A source without these records gains none while the family is unedited.
    const bool het_absent = !s.meta.het_absent.empty() && s.het_text.empty() &&
                            residue_fingerprint(s, false) == s.meta.het_absent;
    // HET records kept verbatim where none was decoded stand for the family,
    // as a family passed through does elsewhere: lines derived after an atom
    // edit would list their residues a second time.
    const bool het_kept = !s.meta.het_absent.empty() &&
                          std::any_of(s.extra_pdb_records.begin(), s.extra_pdb_records.end(),
                                      [](const PdbRecord& r) { return col(r.first, 1, 6) == "HET"; });
    const bool water_formul_absent =
        !s.meta.water_formul_absent.empty() && residue_fingerprint(s, true) == s.meta.water_formul_absent;
    if (!het_absent && !het_kept) render_het_lines(s, s.het_text, s.het_atom_counts, out);
    // A component whose FORMUL passes through verbatim already has its record.
    std::set<std::string> kept_formul;
    for (const PdbRecord& r : s.extra_pdb_records) {
        if (col(r.first, 1, 6) == "FORMUL") kept_formul.insert(col(join_line(r), 13, 15));
    }
    const std::vector<HetGroup> groups = het_groups(s);
    for (const HetGroup& g : groups) {
        if (!is_water(g.component->id)) {
            emit_named("HETNAM", g.component->id, pdb_free_text(s.meta, g.component->name), out);
        }
    }
    for (const HetGroup& g : groups) {
        if (!is_water(g.component->id)) {
            emit_named("HETSYN", g.component->id, pdb_free_text(s.meta, g.component->synonyms), out);
        }
    }
    for (const HetGroup& g : groups) {
        const bool water = is_water(g.component->id);
        if (kept_formul.count(g.component->id) != 0 || (water && water_formul_absent)) continue;
        if (water || !g.component->formula.empty()) emit_formul(g, out);
    }
}

void read_het(const std::vector<PdbRecord>& records, Structure& s) {
    // The records are the authoritative set, so earlier values must not survive.
    s.het_text.clear();
    s.het_atom_counts.clear();
    for (Component& c : s.components) {
        c.name.clear();
        c.synonyms.clear();
        c.formula.clear();
        c.formul_number = 0;
    }

    const std::vector<HetResidue> residues = het_residues(s);
    std::set<std::string> named_ids;
    std::map<std::string, std::size_t> residue_counts;  // HETATM residues per component
    for (const HetName& h : het_names(s)) {
        residue_counts[h.name] = h.count;
        if (!is_water(h.name)) named_ids.insert(h.name);
    }

    // The first HET naming each residue joins the HET group; one naming no
    // residue, or a repeat, cannot be written from the model and is kept
    // verbatim at its place.
    std::vector<PdbRecord> het_group;
    std::set<std::string> het_seen;
    std::vector<RecordGroup> hetnam, hetsyn, formul;
    for (std::size_t i = 0; i < records.size(); ++i) {
        const std::string tag = col(records[i].first, 1, 6);
        const std::string line = join_line(records[i]);
        if (tag == "HET") {
            const HetResidue* named = residue_named(residues, line);
            if (named == nullptr || !het_seen.insert(het_key(named->id)).second) {
                s.extra_pdb_records.push_back(records[i]);
            } else {
                het_group.push_back(records[i]);
            }
            continue;
        }
        std::vector<RecordGroup>& family = tag == "HETNAM" ? hetnam : tag == "HETSYN" ? hetsyn : formul;
        const std::string id = tag == "FORMUL" ? col(line, 13, 15) : col(line, 12, 14);
        auto g = std::find_if(family.begin(), family.end(),
                              [&](const RecordGroup& r) { return r.id == id; });
        if (g == family.end()) {
            family.push_back({tag, id, {}});
            g = family.end() - 1;
        }
        g->indices.push_back(i);
    }

    // The HET lines are one group: the writer emits one per HETATM residue
    // in model order, so a file that lists them in another order, or leaves
    // a residue out, keeps all of them verbatim (and het_absent below stops
    // the writer from deriving others).
    if (!het_group.empty()) {
        const auto decode = [&residues](const std::vector<PdbRecord>& group) {
            HetLines h;
            for (const PdbRecord& r : group) {
                const std::string line = join_line(r);
                const HetResidue& res = *residue_named(residues, line);
                const std::string key = het_key(res.id);
                h.text[key] = col(line, 31, 70);
                // A count that differs from the atoms (alternate conformers) is kept.
                const std::string count = col(line, 21, 25);
                if (is_numeric(count) && std::atoi(count.c_str()) != static_cast<int>(res.atom_count)) {
                    h.counts[key] = {std::atoi(count.c_str()), static_cast<int>(res.atom_count)};
                }
            }
            return h;
        };
        const auto render = [&s](const HetLines& h, std::vector<PdbRecord>& out) {
            render_het_lines(s, h.text, h.counts, out);
        };
        HetLines h;
        if (map_or_pass(het_group, decode, render, h, s)) {
            s.het_text = std::move(h.text);
            s.het_atom_counts = std::move(h.counts);
        }
    }

    const auto group_records = [&records](const RecordGroup& g) {
        std::vector<PdbRecord> out;
        for (std::size_t i : g.indices) out.push_back(records[i]);
        return out;
    };
    std::set<std::string> decoded_hetnam, decoded_hetsyn, decoded_formul;
    const auto apply_named = [&](const std::vector<RecordGroup>& family, bool synonyms) {
        for (const RecordGroup& g : family) {
            if (named_ids.count(g.id) == 0) {
                for (const PdbRecord& r : group_records(g)) s.extra_pdb_records.push_back(r);
                continue;
            }
            const auto decode = [&g](const std::vector<PdbRecord>& group) {
                std::string text;
                return group_text(group, 9, 10, 16, 17, text) ? std::optional<std::string>(text) : std::nullopt;
            };
            const auto render = [&g](const std::string& text, std::vector<PdbRecord>& out) {
                emit_named(g.tag, g.id, text, out);
            };
            std::string text;
            if (map_or_pass(group_records(g), decode, render, text, s)) {
                Component& c = find_or_create(s, g.id);
                (synonyms ? c.synonyms : c.name) = text;
                (synonyms ? decoded_hetsyn : decoded_hetnam).insert(g.id);
            }
        }
    };
    apply_named(hetnam, false);
    apply_named(hetsyn, true);
    for (const RecordGroup& g : formul) {
        const auto counted = residue_counts.find(g.id);
        if (counted == residue_counts.end()) {
            for (const PdbRecord& r : group_records(g)) s.extra_pdb_records.push_back(r);
            continue;
        }
        const auto decode = [&g](const std::vector<PdbRecord>& group) {
            std::string text;
            if (!group_text(group, 17, 18, 20, 20, text) || formula_of(text).empty()) {
                return std::optional<Component>();
            }
            Component c;
            c.id = g.id;
            c.formula = formula_of(text);
            c.formul_number = std::atoi(col(join_line(group.front()), 9, 10).c_str());
            return std::optional<Component>(c);
        };
        const auto render = [&counted](const Component& c, std::vector<PdbRecord>& out) {
            emit_formul({&c, counted->second, std::string(), c.formul_number}, out);
        };
        Component decoded;
        if (map_or_pass(group_records(g), decode, render, decoded, s)) {
            Component& c = find_or_create(s, g.id);
            c.formula = decoded.formula;
            c.formul_number = decoded.formul_number;
            decoded_formul.insert(g.id);
        }
    }

    // The writer orders a tag's groups itself (het_groups), so the decoded
    // groups of a tag are one group too: listed in another order, they keep
    // theirs verbatim and none is decoded.
    const auto keep_order = [&](const std::vector<RecordGroup>& family, std::set<std::string>& decoded,
                                const std::string& tag, auto undo) {
        std::vector<std::size_t> indices;
        for (const RecordGroup& g : family) {
            if (decoded.count(g.id) != 0) indices.insert(indices.end(), g.indices.begin(), g.indices.end());
        }
        std::sort(indices.begin(), indices.end());
        std::vector<PdbRecord> lines;
        for (std::size_t i : indices) lines.push_back(records[i]);
        const auto render = [&](const std::set<std::string>& ids, std::vector<PdbRecord>& out) {
            for (const HetGroup& g : het_groups(s)) {
                if (ids.count(g.component->id) == 0) continue;
                if (tag == "FORMUL") {
                    emit_formul(g, out);
                } else {
                    emit_named(tag, g.component->id, tag == "HETNAM" ? g.component->name : g.component->synonyms, out);
                }
            }
        };
        std::set<std::string> kept;
        if (lines.empty() || map_or_pass(lines, [&decoded](const auto&) { return decoded; }, render, kept, s)) return;
        for (const std::string& id : decoded) undo(find_or_create(s, id));
        decoded.clear();
    };
    keep_order(hetnam, decoded_hetnam, "HETNAM", [](Component& c) { c.name.clear(); });
    keep_order(hetsyn, decoded_hetsyn, "HETSYN", [](Component& c) { c.synonyms.clear(); });
    keep_order(formul, decoded_formul, "FORMUL", [](Component& c) {
        c.formula.clear();
        c.formul_number = 0;
    });

    // The writer derives HET and water FORMUL records from the atoms; a file
    // that has none of them (docking output) must not gain them. Set only
    // where the writer would emit such a record, so files without HETATM
    // residues carry no fingerprint.
    s.meta.het_absent = !residues.empty() && s.het_text.empty() ? residue_fingerprint(s, false) : std::string();
    const bool has_water = std::any_of(residue_counts.begin(), residue_counts.end(),
                                       [](const auto& entry) { return is_water(entry.first); });
    const bool water_formul = std::any_of(formul.begin(), formul.end(),
                                          [](const RecordGroup& g) { return is_water(g.id); });
    s.meta.water_formul_absent = has_water && !water_formul ? residue_fingerprint(s, true) : std::string();
}

}  // namespace structure
}  // namespace oeio
