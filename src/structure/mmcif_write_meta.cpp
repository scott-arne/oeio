/// \file mmcif_write_meta.cpp
/// \brief Rows of the owned section 6.1 carriers and of the regenerated
/// categories, built from the Structure model (the writer side of
/// mmcif_read_meta.cpp).
///
/// Each builder is the inverse of its reader: for every value the reader's
/// RowLedger counts as held, it writes the exact text the ledger compared
/// against (symmetry as N_NNN, flags Y/1, the single model's number, ...).
/// Key items carry the key the reader filed extra_items under (see the key
/// regeneration functions in mmcif_carriers.h); ids the model does not store
/// (ordinals, connection ids, entry ids outside `_entry`) are null-equivalent.
/// Rows numbered by position are the exception: their extra_items are keyed
/// by element identity (identity_keys), not by the id they are written with.
/// Cell::null_equiv marks a value a null reads back as, so a filed `?` or `.`
/// can replace it.

#include <algorithm>
#include <cctype>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "cif_table.h"
#include "mmcif_carriers.h"
#include "mmcif_write_internal.h"
#include "oeio/structure/mmcif_write.h"
#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

std::string ins_text(char icode) { return icode == ' ' ? std::string() : std::string(1, icode); }

/// An integer the reader defaults to \p dflt when null.
Cell integer(long v, long dflt = 0) { return Cell::of(std::to_string(v), v == dflt); }

/// A real number the reader defaults to \p dflt when null.
Cell real(double v, double dflt = 0.0) { return Cell::of(format_real(v), v == dflt); }

/// A value the reader never stores in the model, so any value (a null
/// included) reads back the same.
Cell unstored(const std::string& v) { return Cell::of(v, true); }

void put(Row& row, const char* item, const Cell& cell) { row.emplace_back(item, cell); }

/// The four residue items read by the reader's residue_at.
void put_residue(Row& row, const ResidueId& id, const char* comp, const char* asym, const char* seq,
                 const char* ins) {
    put(row, comp, Cell::of(id.name));
    put(row, asym, Cell::of(id.chain));
    put(row, seq, integer(id.seq_num));
    put(row, ins, Cell::of(ins_text(id.icode)));
}

/// The twelve matrix and vector items of \p t, defaults of the identity.
void put_transform(Row& row, const Transform& t, const std::string& m, const std::string& v) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const std::string item = m + "[" + std::to_string(i + 1) + "][" + std::to_string(j + 1) + "]";
            row.emplace_back(item, real(t.m[i][j], i == j ? 1.0 : 0.0));
        }
    }
    for (int i = 0; i < 3; ++i) row.emplace_back(v + "[" + std::to_string(i + 1) + "]", real(t.t[i]));
}

/// Raw value filed for \p item of the row with \p key, if any.
std::optional<std::string> filed(const Structure& s, const std::string& category, const std::string& key,
                                 const std::string& item) {
    const auto cat = s.extra_items.find(category);
    if (cat == s.extra_items.end()) return std::nullopt;
    const auto row = cat->second.find(key);
    if (row == cat->second.end()) return std::nullopt;
    for (const auto& kv : row->second) {
        if (lower(kv.first) == lower(item)) return kv.second;
    }
    return std::nullopt;
}

bool has_extra(const Structure& s, const std::string& category, const std::string& key) {
    const auto cat = s.extra_items.find(category);
    return cat != s.extra_items.end() && cat->second.count(key) != 0;
}

bool is_null_marker(const std::string& v) { return v == "?" || v == "."; }

/// The string filed for \p item when it is not a null marker.
std::optional<std::string> filed_value(const Structure& s, const std::string& category,
                                       const std::string& key, const std::string& item) {
    std::optional<std::string> v = filed(s, category, key, item);
    if (!v || is_null_marker(*v)) return std::nullopt;
    return raw_literal(*v);
}

std::string token(const std::vector<SpecToken>& tokens, const std::string& name) {
    for (const SpecToken& t : tokens) {
        if (t.first == name) return t.second;
    }
    return {};
}

std::string join(const std::vector<std::string>& parts, const std::string& sep) {
    std::string out;
    for (std::size_t i = 0; i < parts.size(); ++i) out += (i == 0 ? "" : sep) + parts[i];
    return out;
}

/// "1555" -> "1_555", the dictionary form the reader holds.
std::string cif_symmetry(const std::string& symmetry) {
    if (symmetry.size() <= 3) return symmetry;
    return symmetry.substr(0, symmetry.size() - 3) + "_" + symmetry.substr(symmetry.size() - 3);
}

/// Model number as the reader holds it: a single-model entry reads every value
/// back as 0 (records cite 0), so it writes its one model's number.
Cell model_number(const Structure& s, int model) {
    if (s.models.size() > 1) return integer(model);
    return unstored(std::to_string(s.models.empty() ? 1 : s.models[0].number));
}

/// Residue of models[0] at (label_asym_id, label_seq_id) and its chain.
struct LabelIndex {
    std::map<std::pair<std::string, int>, std::pair<const Residue*, const Chain*>> by_label;

    explicit LabelIndex(const Structure& s) {
        if (s.models.empty()) return;
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) {
                if (r.label_seq_id) by_label.emplace(std::make_pair(r.label_asym_id, *r.label_seq_id), std::make_pair(&r, &c));
            }
        }
    }
};

/// Author chains of entity \p id in models[0] order, as the reader derives
/// pdbx_strand_id when the file gives none.
std::vector<std::string> atom_strands(const Structure& s, const std::string& id) {
    std::vector<std::string> out;
    if (s.models.empty()) return out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.entity_id == id && std::find(out.begin(), out.end(), c.auth_id) == out.end()) {
                out.push_back(c.auth_id);
            }
        }
    }
    return out;
}

// --- header families ------------------------------------------------------------------

std::vector<Row> entry_rows(const Structure& s, const std::string& category) {
    const Metadata& m = s.meta;
    const std::string entry = entry_key(m);
    Row row;
    bool any = false;
    if (category == "_entry") {
        put(row, "id", Cell::of(entry));
        any = !entry.empty();
    } else if (category == "_struct_keywords") {
        put(row, "entry_id", unstored(entry));
        put(row, "pdbx_keywords", Cell::of(m.classification));
        put(row, "text", Cell::of(m.keywords));
        any = !m.classification.empty() || !m.keywords.empty();
    } else if (category == "_struct") {
        put(row, "entry_id", unstored(entry));
        put(row, "title", Cell::of(m.title));
        any = !m.title.empty();
    }
    if (!any && !has_extra(s, category, compose_key({entry}))) return {};
    return {row};
}

std::vector<Row> exptl_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const std::string& method : s.meta.methods) {
        rows.push_back({{"entry_id", unstored(entry_key(s.meta))}, {"method", Cell::of(method)}});
    }
    return rows;
}

std::vector<Row> author_rows(const Structure& s) {
    std::vector<Row> rows;
    for (std::size_t i = 0; i < s.meta.authors.size(); ++i) {
        rows.push_back({{"name", Cell::of(s.meta.authors[i])}, {"pdbx_ordinal", unstored(ordinal_key(i))}});
    }
    return rows;
}

// --- entities ---------------------------------------------------------------------------

/// wwPDB lists only polymer entities under COMPND and SOURCE, so an entity
/// with tokens or a sequence but no type (PDB records) is a polymer.
bool is_polymer(const Entity& e) { return lower(written_entity_type(e)) == "polymer"; }

std::vector<Row> entity_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Entity& e : s.entities) {
        Row row;
        put(row, "id", Cell::of(e.id));
        put(row, "type", Cell::of(written_entity_type(e)));
        // PDB records give the name only as the MOLECULE token.
        put(row, "pdbx_description", Cell::of(e.description.empty() ? token(e.compnd, "MOLECULE") : e.description));
        // COMPND-only items are held for polymers alone.
        const bool polymer = is_polymer(e);
        put(row, "pdbx_fragment", Cell::of(polymer ? token(e.compnd, "FRAGMENT") : ""));
        put(row, "pdbx_ec", Cell::of(polymer ? token(e.compnd, "EC") : ""));
        put(row, "details", Cell::of(polymer ? token(e.compnd, "OTHER_DETAILS") : ""));
        // ENGINEERED and MUTATION are derived from these unmodelled items; a
        // filed value (always present for a block read from mmCIF) replaces them.
        if (polymer) {
            const bool synthetic = !e.source.empty() && e.source[0].first == "SYNTHETIC";
            if (synthetic) {
                put(row, "src_method", Cell::of("syn"));
            } else if (token(e.compnd, "ENGINEERED") == "YES") {
                put(row, "src_method", Cell::of("man"));
            }
            if (token(e.compnd, "MUTATION") == "YES") put(row, "pdbx_mutation", Cell::of("YES"));
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> name_com_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Entity& e : s.entities) {
        const std::string synonym = is_polymer(e) ? token(e.compnd, "SYNONYM") : "";
        if (synonym.empty()) continue;
        rows.push_back({{"entity_id", Cell::of(e.id)}, {"name", Cell::of(synonym)}});
    }
    return rows;
}

std::vector<Row> poly_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Entity& e : s.entities) {
        // Without the item the reader takes a polymer's chains from the atoms.
        const bool derived = is_polymer(e) && e.strand_ids == atom_strands(s, e.id);
        if (e.polymer_type.empty() && !has_extra(s, "_entity_poly", compose_key({e.id})) && (derived || !is_polymer(e))) {
            continue;
        }
        rows.push_back({{"entity_id", Cell::of(e.id)},
                        {"type", Cell::of(e.polymer_type)},
                        {"pdbx_strand_id", Cell::of(join(e.strand_ids, ","), derived)}});
    }
    return rows;
}

bool has_token(const std::vector<TokenCarrier>& table, const std::string& name) {
    return std::any_of(table.begin(), table.end(), [&](const TokenCarrier& t) { return name == t.token; });
}

/// Carrier of an entity's SOURCE tokens: the row it was read from, else (PDB
/// input) the one that carries them: syn for SYNTHETIC, gen when a token only
/// the gene source has, else nat. Empty when there is nothing to write.
std::string source_category(const Entity& e) {
    if (!e.source_category.empty()) return lower(e.source_category);
    bool synthetic = false, other = false, gen_only = false;
    for (const SpecToken& t : e.source) {
        if (t.first == "SYNTHETIC") {
            synthetic = true;
            continue;
        }
        other = true;
        gen_only = gen_only || !has_token(source_nat_token_carriers(), t.first);
    }
    if (!other || !is_polymer(e)) return {};
    if (synthetic) return "_pdbx_entity_src_syn";
    return gen_only ? "_entity_src_gen" : "_entity_src_nat";
}

std::vector<Row> source_rows(const Structure& s, const std::string& category) {
    std::vector<Row> rows;
    const std::vector<TokenCarrier>& table = *source_token_carriers(category);
    for (const Entity& e : s.entities) {
        if (source_category(e) != lower(category)) continue;
        Row row;
        put(row, "entity_id", Cell::of(e.id));
        // A filed null id replaces the default (it reads back as no id). A
        // row read without the column files nothing (a null would be filed),
        // so it is written without one: absent, but keyed by the default id
        // as the reader keyed it.
        const bool no_column = !e.source_category.empty() && e.source_id.empty() &&
                               !filed(s, category, compose_key({e.id, source_row_id(e)}), "pdbx_src_id");
        put(row, "pdbx_src_id",
            no_column ? Cell{Cell::ABSENT, source_row_id(e), true} : Cell::of(source_row_id(e), e.source_id.empty()));
        // A token the carrier has no item for has nowhere to go in this row.
        for (const TokenCarrier& tc : table) put(row, tc.item, Cell::of(token(e.source, tc.token)));
        rows.push_back(std::move(row));
    }
    return rows;
}

// --- DBREF, SEQADV, SEQRES, MODRES, components ---------------------------------------------

/// `_struct_ref.id` of each DbRef: the ref_id its alignment row was read with,
/// else one id per distinct reference (database, code, accession). A null
/// ref_id gives the empty id: the reader keys the reference row with a null
/// id by it, and the filed nulls are written in both rows.
std::vector<std::string> struct_ref_ids(const Structure& s) {
    std::vector<std::string> ids(s.dbrefs.size());
    std::vector<bool> given(s.dbrefs.size(), false);
    std::set<std::string> used;
    const std::vector<std::string> keys = identity_keys(s, "_struct_ref_seq");
    for (std::size_t i = 0; i < s.dbrefs.size(); ++i) {
        if (auto v = filed(s, "_struct_ref_seq", keys[i], "ref_id")) {
            ids[i] = raw_literal(*v);
            given[i] = true;
            used.insert(ids[i]);
        }
    }
    std::map<std::vector<std::string>, std::string> groups;
    int next = 1;
    for (std::size_t i = 0; i < s.dbrefs.size(); ++i) {
        if (given[i]) continue;
        const DbRef& d = s.dbrefs[i];
        std::string& id = groups[{d.db_name, d.db_id_code, d.db_accession}];
        if (id.empty()) {
            while (used.count(std::to_string(next)) != 0) ++next;
            id = std::to_string(next);
            used.insert(id);
        }
        ids[i] = id;
    }
    return ids;
}

/// Index of the first DbRef of each `_struct_ref` id, in order of first use.
std::vector<std::pair<std::string, std::size_t>> struct_ref_firsts(const std::vector<std::string>& ids) {
    std::vector<std::pair<std::string, std::size_t>> out;
    for (std::size_t i = 0; i < ids.size(); ++i) {
        if (std::none_of(out.begin(), out.end(), [&](const auto& p) { return p.first == ids[i]; })) {
            out.emplace_back(ids[i], i);
        }
    }
    return out;
}

/// Accession written for `_struct_ref` row \p ref_id.
std::string written_ref_accession(const Structure& s, const std::string& ref_id, const DbRef& first) {
    return filed_value(s, "_struct_ref", compose_key({ref_id}), "pdbx_db_accession").value_or(first.db_accession);
}

std::vector<Row> struct_ref_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const auto& ref : struct_ref_firsts(struct_ref_ids(s))) {
        const DbRef& d = s.dbrefs[ref.second];
        rows.push_back({{"id", unstored(ref.first)},
                        {"db_name", Cell::of(d.db_name)},
                        {"db_code", Cell::of(d.db_id_code)},
                        {"pdbx_db_accession", Cell::of(d.db_accession)}});
    }
    return rows;
}

std::vector<Row> struct_ref_seq_rows(const Structure& s) {
    std::vector<Row> rows;
    const std::vector<std::string> ids = struct_ref_ids(s);
    const auto firsts = struct_ref_firsts(ids);
    for (std::size_t i = 0; i < s.dbrefs.size(); ++i) {
        const DbRef& d = s.dbrefs[i];
        std::size_t first = i;
        for (const auto& f : firsts) {
            if (f.first == ids[i]) first = f.second;
        }
        // A null alignment accession reads back as the reference's.
        const bool from_ref = d.db_accession == written_ref_accession(s, ids[i], s.dbrefs[first]);
        rows.push_back({{"align_id", unstored(ordinal_key(i))},
                        {"ref_id", unstored(ids[i])},
                        {"pdbx_PDB_id_code", Cell::of(d.id_code)},
                        {"pdbx_strand_id", Cell::of(d.chain)},
                        {"pdbx_auth_seq_align_beg", integer(d.seq_begin)},
                        {"pdbx_seq_align_beg_ins_code", Cell::of(ins_text(d.ins_begin))},
                        {"pdbx_auth_seq_align_end", integer(d.seq_end)},
                        {"pdbx_seq_align_end_ins_code", Cell::of(ins_text(d.ins_end))},
                        {"pdbx_db_accession", Cell::of(d.db_accession, from_ref)},
                        {"db_align_beg", integer(d.db_seq_begin)},
                        {"pdbx_db_align_beg_ins_code", Cell::of(ins_text(d.db_ins_begin))},
                        {"db_align_end", integer(d.db_seq_end)},
                        {"pdbx_db_align_end_ins_code", Cell::of(ins_text(d.db_ins_end))}});
    }
    return rows;
}

std::vector<Row> seq_dif_rows(const Structure& s) {
    std::vector<Row> rows;
    for (std::size_t i = 0; i < s.seqadvs.size(); ++i) {
        const SeqAdv& a = s.seqadvs[i];
        Row row;
        put(row, "pdbx_ordinal", unstored(ordinal_key(i)));
        put(row, "pdbx_pdb_id_code", Cell::of(a.id_code));
        put(row, "mon_id", Cell::of(a.res.name));
        put(row, "pdbx_pdb_strand_id", Cell::of(a.res.chain));
        put(row, "pdbx_auth_seq_num", integer(a.res.seq_num));
        put(row, "pdbx_pdb_ins_code", Cell::of(ins_text(a.res.icode)));
        put(row, "pdbx_seq_db_name", Cell::of(a.db_name));
        put(row, "pdbx_seq_db_accession_code", Cell::of(a.db_accession));
        put(row, "db_mon_id", Cell::of(a.db_res));
        put(row, "pdbx_seq_db_seq_num", a.db_seq ? Cell::of(std::to_string(*a.db_seq)) : Cell::absent());
        put(row, "details", Cell::of(a.conflict));
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> poly_seq_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Entity& e : s.entities) {
        for (std::size_t p = 0; p < e.sequence.size(); ++p) {
            rows.push_back({{"entity_id", Cell::of(e.id)},
                            {"num", unstored(ordinal_key(p))},
                            {"mon_id", Cell::of(e.sequence[p])}});
        }
    }
    return rows;
}

/// One row per (subchain, position) of each entity. The reader stores none of
/// the author fields (it only checks them against the residue), so all of
/// them may be replaced by a filed value, nulls included.
std::vector<Row> scheme_rows(const Structure& s) {
    std::vector<Row> rows;
    const LabelIndex index(s);
    for (const Entity& e : s.entities) {
        if (e.sequence.empty()) continue;
        for (const std::string& sc : e.subchains) {
            for (std::size_t p = 0; p < e.sequence.size(); ++p) {
                const int seq_id = static_cast<int>(p) + 1;
                Row row;
                put(row, "asym_id", Cell::of(sc));
                put(row, "entity_id", unstored(e.id));
                put(row, "seq_id", Cell::of(std::to_string(seq_id)));
                put(row, "mon_id", Cell::of(e.sequence[p]));
                put(row, "ndb_seq_num", Cell::absent());
                const auto it = index.by_label.find({sc, seq_id});
                if (it != index.by_label.end()) {
                    const Residue& r = *it->second.first;
                    put(row, "pdb_seq_num", unstored(std::to_string(r.seq_num)));
                    put(row, "auth_seq_num", unstored(std::to_string(r.seq_num)));
                    put(row, "pdb_mon_id", unstored(r.name));
                    put(row, "auth_mon_id", unstored(r.name));
                    put(row, "pdb_strand_id", unstored(it->second.second->auth_id));
                    put(row, "pdb_ins_code", unstored(ins_text(r.icode)));
                }
                rows.push_back(std::move(row));
            }
        }
    }
    return rows;
}

std::vector<Row> modres_rows(const Structure& s) {
    std::vector<Row> rows;
    for (std::size_t i = 0; i < s.modres.size(); ++i) {
        const ModRes& m = s.modres[i];
        Row row;
        put(row, "id", unstored(ordinal_key(i)));
        put_residue(row, m.res, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
        put(row, "parent_comp_id", Cell::of(m.std_res));
        put(row, "details", Cell::of(m.comment));
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> chem_comp_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Component& c : s.components) {
        rows.push_back({{"id", Cell::of(c.id)},
                        {"type", Cell::of(c.type)},
                        {"name", Cell::of(c.name)},
                        {"pdbx_synonyms", Cell::of(c.synonyms)},
                        {"formula", Cell::of(mmcif_formula(c.formula))}});
    }
    return rows;
}

// --- HELIX, SHEET ---------------------------------------------------------------------------

/// conf_type_id written for the helix filed under \p key: the filed type, else HELX_P.
std::string helix_type(const Structure& s, const std::string& key) {
    return filed_value(s, "_struct_conf", key, "conf_type_id").value_or("HELX_P");
}

std::vector<Row> conf_rows(const Structure& s) {
    std::vector<Row> rows;
    const std::vector<std::string> keys = identity_keys(s, "_struct_conf");
    for (std::size_t i = 0; i < s.helices.size(); ++i) {
        const Helix& h = s.helices[i];
        const std::string id = helix_conf_id(i);
        // A null helix id reads back as the row id.
        const std::string row_id = filed_value(s, "_struct_conf", keys[i], "id").value_or(id);
        Row row;
        // Helix keeps no type: a null reads back as a helix all the same.
        put(row, "conf_type_id", unstored("HELX_P"));
        put(row, "id", Cell::of(id));
        put(row, "pdbx_PDB_helix_id", Cell::of(h.id, h.id == row_id));
        put_residue(row, h.begin, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                    "pdbx_beg_PDB_ins_code");
        put_residue(row, h.end, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                    "pdbx_end_PDB_ins_code");
        put(row, "pdbx_PDB_helix_class", integer(h.helix_class, 1));
        put(row, "details", Cell::of(h.comment));
        put(row, "pdbx_PDB_helix_length", integer(h.length));
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> conf_type_rows(const Structure& s) {
    std::vector<Row> rows;
    std::set<std::string> seen;
    for (const std::string& key : identity_keys(s, "_struct_conf")) {
        const std::string type = helix_type(s, key);
        if (seen.insert(type).second) rows.push_back({{"id", Cell::of(type)}});
    }
    return rows;
}

std::vector<Row> sheet_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Sheet& sh : s.sheets) {
        rows.push_back({{"id", Cell::of(sh.id)}, {"number_strands", integer(sh.num_strands)}});
    }
    return rows;
}

std::string sheet_key(const Sheet& sh, std::size_t k) {
    return compose_key({sh.id, strand_range_id(sh.strands[k - 1]), strand_range_id(sh.strands[k])});
}

/// Sense of every strand after the first, relative to the strand before it.
std::vector<Row> sheet_order_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Sheet& sh : s.sheets) {
        for (std::size_t k = 1; k < sh.strands.size(); ++k) {
            const Strand& st = sh.strands[k];
            if (st.sense == 0 && !has_extra(s, "_struct_sheet_order", sheet_key(sh, k))) continue;
            rows.push_back({{"sheet_id", Cell::of(sh.id)},
                            {"range_id_1", Cell::of(strand_range_id(sh.strands[k - 1]))},
                            {"range_id_2", Cell::of(strand_range_id(st))},
                            {"sense", Cell::of(st.sense > 0 ? "parallel" : st.sense < 0 ? "anti-parallel" : "")}});
        }
    }
    return rows;
}

std::vector<Row> sheet_range_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Sheet& sh : s.sheets) {
        for (const Strand& st : sh.strands) {
            Row row;
            put(row, "sheet_id", Cell::of(sh.id));
            put(row, "id", Cell::of(strand_range_id(st)));
            put_residue(row, st.begin, "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
                        "pdbx_beg_PDB_ins_code");
            put_residue(row, st.end, "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
                        "pdbx_end_PDB_ins_code");
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

std::vector<Row> sheet_hbond_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Sheet& sh : s.sheets) {
        for (std::size_t k = 1; k < sh.strands.size(); ++k) {
            const Strand& st = sh.strands[k];
            if (st.cur_atom.empty() && st.prev_atom.empty() &&
                !has_extra(s, "_pdbx_struct_sheet_hbond", sheet_key(sh, k))) {
                continue;
            }
            Row row;
            put(row, "sheet_id", Cell::of(sh.id));
            put(row, "range_id_1", Cell::of(strand_range_id(sh.strands[k - 1])));
            put(row, "range_id_2", Cell::of(strand_range_id(st)));
            put(row, "range_1_auth_atom_id", Cell::of(st.prev_atom));
            put_residue(row, st.prev, "range_1_auth_comp_id", "range_1_auth_asym_id", "range_1_auth_seq_id",
                        "range_1_PDB_ins_code");
            put(row, "range_2_auth_atom_id", Cell::of(st.cur_atom));
            put_residue(row, st.cur, "range_2_auth_comp_id", "range_2_auth_asym_id", "range_2_auth_seq_id",
                        "range_2_PDB_ins_code");
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

// --- SSBOND, LINK, CISPEP, SITE ----------------------------------------------------------------

void put_partner(Row& row, const ConnPartner& p, const std::string& n) {
    const std::string a = "ptnr" + n + "_";
    const std::string x = "pdbx_ptnr" + n + "_";
    row.emplace_back(a + "auth_asym_id", Cell::of(p.res.chain));
    row.emplace_back(a + "auth_comp_id", Cell::of(p.res.name));
    row.emplace_back(a + "auth_seq_id", integer(p.res.seq_num));
    row.emplace_back(x + "PDB_ins_code", Cell::of(ins_text(p.res.icode)));
    row.emplace_back(a + "label_atom_id", Cell::of(p.atom));
    row.emplace_back(x + "label_alt_id", Cell::of(ins_text(p.alt_loc)));
    row.emplace_back(a + "symmetry", Cell::of(cif_symmetry(p.symmetry)));
}

std::vector<Row> conn_rows(const Structure& s) {
    std::vector<Row> rows;
    const std::vector<std::string> ids = conn_ids(s.connections);
    for (std::size_t i = 0; i < s.connections.size(); ++i) {
        const Connection& c = s.connections[i];
        Row row;
        put(row, "id", unstored(ids[i]));
        put(row, "conn_type_id", Cell::of(c.type));
        put_partner(row, c.p1, "1");
        put_partner(row, c.p2, "2");
        put(row, "pdbx_dist_value", c.distance ? Cell::of(format_real(*c.distance)) : Cell::absent());
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> conn_type_rows(const Structure& s) {
    std::vector<Row> rows;
    std::set<std::string> seen;
    for (const Connection& c : s.connections) {
        if (seen.insert(c.type).second) rows.push_back({{"id", Cell::of(c.type)}});
    }
    return rows;
}

std::vector<Row> cis_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const CisPep& c : s.cispeps) {
        Row row;
        put(row, "pdbx_id", Cell::of(std::to_string(c.serial)));
        put_residue(row, c.pep1, "auth_comp_id", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code");
        put_residue(row, c.pep2, "pdbx_auth_comp_id_2", "pdbx_auth_asym_id_2", "pdbx_auth_seq_id_2",
                    "pdbx_PDB_ins_code_2");
        put(row, "pdbx_PDB_model_num", model_number(s, c.model));
        put(row, "pdbx_omega_angle", real(c.angle));
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> site_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Site& st : s.sites) {
        rows.push_back({{"id", Cell::of(st.id)},
                        {"pdbx_evidence_code", Cell::of(st.evidence)},
                        {"details", Cell::of(st.description)}});
    }
    return rows;
}

std::vector<Row> site_gen_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Site& st : s.sites) {
        for (const ResidueId& r : st.residues) {
            Row row;
            put(row, "id", unstored(ordinal_key(rows.size())));
            put(row, "site_id", Cell::of(st.id));
            put_residue(row, r, "auth_comp_id", "auth_asym_id", "auth_seq_id", "pdbx_auth_ins_code");
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

// --- CRYST1, ORIGX, SCALE, MTRIX ---------------------------------------------------------------

std::vector<Row> crystal_rows(const Structure& s, const std::string& category) {
    const Crystal& c = s.crystal;
    Row row;
    put(row, "entry_id", unstored(entry_key(s.meta)));
    if (category == "_cell") {
        if (!c.has_cell) return {};
        put(row, "length_a", real(c.a, 1.0));
        put(row, "length_b", real(c.b, 1.0));
        put(row, "length_c", real(c.c, 1.0));
        put(row, "angle_alpha", real(c.alpha, 90.0));
        put(row, "angle_beta", real(c.beta, 90.0));
        put(row, "angle_gamma", real(c.gamma, 90.0));
        put(row, "Z_PDB", c.z ? integer(*c.z, 1) : Cell::absent());
    } else if (category == "_symmetry") {
        if (!c.has_cell) return {};
        put(row, "space_group_name_H-M", Cell::of(c.space_group));
    } else if (category == "_database_PDB_matrix") {
        if (!c.has_origx) return {};
        put_transform(row, c.origx, "origx", "origx_vector");
    } else if (category == "_atom_sites") {
        if (!c.has_scale) return {};
        put_transform(row, c.scale, "fract_transf_matrix", "fract_transf_vector");
    }
    return {row};
}

std::vector<Row> ncs_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Crystal::Ncs& n : s.crystal.ncs) {
        Row row;
        put(row, "id", Cell::of(std::to_string(n.serial)));
        put(row, "code", Cell::of(n.given ? "given" : "generate", !n.given));
        put_transform(row, n.op, "matrix", "vector");
        rows.push_back(std::move(row));
    }
    return rows;
}

// --- REMARK 350, 465, 470 ------------------------------------------------------------------------

std::vector<Row> assembly_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Assembly& a : s.assemblies) {
        const bool author = !a.author_unit.empty();
        const bool software = !a.software_unit.empty() || !a.software.empty();
        const std::string details = author && software ? "author_and_software_defined_assembly"
                                    : author           ? "author_defined_assembly"
                                    : software         ? "software_defined_assembly"
                                                       : "";
        rows.push_back({{"id", Cell::of(a.id)},
                        {"details", Cell::of(details, !author && !software)},
                        {"method_details", Cell::of(a.software)},
                        {"oligomeric_details", Cell::of(author ? a.author_unit : a.software_unit)}});
    }
    return rows;
}

std::vector<Row> assembly_gen_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Assembly& a : s.assemblies) {
        for (const AssemblyGen& g : a.gens) {
            rows.push_back({{"assembly_id", Cell::of(a.id)},
                            {"oper_expression", Cell::of(oper_expression(g.oper_ids))},
                            {"asym_id_list", Cell::of(assembly_asym_ids(s, g.chains))}});
        }
    }
    return rows;
}

std::vector<Row> assembly_prop_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Assembly& a : s.assemblies) {
        for (const auto& p : a.properties) {
            rows.push_back({{"biol_id", Cell::of(a.id)}, {"type", Cell::of(p.first)}, {"value", real(p.second)}});
        }
    }
    return rows;
}

std::vector<Row> oper_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const Operator& op : s.operators) {
        Row row;
        put(row, "id", Cell::of(std::to_string(op.id)));
        put(row, "type", Cell::of(op.type));
        put_transform(row, op.op, "matrix", "vector");
        rows.push_back(std::move(row));
    }
    return rows;
}

void put_missing(Row& row, const Structure& s, std::size_t index, int model, const ResidueId& res) {
    put(row, "id", unstored(ordinal_key(index)));
    put(row, "PDB_model_num", model_number(s, model));
    // The reader takes a null flag as Y and 1.
    put(row, "polymer_flag", unstored("Y"));
    put(row, "occupancy_flag", unstored("1"));
    put_residue(row, res, "auth_comp_id", "auth_asym_id", "auth_seq_id", "PDB_ins_code");
}

std::vector<Row> unobs_residue_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const MissingResidue& m : s.missing_residues) {
        Row row;
        put_missing(row, s, rows.size(), m.model, m.res);
        rows.push_back(std::move(row));
    }
    return rows;
}

std::vector<Row> unobs_atom_rows(const Structure& s) {
    std::vector<Row> rows;
    for (const MissingAtoms& m : s.missing_atoms) {
        for (const std::string& atom : m.atoms) {
            Row row;
            put_missing(row, s, rows.size(), m.model, m.res);
            put(row, "auth_atom_id", Cell::of(atom));
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

std::vector<Row> build_owned(const Structure& s, const std::string& category) {
    const std::string c = lower(category);
    if (c == "_entry" || c == "_struct_keywords" || c == "_struct") return entry_rows(s, c);
    if (c == "_exptl") return exptl_rows(s);
    if (c == "_audit_author") return author_rows(s);
    if (c == "_entity") return entity_rows(s);
    if (c == "_entity_name_com") return name_com_rows(s);
    if (c == "_entity_poly") return poly_rows(s);
    if (source_token_carriers(c) != nullptr) return source_rows(s, c);
    if (c == "_struct_ref") return struct_ref_rows(s);
    if (c == "_struct_ref_seq") return struct_ref_seq_rows(s);
    if (c == "_struct_ref_seq_dif") return seq_dif_rows(s);
    if (c == "_entity_poly_seq") return poly_seq_rows(s);
    if (c == "_pdbx_poly_seq_scheme") return scheme_rows(s);
    if (c == "_pdbx_struct_mod_residue") return modres_rows(s);
    if (c == "_chem_comp") return chem_comp_rows(s);
    if (c == "_struct_conf") return conf_rows(s);
    if (c == "_struct_conf_type") return conf_type_rows(s);
    if (c == "_struct_sheet") return sheet_rows(s);
    if (c == "_struct_sheet_order") return sheet_order_rows(s);
    if (c == "_struct_sheet_range") return sheet_range_rows(s);
    if (c == "_pdbx_struct_sheet_hbond") return sheet_hbond_rows(s);
    if (c == "_struct_conn") return conn_rows(s);
    if (c == "_struct_conn_type") return conn_type_rows(s);
    if (c == "_struct_mon_prot_cis") return cis_rows(s);
    if (c == "_struct_site") return site_rows(s);
    if (c == "_struct_site_gen") return site_gen_rows(s);
    if (c == "_cell" || c == "_symmetry" || c == "_database_pdb_matrix" || c == "_atom_sites") {
        return crystal_rows(s, c == "_database_pdb_matrix" ? "_database_PDB_matrix" : c);
    }
    if (c == "_struct_ncs_oper") return ncs_rows(s);
    if (c == "_pdbx_struct_assembly") return assembly_rows(s);
    if (c == "_pdbx_struct_assembly_gen") return assembly_gen_rows(s);
    if (c == "_pdbx_struct_assembly_prop") return assembly_prop_rows(s);
    if (c == "_pdbx_struct_oper_list") return oper_rows(s);
    if (c == "_pdbx_unobs_or_zero_occ_residues") return unobs_residue_rows(s);
    if (c == "_pdbx_unobs_or_zero_occ_atoms") return unobs_atom_rows(s);
    return {};
}

// --- regenerated categories ------------------------------------------------------------------------

std::vector<Row> struct_asym_rows(const Structure& s) {
    std::vector<Row> rows;
    std::set<std::string> seen;
    const auto add = [&](const std::string& id, const std::string& entity) {
        if (id.empty() || !seen.insert(id).second) return;
        rows.push_back({{"id", Cell::of(id)}, {"entity_id", Cell::of(entity)}});
    };
    // Subchains with atoms first, in atom order, then those only an entity
    // lists. A branched subchain is a glycan instance, as in
    // `_pdbx_branch_scheme`, so it goes with its atoms.
    if (!s.models.empty()) {
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) add(r.label_asym_id, r.entity_id);
        }
    }
    for (const Entity& e : s.entities) {
        if (!s.models.empty() && lower(e.type) == "branched") continue;
        for (const std::string& sc : e.subchains) add(sc, e.id);
    }
    return rows;
}

std::vector<Row> nonpoly_scheme_rows(const Structure& s) {
    std::vector<Row> rows;
    if (s.models.empty()) return rows;
    std::map<std::string, std::string> entity_type;
    for (const Entity& e : s.entities) entity_type[e.id] = lower(e.type);
    std::map<std::string, int> counter;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            const auto t = entity_type.find(r.entity_id);
            // wwPDB lists branched residues (glycans) in `_pdbx_branch_scheme`
            // instead (regenerate_branch_scheme in mmcif_write.cpp).
            const bool nonpoly =
                t == entity_type.end() ? r.het : t->second != "polymer" && t->second != "branched";
            if (!nonpoly || r.label_asym_id.empty()) continue;
            rows.push_back({{"asym_id", Cell::of(r.label_asym_id)},
                            {"entity_id", Cell::of(r.entity_id)},
                            {"mon_id", Cell::of(r.label_comp_id.empty() ? r.name : r.label_comp_id)},
                            {"ndb_seq_num", Cell::of(std::to_string(++counter[r.label_asym_id]))},
                            {"pdb_seq_num", Cell::of(std::to_string(r.seq_num))},
                            {"auth_seq_num", Cell::of(std::to_string(r.seq_num))},
                            {"pdb_mon_id", Cell::of(r.name)},
                            {"auth_mon_id", Cell::of(r.name)},
                            {"pdb_strand_id", Cell::of(c.auth_id)},
                            {"pdb_ins_code", Cell::of(ins_text(r.icode))}});
        }
    }
    return rows;
}

std::vector<Row> template_rows(const Structure& s, bool atoms) {
    std::vector<Row> rows;
    for (const Component& c : s.components) {
        if (!c.has_template) continue;
        if (atoms) {
            for (const ComponentAtom& a : c.atoms) {
                // An unset charge is `?`; a column with no charge at all is
                // left out, as in the wwPDB source.
                const Cell charge = a.charge ? Cell::of(std::to_string(*a.charge)) : Cell::absent();
                rows.push_back({{"comp_id", Cell::of(c.id)},
                                {"atom_id", Cell::of(a.name)},
                                {"type_symbol", Cell::of(a.element)},
                                {"charge", charge}});
            }
        } else {
            for (const ComponentBond& b : c.bonds) {
                rows.push_back({{"comp_id", Cell::of(c.id)},
                                {"atom_id_1", Cell::of(b.atom1)},
                                {"atom_id_2", Cell::of(b.atom2)},
                                {"value_order", Cell::of(value_order_text(b.order))},
                                {"pdbx_aromatic_flag", Cell::of(b.aromatic ? "Y" : "N")}});
            }
        }
    }
    return rows;
}

std::vector<Row> atom_type_rows(const Structure& s) {
    std::set<std::string> elements;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                for (const Atom& a : r.atoms) {
                    if (!a.element.empty()) elements.insert(a.element);
                }
            }
        }
    }
    std::vector<Row> rows;
    for (const std::string& e : elements) rows.push_back({{"symbol", Cell::of(e)}});
    return rows;
}

}  // namespace

OutTable entity_atom_chains_table(const Structure& s) {
    OutTable t{"_oeio_entity_atom_chains", {"entity_id", "auth_asym_ids"}, {}};
    for (const Entity& e : s.entities) {
        if (!is_polymer(e) || !e.compnd.empty() || !e.sequence.empty()) continue;
        const std::vector<std::string> chains = atom_strands(s, e.id);
        t.rows.push_back({cif_quote(e.id, "_oeio_entity_atom_chains.entity_id"),
                          chains.empty() ? "?"
                                         : cif_quote(join(chains, ","), "_oeio_entity_atom_chains.auth_asym_ids")});
    }
    return t;
}

OutTable seqres_names_table(const Structure& s) {
    OutTable t{"_oeio_seqres_names", {"label_comp_id", "auth_comp_id"}, {}};
    for (const auto& [label, author] : seqres_names(s)) {
        t.rows.push_back({cif_quote(label, "_oeio_seqres_names.label_comp_id"),
                          cif_quote(author, "_oeio_seqres_names.auth_comp_id")});
    }
    return t;
}

std::vector<Row> owned_rows(const Structure& s, const std::string& category) {
    std::vector<Row> rows = build_owned(s, category);
    // Columns in the carrier's modelled order, so the reader files extra items
    // in the order it did on the first read.
    const CarrierSpec* spec = find_carrier(category);
    if (spec == nullptr) return rows;
    std::map<std::string, std::size_t> ranks;  // item as the builders spell it -> rank
    const auto rank = [&](const std::string& item) {
        auto it = ranks.find(item);
        if (it == ranks.end()) {
            std::size_t r = spec->modelled_items.size();
            for (std::size_t i = 0; i < spec->modelled_items.size(); ++i) {
                if (lower(spec->modelled_items[i]) == lower(item)) r = i;
            }
            it = ranks.emplace(item, r).first;
        }
        return it->second;
    };
    for (Row& row : rows) {
        std::stable_sort(row.begin(), row.end(),
                         [&](const auto& a, const auto& b) { return rank(a.first) < rank(b.first); });
    }
    return rows;
}

std::vector<Row> regenerated_rows(const Structure& s, const std::string& category) {
    const std::string c = lower(category);
    if (c == "_struct_asym") return struct_asym_rows(s);
    if (c == "_pdbx_nonpoly_scheme") return nonpoly_scheme_rows(s);
    if (c == "_chem_comp_atom") return template_rows(s, true);
    if (c == "_chem_comp_bond") return template_rows(s, false);
    if (c == "_atom_type") return atom_type_rows(s);
    return {};
}

bool has_polymer_entity(const Structure& s) {
    return std::any_of(s.entities.begin(), s.entities.end(), is_polymer);
}

namespace {

/// `_entity` value of \p item as written for \p e: a filed value replaces the
/// model's \p model_text unless it is a null over model text (merge_extra).
std::string written_entity_value(const Structure& s, const Entity& e, const std::string& item,
                                 const std::string& model_text) {
    const std::optional<std::string> v = filed(s, "_entity", compose_key({e.id}), item);
    if (!v || (is_null_marker(*v) && !model_text.empty())) return model_text;
    return raw_literal(*v);
}

std::string written_src_method(const Structure& s, const Entity& e) {
    std::string method;
    if (is_polymer(e)) {
        if (!e.source.empty() && e.source[0].first == "SYNTHETIC") {
            method = "syn";
        } else if (token(e.compnd, "ENGINEERED") == "YES") {
            method = "man";
        }
    }
    return lower(written_entity_value(s, e, "src_method", method));
}

}  // namespace

std::vector<SpecToken> derived_compnd(const Structure& s, const Entity& e) {
    // Without any COMPND token the writer says compnd_absent and the reader derives none.
    const bool any = std::any_of(s.entities.begin(), s.entities.end(),
                                 [](const Entity& x) { return !x.compnd.empty(); });
    if (!any || !is_polymer(e)) return {};
    // The items as entity_rows and name_com_rows write them.
    CompndItems items;
    items.description = written_entity_value(s, e, "pdbx_description",
                                             e.description.empty() ? token(e.compnd, "MOLECULE") : e.description);
    items.chains = join(e.strand_ids.empty() ? atom_strands(s, e.id) : e.strand_ids, ", ");
    items.fragment = written_entity_value(s, e, "pdbx_fragment", token(e.compnd, "FRAGMENT"));
    items.synonym = token(e.compnd, "SYNONYM");
    items.ec = written_entity_value(s, e, "pdbx_ec", token(e.compnd, "EC"));
    items.src_method = written_src_method(s, e);
    items.mutation = written_entity_value(s, e, "pdbx_mutation", token(e.compnd, "MUTATION") == "YES" ? "YES" : "");
    items.details = written_entity_value(s, e, "details", token(e.compnd, "OTHER_DETAILS"));
    return derive_compnd(items);
}

std::vector<SpecToken> derived_source(const Structure& s, const Entity& e) {
    if (!is_polymer(e)) return {};
    const std::string category = source_category(e);
    // source_rows writes each carrier item with its token's value.
    const auto value = [&e, &category](const std::string& item) {
        for (const TokenCarrier& tc : *source_token_carriers(category)) {
            if (item == tc.item) return token(e.source, tc.token);
        }
        return std::string();
    };
    return derive_source(category, written_src_method(s, e), value);
}

}  // namespace structure
}  // namespace oeio
