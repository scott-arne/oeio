/// \file mmcif_carriers.cpp
/// \brief The carrier and token tables of spec section 6.1, shared by the
/// mmCIF reader and writer.

#include "mmcif_carriers.h"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "pdb_format.h"

namespace oeio {
namespace structure {

namespace {

const std::vector<const char*> GEN_KEY = {"entity_id", "pdbx_src_id"};

std::vector<const char*> with_items(std::vector<const char*> head,
                                    const std::vector<TokenCarrier>& tokens) {
    for (const TokenCarrier& t : tokens) head.push_back(t.item);
    return head;
}

/// The twelve items of a 3x3 matrix plus translation, as mmCIF names them.
#define OEIO_MATRIX_ITEMS(m, v)                                                     \
    m "[1][1]", m "[1][2]", m "[1][3]", m "[2][1]", m "[2][2]", m "[2][3]", m "[3][1]", \
        m "[3][2]", m "[3][3]", v "[1]", v "[2]", v "[3]"

}  // namespace

const std::vector<TokenCarrier>& compnd_token_carriers() {
    static const std::vector<TokenCarrier> TOKENS = {
        {"MOLECULE", "_entity.pdbx_description"}, {"CHAIN", "_entity_poly.pdbx_strand_id"},
        {"FRAGMENT", "_entity.pdbx_fragment"},    {"SYNONYM", "_entity_name_com.name"},
        {"EC", "_entity.pdbx_ec"},                {"ENGINEERED", "_entity.src_method"},
        {"MUTATION", "_entity.pdbx_mutation"},    {"OTHER_DETAILS", "_entity.details"},
    };
    return TOKENS;
}

const std::vector<TokenCarrier>& source_gen_token_carriers() {
    static const std::vector<TokenCarrier> TOKENS = {
        {"FRAGMENT", "pdbx_gene_src_fragment"},
        {"ORGANISM_SCIENTIFIC", "pdbx_gene_src_scientific_name"},
        {"ORGANISM_COMMON", "gene_src_common_name"},
        {"ORGANISM_TAXID", "pdbx_gene_src_ncbi_taxonomy_id"},
        {"STRAIN", "gene_src_strain"},
        {"VARIANT", "pdbx_gene_src_variant"},
        {"CELL_LINE", "pdbx_gene_src_cell_line"},
        {"ATCC", "pdbx_gene_src_atcc"},
        {"ORGAN", "pdbx_gene_src_organ"},
        {"TISSUE", "gene_src_tissue"},
        {"CELL", "pdbx_gene_src_cell"},
        {"ORGANELLE", "pdbx_gene_src_organelle"},
        {"CELLULAR_LOCATION", "pdbx_gene_src_cellular_location"},
        {"GENE", "pdbx_gene_src_gene"},
        {"EXPRESSION_SYSTEM", "pdbx_host_org_scientific_name"},
        {"EXPRESSION_SYSTEM_COMMON", "pdbx_host_org_common_name"},
        {"EXPRESSION_SYSTEM_TAXID", "pdbx_host_org_ncbi_taxonomy_id"},
        {"EXPRESSION_SYSTEM_STRAIN", "pdbx_host_org_strain"},
        {"EXPRESSION_SYSTEM_VARIANT", "pdbx_host_org_variant"},
        {"EXPRESSION_SYSTEM_CELL_LINE", "pdbx_host_org_cell_line"},
        {"EXPRESSION_SYSTEM_ATCC_NUMBER", "pdbx_host_org_atcc"},
        {"EXPRESSION_SYSTEM_ORGAN", "pdbx_host_org_organ"},
        {"EXPRESSION_SYSTEM_TISSUE", "pdbx_host_org_tissue"},
        {"EXPRESSION_SYSTEM_CELL", "pdbx_host_org_cell"},
        {"EXPRESSION_SYSTEM_ORGANELLE", "pdbx_host_org_organelle"},
        {"EXPRESSION_SYSTEM_CELLULAR_LOCATION", "pdbx_host_org_cellular_location"},
        {"EXPRESSION_SYSTEM_VECTOR_TYPE", "pdbx_host_org_vector_type"},
        {"EXPRESSION_SYSTEM_VECTOR", "pdbx_host_org_vector"},
        {"EXPRESSION_SYSTEM_PLASMID", "plasmid_name"},
        {"EXPRESSION_SYSTEM_GENE", "pdbx_host_org_gene"},
        {"OTHER_DETAILS", "pdbx_description"},
    };
    return TOKENS;
}

const std::vector<TokenCarrier>& source_nat_token_carriers() {
    // _entity_src_nat names its organ and cellular location items with a
    // pdbx_ prefix, unlike the plain tissue and strain items.
    static const std::vector<TokenCarrier> TOKENS = {
        {"ORGANISM_SCIENTIFIC", "pdbx_organism_scientific"},
        {"ORGANISM_COMMON", "common_name"},
        {"ORGANISM_TAXID", "pdbx_ncbi_taxonomy_id"},
        {"STRAIN", "strain"},
        {"ORGAN", "pdbx_organ"},
        {"TISSUE", "tissue"},
        {"CELLULAR_LOCATION", "pdbx_cellular_location"},
    };
    return TOKENS;
}

const std::vector<TokenCarrier>& source_syn_token_carriers() {
    static const std::vector<TokenCarrier> TOKENS = {
        {"ORGANISM_SCIENTIFIC", "organism_scientific"},
        {"ORGANISM_COMMON", "organism_common_name"},
        {"ORGANISM_TAXID", "ncbi_taxonomy_id"},
        {"OTHER_DETAILS", "details"},
    };
    return TOKENS;
}

std::vector<SpecToken> derive_compnd(const CompndItems& items) {
    std::vector<SpecToken> out;
    const auto add = [&out](const char* token, const std::string& value) {
        if (!value.empty()) out.emplace_back(token, value);
    };
    const std::string method = lower(items.src_method);
    add("MOLECULE", items.description);
    add("CHAIN", items.chains);
    add("FRAGMENT", items.fragment);
    add("SYNONYM", items.synonym);
    add("EC", items.ec);
    add("ENGINEERED", method == "man" || method == "syn" ? "YES" : "");
    add("MUTATION", items.mutation.empty() ? "" : "YES");
    add("OTHER_DETAILS", items.details);
    return out;
}

const std::vector<TokenCarrier>* source_token_carriers(const std::string& category) {
    const std::string c = lower(category);
    if (c == "_entity_src_gen") return &source_gen_token_carriers();
    if (c == "_entity_src_nat") return &source_nat_token_carriers();
    if (c == "_pdbx_entity_src_syn") return &source_syn_token_carriers();
    return nullptr;
}

std::vector<SpecToken> derive_source(const std::string& category, const std::string& src_method,
                                     const std::function<std::string(const std::string&)>& value) {
    std::vector<SpecToken> out;
    const std::vector<TokenCarrier>* carriers = source_token_carriers(category);
    if (carriers == nullptr) {
        if (lower(src_method) == "syn") out.emplace_back("SYNTHETIC", "YES");
        return out;
    }
    if (carriers == &source_syn_token_carriers()) out.emplace_back("SYNTHETIC", "YES");
    for (const TokenCarrier& tc : *carriers) {
        const std::string v = value(tc.item);
        if (!v.empty()) out.emplace_back(tc.token, v);
    }
    return out;
}

const std::vector<CarrierSpec>& carrier_specs() {
    using V = std::vector<const char*>;
    static const std::vector<CarrierSpec> SPECS = {
        {"_struct_keywords", {"entry_id"}, {"entry_id", "pdbx_keywords", "text"}, false},
        {"_pdbx_database_status", {"entry_id"}, {"recvd_initial_deposition_date"}, true},
        {"_entry", {"id"}, {"id"}, false},
        {"_struct", {"entry_id"}, {"entry_id", "title"}, false},
        {"_exptl", {"entry_id", "method"}, {"entry_id", "method"}, false},
        {"_audit_author", {"pdbx_ordinal"}, {"name", "pdbx_ordinal"}, false},
        // src_method and pdbx_mutation only show as "YES" in COMPND, so their
        // values are not modelled and survive as extra items.
        {"_entity", {"id"}, {"id", "type", "pdbx_description", "pdbx_fragment", "pdbx_ec", "details"},
         false},
        {"_entity_name_com", {"entity_id"}, {"entity_id", "name"}, false},
        {"_entity_poly", {"entity_id"}, {"entity_id", "type", "pdbx_strand_id"}, false},
        {"_entity_src_gen", GEN_KEY, with_items(GEN_KEY, source_gen_token_carriers()), false},
        {"_entity_src_nat", GEN_KEY, with_items(GEN_KEY, source_nat_token_carriers()), false},
        {"_pdbx_entity_src_syn", GEN_KEY, with_items(GEN_KEY, source_syn_token_carriers()), false},
        {"_struct_ref", {"id"}, {"id", "db_name", "db_code", "pdbx_db_accession"}, false},
        {"_struct_ref_seq", {"align_id"},
         V{"align_id", "ref_id", "pdbx_PDB_id_code", "pdbx_strand_id", "pdbx_auth_seq_align_beg",
           "pdbx_seq_align_beg_ins_code", "pdbx_auth_seq_align_end", "pdbx_seq_align_end_ins_code",
           "pdbx_db_accession", "db_align_beg", "pdbx_db_align_beg_ins_code", "db_align_end",
           "pdbx_db_align_end_ins_code"},
         false},
        {"_struct_ref_seq_dif", {"pdbx_ordinal"},
         V{"pdbx_ordinal", "pdbx_pdb_id_code", "mon_id", "pdbx_pdb_strand_id", "pdbx_auth_seq_num",
           "pdbx_pdb_ins_code", "pdbx_seq_db_name", "pdbx_seq_db_accession_code", "db_mon_id",
           "pdbx_seq_db_seq_num", "details"},
         false},
        {"_entity_poly_seq", {"entity_id", "num", "mon_id"}, {"entity_id", "num", "mon_id"}, false},
        {"_pdbx_poly_seq_scheme", {"asym_id", "seq_id", "mon_id"},
         V{"asym_id", "entity_id", "seq_id", "mon_id", "ndb_seq_num", "pdb_seq_num", "auth_seq_num",
           "pdb_mon_id", "auth_mon_id", "pdb_strand_id", "pdb_ins_code", "hetero"},
         false},
        {"_pdbx_struct_mod_residue", {"id"},
         V{"id", "auth_asym_id", "auth_comp_id", "auth_seq_id", "PDB_ins_code", "parent_comp_id",
           "details"},
         false},
        {"_chem_comp", {"id"}, {"id", "type", "name", "pdbx_synonyms", "formula"}, false},
        {"_struct_conf", {"id"},
         V{"conf_type_id", "id", "pdbx_PDB_helix_id", "beg_auth_comp_id", "beg_auth_asym_id",
           "beg_auth_seq_id", "pdbx_beg_PDB_ins_code", "end_auth_comp_id", "end_auth_asym_id",
           "end_auth_seq_id", "pdbx_end_PDB_ins_code", "pdbx_PDB_helix_class", "details",
           "pdbx_PDB_helix_length"},
         false},
        {"_struct_conf_type", {"id"}, {"id"}, false},
        {"_struct_sheet", {"id"}, {"id", "number_strands"}, false},
        {"_struct_sheet_order", {"sheet_id", "range_id_1", "range_id_2"},
         {"sheet_id", "range_id_1", "range_id_2", "sense"}, false},
        {"_struct_sheet_range", {"sheet_id", "id"},
         V{"sheet_id", "id", "beg_auth_comp_id", "beg_auth_asym_id", "beg_auth_seq_id",
           "pdbx_beg_PDB_ins_code", "end_auth_comp_id", "end_auth_asym_id", "end_auth_seq_id",
           "pdbx_end_PDB_ins_code"},
         false},
        {"_pdbx_struct_sheet_hbond", {"sheet_id", "range_id_1", "range_id_2"},
         V{"sheet_id", "range_id_1", "range_id_2", "range_1_auth_atom_id", "range_1_auth_comp_id",
           "range_1_auth_asym_id", "range_1_auth_seq_id", "range_1_PDB_ins_code",
           "range_2_auth_atom_id", "range_2_auth_comp_id", "range_2_auth_asym_id",
           "range_2_auth_seq_id", "range_2_PDB_ins_code"},
         false},
        {"_struct_conn", {"id"},
         V{"id", "conn_type_id", "ptnr1_auth_asym_id", "ptnr1_auth_comp_id", "ptnr1_auth_seq_id",
           "pdbx_ptnr1_PDB_ins_code", "ptnr1_label_atom_id", "pdbx_ptnr1_label_alt_id",
           "ptnr1_symmetry", "ptnr2_auth_asym_id", "ptnr2_auth_comp_id", "ptnr2_auth_seq_id",
           "pdbx_ptnr2_PDB_ins_code", "ptnr2_label_atom_id", "pdbx_ptnr2_label_alt_id",
           "ptnr2_symmetry", "pdbx_dist_value"},
         false},
        {"_struct_conn_type", {"id"}, {"id"}, false},
        {"_struct_mon_prot_cis", {"pdbx_id"},
         V{"pdbx_id", "auth_comp_id", "auth_seq_id", "auth_asym_id", "pdbx_PDB_ins_code",
           "pdbx_auth_comp_id_2", "pdbx_auth_seq_id_2", "pdbx_auth_asym_id_2",
           "pdbx_PDB_ins_code_2", "pdbx_PDB_model_num", "pdbx_omega_angle"},
         false},
        {"_struct_site", {"id"}, {"id", "pdbx_evidence_code", "details"}, false},
        {"_struct_site_gen", {"id"},
         V{"id", "site_id", "auth_comp_id", "auth_asym_id", "auth_seq_id", "pdbx_auth_ins_code"},
         false},
        {"_cell", {"entry_id"},
         V{"entry_id", "length_a", "length_b", "length_c", "angle_alpha", "angle_beta",
           "angle_gamma", "Z_PDB"},
         false},
        {"_symmetry", {"entry_id"}, {"entry_id", "space_group_name_H-M"}, false},
        {"_database_PDB_matrix", {"entry_id"},
         V{"entry_id", OEIO_MATRIX_ITEMS("origx", "origx_vector")}, false},
        {"_atom_sites", {"entry_id"},
         V{"entry_id", OEIO_MATRIX_ITEMS("fract_transf_matrix", "fract_transf_vector")}, false},
        {"_struct_ncs_oper", {"id"}, V{"id", "code", OEIO_MATRIX_ITEMS("matrix", "vector")}, false},
        {"_refine", {"pdbx_refine_id"}, {"ls_d_res_high"}, true},
        {"_reflns", {"entry_id"}, {"d_resolution_high"}, true},
        {"_em_3d_reconstruction", {"id"}, {"resolution"}, true},
        {"_pdbx_struct_assembly", {"id"}, {"id", "details", "method_details", "oligomeric_details"},
         false},
        {"_pdbx_struct_assembly_gen", {"assembly_id", "oper_expression", "asym_id_list"},
         {"assembly_id", "oper_expression", "asym_id_list"}, false},
        {"_pdbx_struct_assembly_prop", {"biol_id", "type"}, {"biol_id", "type", "value"}, false},
        {"_pdbx_struct_oper_list", {"id"}, V{"id", "type", OEIO_MATRIX_ITEMS("matrix", "vector")},
         false},
        {"_pdbx_unobs_or_zero_occ_residues", {"id"},
         V{"id", "PDB_model_num", "polymer_flag", "occupancy_flag", "auth_asym_id", "auth_comp_id",
           "auth_seq_id", "PDB_ins_code"},
         false},
        {"_pdbx_unobs_or_zero_occ_atoms", {"id"},
         V{"id", "PDB_model_num", "polymer_flag", "occupancy_flag", "auth_asym_id", "auth_comp_id",
           "auth_seq_id", "PDB_ins_code", "auth_atom_id"},
         false},
        // Regenerated from the atoms on every write.
        {"_atom_site", {}, {}, false},
        {"_atom_type", {}, {}, false},
        {"_chem_comp_atom", {}, {}, false},
        {"_chem_comp_bond", {}, {}, false},
        {"_struct_asym", {}, {}, false},
        {"_pdbx_nonpoly_scheme", {}, {}, false},
    };
    return SPECS;
}

const CarrierSpec* find_carrier(const std::string& category) {
    const std::string name = lower(category);
    for (const CarrierSpec& spec : carrier_specs()) {
        if (lower(spec.category) == name) return &spec;
    }
    return nullptr;
}

bool is_regenerated_category(const std::string& category) {
    const CarrierSpec* spec = find_carrier(category);
    return spec != nullptr && spec->key_items.empty();
}

bool is_owned_category(const std::string& category) {
    const CarrierSpec* spec = find_carrier(category);
    return spec != nullptr && !spec->patched && !spec->key_items.empty();
}

bool is_patched_category(const std::string& category) {
    const CarrierSpec* spec = find_carrier(category);
    return spec != nullptr && spec->patched;
}

// --- key regeneration ------------------------------------------------------------

std::string entry_key(const Metadata& meta) {
    return meta.entry_id.empty() ? meta.id_code : meta.entry_id;
}

std::string ordinal_key(std::size_t index) { return std::to_string(index + 1); }

std::string conn_id(const std::vector<Connection>& connections, std::size_t i) {
    std::size_t count = 0;
    for (std::size_t j = 0; j <= i; ++j) {
        if (connections[j].type == connections[i].type) ++count;
    }
    return connections[i].type + std::to_string(count);
}

std::vector<std::string> conn_ids(const std::vector<Connection>& connections) {
    std::map<std::string, std::size_t> counts;  // connections of each type so far
    std::vector<std::string> ids;
    ids.reserve(connections.size());
    for (const Connection& c : connections) ids.push_back(c.type + std::to_string(++counts[c.type]));
    return ids;
}

std::string source_row_id(const Entity& e) { return e.source_id.empty() ? "1" : e.source_id; }

std::string helix_conf_id(std::size_t i) { return "HELX_P" + std::to_string(i + 1); }

std::string strand_range_id(const Strand& strand) { return std::to_string(strand.strand); }

std::string oper_expression(const std::vector<int>& ids) {
    if (ids.size() == 1) return std::to_string(ids[0]);
    std::string out;
    for (std::size_t i = 0; i < ids.size();) {
        std::size_t j = i;
        while (j + 1 < ids.size() && ids[j + 1] == ids[j] + 1) ++j;
        if (!out.empty()) out += ",";
        if (j - i >= 2) {
            out += std::to_string(ids[i]) + "-" + std::to_string(ids[j]);
            i = j + 1;
        } else {
            out += std::to_string(ids[i]);
            ++i;
        }
    }
    return "(" + out + ")";
}

std::string assembly_asym_ids(const Structure& s, const std::vector<std::string>& chains) {
    std::vector<std::string> ids;
    const auto add = [&ids](const std::string& id) {
        if (std::find(ids.begin(), ids.end(), id) == ids.end()) ids.push_back(id);
    };
    for (const std::string& chain : chains) {
        if (s.models.empty()) break;
        for (const Chain& c : s.models[0].chains) {
            if (c.auth_id != chain) continue;
            for (const Residue& r : c.residues) {
                if (!r.label_asym_id.empty()) add(r.label_asym_id);
            }
        }
    }
    std::string out;
    for (const std::string& id : ids) out += (out.empty() ? "" : ",") + id;
    return out;
}

std::map<std::string, std::string> label_asym_chains(const Structure& s) {
    std::map<std::string, std::string> out;
    if (s.models.empty()) return out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (!r.atoms.empty()) out.emplace(r.label_asym_id, c.auth_id);
        }
    }
    return out;
}

std::vector<std::string> derived_assembly_chains(const std::map<std::string, std::string>& label_asym_chain,
                                                 const std::string& asym_id_list) {
    std::vector<std::string> chains;
    std::size_t pos = 0;
    while (pos <= asym_id_list.size()) {
        std::size_t end = asym_id_list.find(',', pos);
        if (end == std::string::npos) end = asym_id_list.size();
        const std::string piece = asym_id_list.substr(pos, end - pos);
        const std::string asym = col(piece, 1, static_cast<int>(piece.size()));
        pos = end + 1;
        if (asym.empty()) continue;
        const auto it = label_asym_chain.find(asym);
        const std::string& chain = it == label_asym_chain.end() ? asym : it->second;
        if (std::find(chains.begin(), chains.end(), chain) == chains.end()) chains.push_back(chain);
    }
    return chains;
}

// --- extra_items keys of position-numbered rows ------------------------------------

namespace {

std::string icode_text(char icode) { return icode == ' ' ? std::string() : std::string(1, icode); }

using Fields = std::vector<std::string>;

Fields operator+(Fields a, const Fields& b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

// Each identity below has a fixed field count per category, so the residue
// and partner fields are spliced in flat rather than composed as nested keys.
Fields residue_fields(const ResidueId& r) {
    return {r.chain, std::to_string(r.seq_num), icode_text(r.icode), r.name};
}

Fields partner_fields(const ConnPartner& p) {
    return residue_fields(p.res) + Fields{p.atom, icode_text(p.alt_loc), p.symmetry};
}

// Exact to the last bit, so two elements read from different values never
// share a full identity; the reader and the writer format the same double.
std::string real_text(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}

/// Appends "#n" to the n-th repeat of an identity (n >= 2), so keys stay
/// unique and repeats are numbered in model order. compose_key escapes every
/// "#" of a field, so this suffix cannot be mistaken for a field's own text.
std::vector<std::string> with_occurrences(std::vector<std::string> ids) {
    std::map<std::string, int> seen;
    for (std::string& id : ids) {
        const int n = ++seen[id];
        if (n > 1) id += "#" + std::to_string(n);
    }
    return ids;
}

}  // namespace

std::string compose_key(const std::vector<std::string>& fields) {
    std::string out;
    for (std::size_t i = 0; i < fields.size(); ++i) {
        if (i > 0) out += '|';
        for (char c : fields[i]) {
            if (c == '\\' || c == '|' || c == '#') out += '\\';
            out += c;
        }
    }
    return out;
}

const char* positional_id_item(const std::string& category) {
    static const std::pair<const char*, const char*> IDS[] = {
        {"_audit_author", "pdbx_ordinal"},
        {"_struct_ref_seq", "align_id"},
        {"_struct_ref_seq_dif", "pdbx_ordinal"},
        {"_pdbx_struct_mod_residue", "id"},
        {"_struct_conf", "id"},
        {"_struct_conn", "id"},
        {"_struct_site_gen", "id"},
        {"_pdbx_unobs_or_zero_occ_residues", "id"},
        {"_pdbx_unobs_or_zero_occ_atoms", "id"},
    };
    const std::string name = lower(category);
    for (const auto& id : IDS) {
        if (name == id.first) return id.second;
    }
    return nullptr;
}

RowIdentity author_identity(const std::string& name) { return {{name}, {}}; }

RowIdentity dbref_identity(const DbRef& ref) {
    return {{ref.chain, std::to_string(ref.seq_begin), icode_text(ref.ins_begin), std::to_string(ref.seq_end),
             icode_text(ref.ins_end)},
            {ref.id_code, ref.db_name, ref.db_accession, ref.db_id_code, std::to_string(ref.db_seq_begin),
             icode_text(ref.db_ins_begin), std::to_string(ref.db_seq_end), icode_text(ref.db_ins_end),
             ref.long_form ? "1" : "0"}};
}

RowIdentity seqadv_identity(const SeqAdv& adv) {
    return {residue_fields(adv.res) +
                Fields{adv.db_res, adv.db_seq ? std::to_string(*adv.db_seq) : std::string()},
            {adv.id_code, adv.db_name, adv.db_accession, adv.conflict}};
}

RowIdentity modres_identity(const ModRes& mod) {
    return {residue_fields(mod.res), {mod.id_code, mod.std_res, mod.comment}};
}

RowIdentity helix_identity(const Helix& helix) {
    return {residue_fields(helix.begin) + residue_fields(helix.end),
            {helix.id, std::to_string(helix.helix_class), helix.comment, std::to_string(helix.length),
             std::to_string(helix.serial)}};
}

RowIdentity conn_identity(const Connection& conn) {
    return {Fields{conn.type} + partner_fields(conn.p1) + partner_fields(conn.p2),
            {conn.p1.element, conn.p2.element, conn.distance ? real_text(*conn.distance) : std::string()}};
}

RowIdentity cis_identity(const CisPep& cis) {
    return {residue_fields(cis.pep1) + residue_fields(cis.pep2) + Fields{std::to_string(cis.model)},
            {std::to_string(cis.serial), real_text(cis.angle)}};
}

RowIdentity site_gen_identity(const Site& site, const ResidueId& res) {
    return {Fields{site.id} + residue_fields(res), {site.evidence, site.description}};
}

RowIdentity missing_residue_identity(const MissingResidue& missing) {
    return {Fields{std::to_string(missing.model)} + residue_fields(missing.res), {}};
}

RowIdentity missing_atom_identity(const MissingAtoms& missing, const std::string& atom) {
    return {Fields{std::to_string(missing.model)} + residue_fields(missing.res) + Fields{atom}, {}};
}

std::vector<std::string> identity_keys(const Structure& s, const std::string& category) {
    const std::string name = lower(category);
    std::vector<RowIdentity> ids;
    if (name == "_audit_author") {
        for (const std::string& a : s.meta.authors) ids.push_back(author_identity(a));
    } else if (name == "_struct_ref_seq") {
        for (const DbRef& d : s.dbrefs) ids.push_back(dbref_identity(d));
    } else if (name == "_struct_ref_seq_dif") {
        for (const SeqAdv& a : s.seqadvs) ids.push_back(seqadv_identity(a));
    } else if (name == "_pdbx_struct_mod_residue") {
        for (const ModRes& m : s.modres) ids.push_back(modres_identity(m));
    } else if (name == "_struct_conf") {
        for (const Helix& h : s.helices) ids.push_back(helix_identity(h));
    } else if (name == "_struct_conn") {
        for (const Connection& c : s.connections) ids.push_back(conn_identity(c));
    } else if (name == "_struct_mon_prot_cis") {
        for (const CisPep& c : s.cispeps) ids.push_back(cis_identity(c));
    } else if (name == "_struct_site_gen") {
        for (const Site& site : s.sites) {
            for (const ResidueId& r : site.residues) ids.push_back(site_gen_identity(site, r));
        }
    } else if (name == "_pdbx_unobs_or_zero_occ_residues") {
        for (const MissingResidue& m : s.missing_residues) ids.push_back(missing_residue_identity(m));
    } else if (name == "_pdbx_unobs_or_zero_occ_atoms") {
        for (const MissingAtoms& m : s.missing_atoms) {
            for (const std::string& atom : m.atoms) ids.push_back(missing_atom_identity(m, atom));
        }
    }
    if (ids.empty()) return {};

    std::vector<std::string> briefs;
    std::map<std::string, int> brief_count;
    for (const RowIdentity& id : ids) {
        briefs.push_back(compose_key(id.brief));
        ++brief_count[briefs.back()];
    }
    const CarrierSpec* spec = find_carrier(category);
    const auto filed = spec != nullptr ? s.extra_items.find(spec->category) : s.extra_items.end();
    // A full key has more fields than the short key of its category (or equals
    // it when the model stores nothing more), so the two tiers cannot collide.
    std::vector<std::string> keys;
    for (std::size_t i = 0; i < ids.size(); ++i) {
        const std::string full = compose_key(ids[i].brief + ids[i].rest);
        const bool collides = brief_count[briefs[i]] > 1;
        const bool collided = filed != s.extra_items.end() && filed->second.count(full) != 0;
        keys.push_back(collides || collided ? full : briefs[i]);
    }
    return with_occurrences(std::move(keys));
}

namespace {

std::vector<std::string> split_words(const std::string& text) {
    std::vector<std::string> out;
    std::string word;
    for (char c : text) {
        if (c == ' ') {
            if (!word.empty()) out.push_back(word);
            word.clear();
        } else {
            word += c;
        }
    }
    if (!word.empty()) out.push_back(word);
    return out;
}

std::string join_words(const std::vector<std::string>& words) {
    std::string out;
    for (const std::string& w : words) out += (out.empty() ? "" : " ") + w;
    return out;
}

bool all_digits(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

}  // namespace

std::string pdb_formula(const std::string& formula) {
    std::string up = formula;
    std::transform(up.begin(), up.end(), up.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    std::vector<std::string> parts = split_words(up);
    if (parts.size() > 1) {
        std::string& last = parts.back();
        const bool signed_charge = last[0] == '-' || last[0] == '+';
        const std::string digits = signed_charge ? last.substr(1) : last;
        if (all_digits(digits)) last = digits + (signed_charge ? last[0] : '+');
    }
    return join_words(parts);
}

std::string mmcif_formula(const std::string& pdb) {
    std::vector<std::string> parts = split_words(pdb);
    for (std::size_t i = 0; i < parts.size(); ++i) {
        std::string& part = parts[i];
        const char sign = part.empty() ? ' ' : part.back();
        if (i + 1 == parts.size() && i > 0 && (sign == '-' || sign == '+') &&
            all_digits(part.substr(0, part.size() - 1))) {
            const std::string digits = part.substr(0, part.size() - 1);
            part = sign == '-' ? "-" + digits : digits;
            continue;
        }
        // An element symbol is one capital and lower-case letters after it.
        bool after_letter = false;
        for (char& c : part) {
            const bool letter = std::isalpha(static_cast<unsigned char>(c)) != 0;
            if (letter) {
                c = static_cast<char>(after_letter ? std::tolower(static_cast<unsigned char>(c))
                                                   : std::toupper(static_cast<unsigned char>(c)));
            }
            after_letter = letter;
        }
    }
    return join_words(parts);
}

const char* value_order_text(int order) {
    switch (order) {
        case 2: return "doub";
        case 3: return "trip";
        case 4: return "quad";
        default: return "sing";
    }
}

int value_order_number(const std::string& value_order) {
    const std::string v = lower(value_order);
    if (v == "doub") return 2;
    if (v == "trip") return 3;
    if (v == "quad") return 4;
    return 1;
}

bool resolution_not_applicable_by_method(const Metadata& meta) {
    if (meta.resolution || meta.methods.empty()) return false;
    return std::none_of(meta.methods.begin(), meta.methods.end(), [](std::string method) {
        std::transform(method.begin(), method.end(), method.begin(),
                       [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
        return method.find("DIFFRACTION") != std::string::npos ||
               method.find("MICROSCOPY") != std::string::npos;
    });
}

std::map<std::string, int> derived_formul_numbers(const Structure& s) {
    std::map<std::string, int> out;
    if (s.models.empty()) return out;
    const auto is_water = [](const std::string& name) { return name == "HOH" || name == "DOD"; };
    std::set<std::string> polymer_chains;
    for (const Entity& e : s.entities) {
        if (lower(e.type) == "polymer") polymer_chains.insert(e.strand_ids.begin(), e.strand_ids.end());
    }
    if (polymer_chains.empty()) {
        for (const Chain& c : s.models[0].chains) {
            for (const Residue& r : c.residues) {
                if (!r.het) polymer_chains.insert(c.auth_id);
            }
        }
    }
    std::vector<std::pair<std::string, int>> groups;  // non-water name, residue count
    std::vector<std::string> waters;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (!r.het) continue;
            if (is_water(r.name)) {
                if (std::find(waters.begin(), waters.end(), r.name) == waters.end()) waters.push_back(r.name);
                continue;
            }
            auto it = std::find_if(groups.begin(), groups.end(),
                                   [&](const auto& g) { return g.first == r.name; });
            if (it == groups.end()) {
                groups.emplace_back(r.name, 0);
                it = groups.end() - 1;
            }
            ++it->second;
        }
    }
    int number = static_cast<int>(polymer_chains.size()) + 1;
    for (const auto& g : groups) {
        out[g.first] = number;
        number += g.second;
    }
    for (const std::string& w : waters) out[w] = number;
    return out;
}

std::string written_entity_type(const Entity& e) {
    const bool listed = !e.compnd.empty() || !e.source.empty() || !e.sequence.empty();
    return e.type.empty() && listed ? "polymer" : e.type;
}

std::vector<int> derived_segments(const Structure& s, const Model& m) {
    std::map<std::string, std::string> entity_type;
    bool typed = false;
    for (const Entity& e : s.entities) {
        const std::string type = lower(written_entity_type(e));
        entity_type.emplace(e.id, type);
        typed = typed || !type.empty();
    }
    const auto type_of = [&entity_type](const Residue& r) {
        const auto it = entity_type.find(r.entity_id);
        return it == entity_type.end() ? std::string() : it->second;
    };
    std::set<std::string> polymer_subchains;
    for (const Chain& c : m.chains) {
        for (const Residue& r : c.residues) {
            const bool polymer = typed ? type_of(r) == "polymer" : !r.het && !r.atoms.empty();
            if (polymer) polymer_subchains.insert(r.label_asym_id);
        }
    }
    const auto is_polymer = [&](const Residue& r) {
        const std::string type = typed ? type_of(r) : std::string();
        return type.empty() ? polymer_subchains.count(r.label_asym_id) != 0 : type == "polymer";
    };
    std::vector<int> out;
    int segment = 1;
    const Residue* prev = nullptr;
    for (const Chain& c : m.chains) {
        for (const Residue& r : c.residues) {
            if (!r.atoms.empty()) {
                if (prev != nullptr && is_polymer(*prev) && prev->label_asym_id != r.label_asym_id) ++segment;
                prev = &r;
            }
            out.push_back(segment);
        }
    }
    return out;
}

std::string label_fingerprint(const Model& m) {
    std::uint64_t hash = 14695981039346656037ULL;
    const auto add = [&hash](const std::string& text) {
        for (char c : text) hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
    };
    // The residues in order with what from_oemol's derivation reads of them
    // (author identity, HETATM flag, segment) and what it derives, so a
    // residue added, removed, renamed, moved to another segment or
    // relabelled changes it. Chain objects are not: to_oemol's molecule
    // keeps only the author chain of each residue. '\x1f' cannot occur in
    // CIF values.
    for (const Chain& c : m.chains) {
        for (const Residue& r : c.residues) {
            add(c.auth_id + '\x1f' + std::to_string(r.seq_num) + '\x1f' + r.icode + '\x1f' + r.name + '\x1f' +
                (r.het ? "H" : "A") + '\x1f' + std::to_string(r.segment) + '\x1f' + r.label_asym_id + '\x1f' +
                r.entity_id + '\x1f' + (r.label_seq_id ? std::to_string(*r.label_seq_id) : std::string(".")) +
                '\n');
        }
    }
    char text[17];
    std::snprintf(text, sizeof(text), "%016llx", static_cast<unsigned long long>(hash));
    return text;
}

std::string derived_title(const Structure& s, bool has_pairs) {
    return derived_title(s, has_pairs, s.meta.title, s.meta.entry_id, s.block_name);
}

std::string derived_title(const Structure& s, bool has_pairs, const std::string& title,
                          const std::string& entry_id, const std::string& block_name) {
    for (const Entity& e : s.entities) {
        for (const SpecToken& t : e.compnd) {
            if (t.first == "MOLECULE" && !t.second.empty()) return pdb_free_text(s.meta, t.second);
        }
    }
    // OEChem's PDB reader gives a TITLE-only file no title. The TITLE text
    // would also come back from OEChem's PDB writer as a COMPND record
    // whenever the record has no HEADER.
    if (s.meta.pdb_title_without_molecule) return {};
    if (!title.empty()) return title;
    if (!entry_id.empty()) return entry_id;
    // The block name is the writer's, not the record's; OEChem's PDB writer
    // would print it as a COMPND record the source never had.
    if (has_pairs) return {};
    return block_name;
}

std::string derived_conn_element(const ConnPartner& p, const std::string* atom_element) {
    if (atom_element != nullptr && !atom_element->empty()) return *atom_element;
    // A monatomic ion names its component and its atom by its element (MG,
    // ZN, NA), and a two-letter element decides the LINK atom-name alignment.
    const bool ion_name = p.atom.size() == 2 && p.atom == p.res.name &&
                          std::all_of(p.atom.begin(), p.atom.end(), [](unsigned char ch) { return std::isalpha(ch); });
    if (ion_name) {
        std::string element = p.atom;
        for (char& ch : element) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        return element;
    }
    return element_from_pdb_field(p.atom.size() >= 4 ? p.atom : fixed(" " + p.atom, 4));
}

namespace {

/// PartnerAtoms::atom_key without its atom name, shared by a residue's atoms.
std::string partner_residue_key(const std::string& chain, int seq, char icode, const std::string& name) {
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

}  // namespace

PartnerAtoms::PartnerAtoms(const Structure& s) {
    if (s.models.empty()) return;
    // A partner names its atom by label_atom_id; models[0] decides the
    // author name, and an atom it lacks takes one from a later model.
    std::size_t atoms = 0;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) atoms += r.atoms.size();
    }
    label_name.reserve(atoms);
    element.reserve(atoms);
    for (std::size_t mi = 0; mi < s.models.size(); ++mi) {
        for (const Chain& c : s.models[mi].chains) {
            for (const Residue& r : c.residues) {
                const std::string prefix = partner_residue_key(c.auth_id, r.seq_num, r.icode, r.name);
                for (const Atom& a : r.atoms) {
                    std::string key = prefix + a.name;
                    // Most atoms have no label name of their own, so
                    // both maps take the same key.
                    const bool own_label = !a.label_name.empty() && a.label_name != a.name;
                    const bool added =
                        label_name.emplace(own_label ? prefix + a.label_name : key, a.name).second;
                    if (mi == 0 || added) element.emplace(std::move(key), a.element);
                }
            }
        }
    }
}

std::string PartnerAtoms::atom_key(const std::string& chain, int seq, char icode, const std::string& name,
                                   const std::string& atom) {
    return partner_residue_key(chain, seq, icode, name) + atom;
}

const std::string* PartnerAtoms::element_of(const ConnPartner& p) const {
    const auto it = element.find(atom_key(p.res.chain, p.res.seq_num, p.res.icode, p.res.name, p.atom));
    return it == element.end() ? nullptr : &it->second;
}

}  // namespace structure
}  // namespace oeio
