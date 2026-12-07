/// \file test_mmcif_read_meta.cpp
/// \brief mmCIF metadata carriers (spec section 6.1) read into Structure.

#include <gtest/gtest.h>

#include <oechem.h>
#include <oesystem.h>

#include <algorithm>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "../../../src/structure/mmcif_carriers.h"
#include "../../../src/structure/pdb_format.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {
using namespace oeio::structure;
using oeio::test::MINIMAL_ATOMS;

Structure read_meta(const std::string& categories) {
    return MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
}

std::vector<std::string> records_of(const Structure& s, const std::string& tag) {
    std::vector<std::string> out;
    for (const PdbRecord& r : to_pdb_records(s)) {
        if (r.first == fixed(tag, 6)) out.push_back(join_line(r));
    }
    return out;
}

const RawCategory* find_extra(const Structure& s, const std::string& name) {
    for (const RawCategory& c : s.extra_categories) {
        if (c.name == name) return &c;
    }
    return nullptr;
}

const RawCategory* find_rows(const Structure& s, const std::string& name) {
    for (const RawCategory& c : s.extra_rows) {
        if (c.name == name) return &c;
    }
    return nullptr;
}

/// Column \p item of every row of \p c.
std::vector<std::string> column(const RawCategory& c, const std::string& item) {
    const auto it = std::find(c.items.begin(), c.items.end(), item);
    std::vector<std::string> out;
    if (it == c.items.end()) return out;
    const std::size_t index = static_cast<std::size_t>(it - c.items.begin());
    for (const auto& row : c.rows) out.push_back(row.at(index));
    return out;
}

TEST(MmcifMeta, HeaderCarriers) {
    const char* cif = R"(data_1ABC
_entry.id 1ABC
_struct_keywords.entry_id 1ABC
_struct_keywords.pdbx_keywords 'PLANT PROTEIN'
_struct_keywords.text 'PLANT SEED PROTEIN, PLANT PROTEIN'
_pdbx_database_status.entry_id 1ABC
_pdbx_database_status.recvd_initial_deposition_date 1981-04-30
_pdbx_database_status.status_code REL
_struct.entry_id 1ABC
_struct.title 'WATER STRUCTURE OF A HYDROPHOBIC PROTEIN'
_struct.pdbx_descriptor CRAMBIN
loop_
_audit_author.name
_audit_author.pdbx_ordinal
'Hendrickson, W.A.' 1
'Teeter, M.M.' 2
)";
    Structure s = MmcifDocument(std::string(cif) + MINIMAL_ATOMS, "h").read_block(0);
    EXPECT_EQ(s.meta.id_code, "1ABC");
    EXPECT_EQ(s.meta.deposition_date, "1981-04-30");
    EXPECT_EQ(s.meta.classification, "PLANT PROTEIN");
    EXPECT_EQ(s.meta.authors.size(), 2u);
    // patched category stays passthrough, with its other items intact
    ASSERT_EQ(s.extra_categories.size(), 1u);
    EXPECT_EQ(s.extra_categories[0].name, "_pdbx_database_status");
    // owned category's unmodelled item survives in extra_items
    EXPECT_EQ(s.extra_items.at("_struct").at("1ABC").at(0),
              (std::pair<std::string, std::string>{"pdbx_descriptor", "CRAMBIN"}));
}

TEST(MmcifMeta, TitleKeywordsAndAuthors) {
    Structure s = read_meta(
        "_struct.entry_id X\n_struct.title 'Trp-cage miniprotein'\n"
        "_struct_keywords.entry_id X\n_struct_keywords.text 'miniprotein, DE NOVO'\n"
        "loop_\n_audit_author.name\n_audit_author.pdbx_ordinal\n_audit_author.identifier_ORCID\n"
        "'Neidigh, J.W.' 1 ?\n'Andersen, N.H.' 2 0000-0001\n");
    // mmCIF letter case is kept in the model; the PDB view upper-cases free
    // text (wwPDB convention). Authors stay in mmCIF form.
    EXPECT_EQ(s.meta.title, "Trp-cage miniprotein");
    EXPECT_EQ(s.meta.keywords, "miniprotein, DE NOVO");
    EXPECT_TRUE(s.meta.pdb_text_upper);
    EXPECT_EQ(records_of(s, "TITLE"), (std::vector<std::string>{"TITLE     TRP-CAGE MINIPROTEIN"}));
    EXPECT_EQ(records_of(s, "KEYWDS"), (std::vector<std::string>{"KEYWDS    MINIPROTEIN, DE NOVO"}));
    EXPECT_EQ(s.meta.authors, (std::vector<std::string>{"Neidigh, J.W.", "Andersen, N.H."}));
    // Author rows are numbered by position, so their items are keyed by name,
    // the raw ordinal first.
    EXPECT_EQ(s.extra_items.at("_audit_author").at("Andersen, N.H.").at(0),
              (std::pair<std::string, std::string>{"pdbx_ordinal", "2"}));
    EXPECT_EQ(s.extra_items.at("_audit_author").at("Andersen, N.H.").at(1),
              (std::pair<std::string, std::string>{"identifier_ORCID", "0000-0001"}));
    EXPECT_EQ(s.extra_items.at("_audit_author").at("Neidigh, J.W.").at(1).second, "?");
}

TEST(MmcifMeta, MixedCaseKeptInModelAndUpperCasedInPdbView) {
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("3htb.cif.gz")), "3htb").read_block(0);
    EXPECT_EQ(s.meta.title, "2-propylphenol in complex with T4 lysozyme L99A/M102Q");
    EXPECT_EQ(s.meta.keywords, "HYDROLASE, GLYCOSIDASE, BACTERIOLYTIC ENZYME, Antimicrobial");
    EXPECT_TRUE(s.meta.pdb_text_upper);
    EXPECT_EQ(records_of(s, "TITLE"),
              (std::vector<std::string>{"TITLE     2-PROPYLPHENOL IN COMPLEX WITH T4 LYSOZYME L99A/M102Q"}));
}

TEST(MmcifMeta, PrivateVerbatimFlagKeepsPdbTextCase) {
    // A block oeio wrote from verbatim PDB text says so; its PDB view keeps case.
    Structure s = read_meta("_oeio_structure.pdb_text_verbatim YES\n"
                            "_struct.entry_id X\n_struct.title 'Trp-cage miniprotein'\n");
    EXPECT_FALSE(s.meta.pdb_text_upper);
    EXPECT_EQ(records_of(s, "TITLE"), (std::vector<std::string>{"TITLE     Trp-cage miniprotein"}));
    EXPECT_TRUE(read_meta("_oeio_structure.pdb_text_verbatim no\n").meta.pdb_text_upper);
}

TEST(MmcifMeta, PrivateHeaderlessFlag) {
    EXPECT_TRUE(read_meta("_oeio_structure.headerless YES\n").meta.headerless);
    EXPECT_FALSE(read_meta("_oeio_structure.headerless no\n").meta.headerless);
    EXPECT_FALSE(read_meta("_entry.id X\n").meta.headerless);
}

TEST(MmcifMeta, LowerCaseExptlMethodKeyMatchesItsExtraItems) {
    Structure s = read_meta("_entry.id X\n_exptl.entry_id X\n_exptl.method 'x-ray diffraction'\n"
                            "_exptl.crystals_number 1\n");
    EXPECT_EQ(s.meta.methods, (std::vector<std::string>{"x-ray diffraction"}));
    // The stored method is the key the writer will produce for this row.
    EXPECT_EQ(s.extra_items.at("_exptl").count("X|" + s.meta.methods[0]), 1u);
    // Lower-case methods still count as diffraction (no NOT APPLICABLE).
    EXPECT_FALSE(s.meta.resolution_not_applicable);
    EXPECT_EQ(records_of(s, "EXPDTA"), (std::vector<std::string>{"EXPDTA    X-RAY DIFFRACTION"}));
}

TEST(MmcifMeta, EntryIdLongerThanFourIsNotIdCode) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    EXPECT_EQ(s.meta.id_code, "");
    EXPECT_EQ(s.meta.entry_id, "SYNTHETIC - 1");
}

TEST(MmcifMeta, ExptlMethodsAndResolutionPrecedence) {
    Structure s = read_meta(
        "_entry.id X\nloop_\n_exptl.entry_id\n_exptl.method\n_exptl.crystals_number\n"
        "X 'X-RAY DIFFRACTION' 1\nX 'NEUTRON DIFFRACTION' ?\n"
        "_reflns.entry_id X\n_reflns.d_resolution_high 1.90\n_reflns.number_obs 100\n"
        "_em_3d_reconstruction.id 1\n_em_3d_reconstruction.resolution 3.5\n");
    EXPECT_EQ(s.meta.methods, (std::vector<std::string>{"X-RAY DIFFRACTION", "NEUTRON DIFFRACTION"}));
    ASSERT_TRUE(s.meta.resolution.has_value());
    EXPECT_DOUBLE_EQ(*s.meta.resolution, 1.90);
    EXPECT_FALSE(s.meta.resolution_not_applicable);
    EXPECT_NE(find_extra(s, "_reflns"), nullptr);
    EXPECT_NE(find_extra(s, "_em_3d_reconstruction"), nullptr);
    EXPECT_EQ(s.extra_items.at("_exptl").at("X|X-RAY DIFFRACTION").at(0),
              (std::pair<std::string, std::string>{"crystals_number", "1"}));
}

TEST(MmcifMeta, RefineWinsAndEmIsLastResort) {
    Structure s = read_meta(
        "loop_\n_refine.pdbx_refine_id\n_refine.ls_d_res_high\n'X-RAY DIFFRACTION' 1.5\n"
        "'NEUTRON DIFFRACTION' 2.5\n_reflns.entry_id X\n_reflns.d_resolution_high 1.90\n");
    ASSERT_TRUE(s.meta.resolution.has_value());
    EXPECT_DOUBLE_EQ(*s.meta.resolution, 1.5);
    Structure em = read_meta("_exptl.entry_id X\n_exptl.method 'ELECTRON MICROSCOPY'\n"
                             "_em_3d_reconstruction.id 1\n_em_3d_reconstruction.resolution 3.5\n");
    ASSERT_TRUE(em.meta.resolution.has_value());
    EXPECT_DOUBLE_EQ(*em.meta.resolution, 3.5);
}

TEST(MmcifMeta, NmrWithoutResolutionIsNotApplicable) {
    Structure s = read_meta("_exptl.entry_id X\n_exptl.method 'SOLUTION NMR'\n");
    EXPECT_FALSE(s.meta.resolution.has_value());
    EXPECT_TRUE(s.meta.resolution_not_applicable);
    Structure em = read_meta("_exptl.entry_id X\n_exptl.method 'ELECTRON MICROSCOPY'\n");
    EXPECT_FALSE(em.meta.resolution_not_applicable);
}

TEST(MmcifMeta, PrivateNotApplicableFlagOverridesTheMethod) {
    // oeio says so when its model disagrees with what the method implies.
    Structure nmr = read_meta("_oeio_structure.resolution_not_applicable no\n"
                              "_exptl.entry_id X\n_exptl.method 'SOLUTION NMR'\n");
    EXPECT_FALSE(nmr.meta.resolution_not_applicable);
    EXPECT_TRUE(records_of(nmr, "REMARK").empty());
    Structure none = read_meta("_oeio_structure.resolution_not_applicable YES\n");
    EXPECT_TRUE(none.meta.resolution_not_applicable);
    EXPECT_EQ(records_of(none, "REMARK"),
              (std::vector<std::string>{"REMARK   2", "REMARK   2 RESOLUTION. NOT APPLICABLE."}));
}

TEST(MmcifMeta, PrivateCrystalFlagsStopUnitCellAndOrigx) {
    const std::string sites =
        "_atom_sites.entry_id X\n"
        "_atom_sites.fract_transf_matrix[1][1] 0.1\n_atom_sites.fract_transf_matrix[1][2] 0\n"
        "_atom_sites.fract_transf_matrix[1][3] 0\n_atom_sites.fract_transf_matrix[2][1] 0\n"
        "_atom_sites.fract_transf_matrix[2][2] 0.1\n_atom_sites.fract_transf_matrix[2][3] 0\n"
        "_atom_sites.fract_transf_matrix[3][1] 0\n_atom_sites.fract_transf_matrix[3][2] 0\n"
        "_atom_sites.fract_transf_matrix[3][3] 0.1\n_atom_sites.fract_transf_vector[1] 0\n"
        "_atom_sites.fract_transf_vector[2] 0\n_atom_sites.fract_transf_vector[3] 0\n";
    // wwPDB blocks: SCALE alone implies the unit cell and identity ORIGX.
    Structure wwpdb = read_meta(sites);
    EXPECT_TRUE(wwpdb.crystal.has_cell);
    EXPECT_TRUE(wwpdb.crystal.has_origx);
    Structure s = read_meta("_oeio_structure.cell_absent yes\n_oeio_structure.origx_absent yes\n" + sites);
    EXPECT_TRUE(s.crystal.has_scale);
    EXPECT_FALSE(s.crystal.has_cell);
    EXPECT_FALSE(s.crystal.has_origx);
}

TEST(MmcifMeta, OeioPrivateCategories) {
    // The writer emits only records no adapter could decode, so every
    // private row comes back, a mapped tag included, even when an adapter
    // produces that family too (_entry gives the HEADER id code).
    std::string cif = std::string("data_p\n_entry.id 1CRN\n_oeio_structure.model_numbers_explicit yes\n"
        "loop_\n_oeio_pdb_record.ordinal\n_oeio_pdb_record.tag\n_oeio_pdb_record.value\n"
        "1 REVDAT '   1   16-JUL-81 1CRN    0'\n2 HEADER 'UNDECODED HEADER TEXT'\n") + MINIMAL_ATOMS;
    Structure s = MmcifDocument(cif, "p").read_block(0);
    EXPECT_TRUE(s.meta.model_numbers_explicit);
    ASSERT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_EQ(s.extra_pdb_records[0].first, "REVDAT");
    EXPECT_EQ(s.extra_pdb_records[0].second, "   1   16-JUL-81 1CRN    0");
    EXPECT_EQ(s.extra_pdb_records[1].first, "HEADER");
    EXPECT_EQ(s.extra_pdb_records[1].second, "UNDECODED HEADER TEXT");
    EXPECT_TRUE(s.extra_categories.empty());
}

TEST(MmcifMeta, UnconsumedCategoriesPassThroughInFileOrder) {
    Structure s = read_meta(
        "_software.name REFMAC\n_software.version 5.8\n"
        "loop_\n_citation_author.citation_id\n_citation_author.name\nprimary 'Doe, J.'\nprimary ?\n"
        "_atom_type.symbol C\n_space_group.name_H-M_alt 'P 1'\n");
    ASSERT_EQ(s.extra_categories.size(), 3u);  // _atom_type is regenerated
    EXPECT_EQ(s.extra_categories[0].name, "_software");
    EXPECT_EQ(s.extra_categories[0].items, (std::vector<std::string>{"name", "version"}));
    EXPECT_EQ(s.extra_categories[0].rows, (std::vector<std::vector<std::string>>{{"REFMAC", "5.8"}}));
    EXPECT_EQ(s.extra_categories[1].name, "_citation_author");
    ASSERT_EQ(s.extra_categories[1].rows.size(), 2u);
    EXPECT_EQ(s.extra_categories[1].rows[1][1], "?");
    EXPECT_EQ(s.extra_categories[2].name, "_space_group");
}

TEST(MmcifMeta, EntityCompndAndGenSource) {
    Structure s = read_meta(R"(loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
_entity.formula_weight
_entity.pdbx_ec
_entity.pdbx_mutation
_entity.pdbx_fragment
_entity.details
1 polymer man Lysozyme 18646.3 3.2.1.17 S38D ? ?
2 water nat water 18.015 ? ? ? ?
_entity_name_com.entity_id 1
_entity_name_com.name 'Lysis protein, Muramidase'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.nstd_linkage no
_entity_poly.pdbx_strand_id A,B
_entity_src_gen.entity_id 1
_entity_src_gen.pdbx_src_id 1
_entity_src_gen.pdbx_gene_src_scientific_name 'Enterobacteria phage T4'
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id 10665
_entity_src_gen.pdbx_gene_src_gene E
_entity_src_gen.pdbx_host_org_scientific_name 'Escherichia coli'
_entity_src_gen.plasmid_name M13
_entity_src_gen.gene_src_genus ?
)");
    ASSERT_EQ(s.entities.size(), 2u);
    const Entity& e = s.entities[0];
    EXPECT_EQ(e.id, "1");
    EXPECT_EQ(e.type, "polymer");
    EXPECT_EQ(e.polymer_type, "polypeptide(L)");
    EXPECT_EQ(e.description, "Lysozyme");
    // Token values keep the file's case; COMPND/SOURCE upper-case them.
    EXPECT_EQ(e.strand_ids, (std::vector<std::string>{"A", "B"}));
    EXPECT_EQ(e.compnd, (std::vector<SpecToken>{{"MOLECULE", "Lysozyme"},
                                                {"CHAIN", "A, B"},
                                                {"SYNONYM", "Lysis protein, Muramidase"},
                                                {"EC", "3.2.1.17"},
                                                {"ENGINEERED", "YES"},
                                                {"MUTATION", "YES"}}));
    EXPECT_EQ(e.source, (std::vector<SpecToken>{{"ORGANISM_SCIENTIFIC", "Enterobacteria phage T4"},
                                                {"ORGANISM_TAXID", "10665"},
                                                {"GENE", "E"},
                                                {"EXPRESSION_SYSTEM", "Escherichia coli"},
                                                {"EXPRESSION_SYSTEM_PLASMID", "M13"}}));
    EXPECT_EQ(records_of(s, "COMPND")[1], "COMPND   2 MOLECULE: LYSOZYME;");
    EXPECT_EQ(records_of(s, "SOURCE")[1], "SOURCE   2 ORGANISM_SCIENTIFIC: ENTEROBACTERIA PHAGE T4;");
    // Water gets no COMPND block: wwPDB lists polymer entities only.
    EXPECT_TRUE(s.entities[1].compnd.empty());
    EXPECT_EQ(s.entities[1].type, "water");
    const auto& extra = s.extra_items.at("_entity").at("1");
    EXPECT_NE(std::find(extra.begin(), extra.end(),
                        std::pair<std::string, std::string>{"formula_weight", "18646.3"}),
              extra.end());
    EXPECT_EQ(s.extra_items.at("_entity_poly").at("1").at(0),
              (std::pair<std::string, std::string>{"nstd_linkage", "no"}));
    EXPECT_EQ(s.extra_items.at("_entity_src_gen").at("1|1").back(),
              (std::pair<std::string, std::string>{"gene_src_genus", "?"}));
}

/// Polymer entity 1 with three `_entity_name_com` rows (one null, one in
/// mixed case), and a non-polymer entity 2 with a name of its own, which
/// COMPND does not list.
constexpr const char* SYNONYM_ROWS = R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer Lysozyme
2 non-polymer 'SULFATE ION'
loop_
_entity_name_com.entity_id
_entity_name_com.name
1 'FIRST NAME'
1 ?
1 'Second name'
2 'LIGAND NAME'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
)";

/// The joined COMPND text of \p s.
std::string compnd_text(const Structure& s) {
    std::string text;
    for (const std::string& line : records_of(s, "COMPND")) text += line.substr(10) + "\n";
    return text;
}

TEST(MmcifMeta, CompndSynonymJoinsEveryNameRowOfTheEntity) {
    const Structure s = read_meta(SYNONYM_ROWS);
    ASSERT_EQ(s.entities.size(), 2u);
    // The model keeps the rows as rows: the first name is the token, the
    // others pass through whole.
    EXPECT_EQ(s.entities[0].compnd,
              (std::vector<SpecToken>{{"MOLECULE", "Lysozyme"}, {"CHAIN", "A"}, {"SYNONYM", "FIRST NAME"}}));
    const RawCategory* rows = find_rows(s, "_entity_name_com");
    ASSERT_NE(rows, nullptr);
    EXPECT_EQ(column(*rows, "name"), (std::vector<std::string>{"?", "Second name", "LIGAND NAME"}));
    // COMPND lists every name of the entity, as wwPDB does: joined with ", ".
    EXPECT_NE(compnd_text(s).find("SYNONYM: FIRST NAME, SECOND NAME\n"), std::string::npos) << compnd_text(s);
    EXPECT_EQ(compnd_text(s).find("LIGAND"), std::string::npos) << compnd_text(s);

    // mmCIF -> mmCIF writes every row back.
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure back = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(back.entities[0].compnd, s.entities[0].compnd) << out.str();
    ASSERT_NE(find_rows(back, "_entity_name_com"), nullptr) << out.str();
    EXPECT_EQ(column(*find_rows(back, "_entity_name_com"), "name"), column(*rows, "name")) << out.str();
    EXPECT_EQ(records_of(back, "COMPND"), records_of(s, "COMPND"));
}

/// Value of the entity's SYNONYM token, or "" without one.
std::string synonym_of(const Entity& e) {
    for (const SpecToken& t : e.compnd) {
        if (t.first == "SYNONYM") return t.second;
    }
    return "";
}

TEST(MmcifMeta, CompndSynonymDecodedAgainstTheNameRows) {
    // The PDB view decoded onto the Structure it came from (the bridge's
    // second pass) gives the rows back as rows, not the joined text in the
    // first row and the second row again. Like every token of that pass, a
    // name takes the view's upper case.
    const Structure s = read_meta(SYNONYM_ROWS);
    const std::vector<PdbRecord> records = to_pdb_records(s);
    Structure again = s;
    from_pdb_records(records, again);
    EXPECT_EQ(synonym_of(again.entities[0]), "FIRST NAME");
    ASSERT_NE(find_rows(again, "_entity_name_com"), nullptr);
    EXPECT_EQ(column(*find_rows(again, "_entity_name_com"), "name"),
              (std::vector<std::string>{"?", "SECOND NAME", "LIGAND NAME"}));
    EXPECT_EQ(records_of(again, "COMPND"), records_of(s, "COMPND"));

    // An edited synonym list replaces the entity's names, null row and the
    // other entity's name aside.
    std::vector<PdbRecord> edited = records;
    bool replaced = false;
    for (PdbRecord& r : edited) {
        const std::size_t at = r.second.find("SYNONYM: FIRST NAME, SECOND NAME");
        if (at == std::string::npos) continue;
        r.second.replace(at, std::string("SYNONYM: FIRST NAME, SECOND NAME").size(), "SYNONYM: ONLY NAME");
        replaced = true;
    }
    ASSERT_TRUE(replaced);
    Structure changed = s;
    from_pdb_records(edited, changed);
    EXPECT_EQ(synonym_of(changed.entities[0]), "ONLY NAME");
    ASSERT_NE(find_rows(changed, "_entity_name_com"), nullptr);
    EXPECT_EQ(column(*find_rows(changed, "_entity_name_com"), "name"),
              (std::vector<std::string>{"?", "LIGAND NAME"}));
    EXPECT_NE(compnd_text(changed).find("SYNONYM: ONLY NAME\n"), std::string::npos) << compnd_text(changed);
}

TEST(MmcifMeta, NatAndSynSources) {
    Structure s = read_meta(R"(loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
1 polymer nat 'Toxin II'
2 polymer syn TC5b
3 polymer syn 'DNA (5'-D(*CP*G)-3')'
4 non-polymer syn 'PHOSPHATE ION'
_entity_src_nat.entity_id 1
_entity_src_nat.pdbx_src_id 1
_entity_src_nat.pdbx_organism_scientific 'Androctonus australis'
_entity_src_nat.pdbx_ncbi_taxonomy_id 70175
_entity_src_nat.strain hector
_entity_src_nat.genus Androctonus
_pdbx_entity_src_syn.entity_id 2
_pdbx_entity_src_syn.pdbx_src_id 1
_pdbx_entity_src_syn.organism_scientific ?
_pdbx_entity_src_syn.details 'Solid-phase synthesis.'
)");
    ASSERT_EQ(s.entities.size(), 4u);
    EXPECT_EQ(s.entities[0].source, (std::vector<SpecToken>{{"ORGANISM_SCIENTIFIC", "Androctonus australis"},
                                                            {"ORGANISM_TAXID", "70175"},
                                                            {"STRAIN", "hector"}}));
    // The GLY residue of MINIMAL_ATOMS is entity 1, so its chain is the strand.
    EXPECT_EQ(s.entities[0].compnd, (std::vector<SpecToken>{{"MOLECULE", "Toxin II"}, {"CHAIN", "A"}}));
    EXPECT_EQ(s.entities[1].source, (std::vector<SpecToken>{{"SYNTHETIC", "YES"},
                                                            {"OTHER_DETAILS", "Solid-phase synthesis."}}));
    // A synthetic entity is ENGINEERED in wwPDB files too.
    EXPECT_EQ(s.entities[1].compnd.back(), (SpecToken{"ENGINEERED", "YES"}));
    // A synthetic polymer without a source row still says SYNTHETIC (1BNA).
    EXPECT_EQ(s.entities[2].source, (std::vector<SpecToken>{{"SYNTHETIC", "YES"}}));
    EXPECT_TRUE(s.entities[3].source.empty());
    EXPECT_TRUE(s.entities[3].compnd.empty());
}

TEST(MmcifMeta, StrandIdsDerivedFromResiduesWhenAbsent) {
    Structure s = read_meta("_entity.id 1\n_entity.type polymer\n"
                            "_entity_poly_seq.entity_id 1\n_entity_poly_seq.num 1\n_entity_poly_seq.mon_id GLY\n");
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A"}));
    EXPECT_EQ(s.entities[0].subchains, (std::vector<std::string>{"A"}));
    EXPECT_EQ(s.entities[0].sequence, (std::vector<std::string>{"GLY"}));
}

TEST(MmcifMeta, SequenceKeepsFirstHeterogeneityAlternative) {
    Structure s = read_meta(
        "_entity.id 1\n_entity.type polymer\n_entity_poly.entity_id 1\n_entity_poly.pdbx_strand_id A\n"
        "loop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n"
        "_entity_poly_seq.hetero\n1 1 GLY n\n1 2 ALA y\n1 2 SER y\n1 3 CYS n\n");
    EXPECT_EQ(s.entities[0].sequence, (std::vector<std::string>{"GLY", "ALA", "CYS"}));
    // The alternative's row is kept whole; the writer emits one row per position.
    const RawCategory* alt = find_rows(s, "_entity_poly_seq");
    ASSERT_NE(alt, nullptr);
    EXPECT_EQ(alt->items, (std::vector<std::string>{"entity_id", "num", "mon_id", "hetero"}));
    EXPECT_EQ(alt->rows, (std::vector<std::vector<std::string>>{{"1", "2", "SER", "y"}}));
    EXPECT_EQ(s.extra_items.at("_entity_poly_seq").count("1|2|SER"), 0u);
    EXPECT_EQ(records_of(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 A    3  GLY ALA CYS"}));
}

TEST(MmcifMeta, SeqresJoinsSegmentsSharingAuthorChain) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    std::vector<std::string> seqres;
    for (const auto& r : to_pdb_records(s)) if (r.first == "SEQRES") seqres.push_back(r.second);
    ASSERT_EQ(seqres.size(), 1u);
    EXPECT_EQ(seqres[0], "   1 R    6  ALA GLY CYS CYS GLY SER");
}

TEST(MmcifMeta, CrystalCarriers) {
    Structure s = read_meta(R"(_entry.id X
_cell.entry_id X
_cell.length_a 40.960
_cell.length_b 18.650
_cell.length_c 22.520
_cell.angle_alpha 90.00
_cell.angle_beta 90.77
_cell.angle_gamma 90.00
_cell.Z_PDB 2
_cell.pdbx_unique_axis ?
_symmetry.entry_id X
_symmetry.space_group_name_H-M 'P 1 21 1'
_database_PDB_matrix.entry_id X
_database_PDB_matrix.origx[1][1] 1.0
_database_PDB_matrix.origx[1][2] 0.0
_database_PDB_matrix.origx[1][3] 0.0
_database_PDB_matrix.origx[2][1] 0.0
_database_PDB_matrix.origx[2][2] 1.0
_database_PDB_matrix.origx[2][3] 0.0
_database_PDB_matrix.origx[3][1] 0.0
_database_PDB_matrix.origx[3][2] 0.0
_database_PDB_matrix.origx[3][3] 1.0
_database_PDB_matrix.origx_vector[1] 0.5
_database_PDB_matrix.origx_vector[2] 0.0
_database_PDB_matrix.origx_vector[3] 0.0
_atom_sites.entry_id X
_atom_sites.fract_transf_matrix[1][1] 0.024414
_atom_sites.fract_transf_matrix[1][2] 0.0
_atom_sites.fract_transf_matrix[1][3] 0.000328
_atom_sites.fract_transf_matrix[2][1] 0.0
_atom_sites.fract_transf_matrix[2][2] 0.053619
_atom_sites.fract_transf_matrix[2][3] 0.0
_atom_sites.fract_transf_matrix[3][1] 0.0
_atom_sites.fract_transf_matrix[3][2] 0.0
_atom_sites.fract_transf_matrix[3][3] 0.044409
_atom_sites.fract_transf_vector[1] 0.0
_atom_sites.fract_transf_vector[2] 0.0
_atom_sites.fract_transf_vector[3] 0.0
loop_
_struct_ncs_oper.id
_struct_ncs_oper.code
_struct_ncs_oper.matrix[1][1]
_struct_ncs_oper.matrix[1][2]
_struct_ncs_oper.matrix[1][3]
_struct_ncs_oper.matrix[2][1]
_struct_ncs_oper.matrix[2][2]
_struct_ncs_oper.matrix[2][3]
_struct_ncs_oper.matrix[3][1]
_struct_ncs_oper.matrix[3][2]
_struct_ncs_oper.matrix[3][3]
_struct_ncs_oper.vector[1]
_struct_ncs_oper.vector[2]
_struct_ncs_oper.vector[3]
1 given    1 0 0 0 1 0 0 0 1 0 0 0
2 generate 0 1 0 1 0 0 0 0 1 1 2 3
)");
    const Crystal& c = s.crystal;
    ASSERT_TRUE(c.has_cell);
    EXPECT_DOUBLE_EQ(c.beta, 90.77);
    EXPECT_EQ(c.space_group, "P 1 21 1");
    EXPECT_EQ(c.z, 2);
    ASSERT_TRUE(c.has_origx);
    EXPECT_DOUBLE_EQ(c.origx.t[0], 0.5);
    ASSERT_TRUE(c.has_scale);
    EXPECT_DOUBLE_EQ(c.scale.m[0][2], 0.000328);
    ASSERT_EQ(c.ncs.size(), 2u);
    EXPECT_TRUE(c.ncs[0].given);
    EXPECT_FALSE(c.ncs[1].given);
    EXPECT_EQ(c.ncs[1].serial, 2);
    EXPECT_DOUBLE_EQ(c.ncs[1].op.t[2], 3.0);
    EXPECT_EQ(s.extra_items.at("_cell").at("X").at(0),
              (std::pair<std::string, std::string>{"pdbx_unique_axis", "?"}));
    EXPECT_EQ(records_of(s, "CRYST1"),
              (std::vector<std::string>{"CRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2"}));
}

TEST(MmcifMeta, SpaceGroupFallsBackToSpaceGroupCategory) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    EXPECT_TRUE(s.crystal.has_cell);
    EXPECT_EQ(s.crystal.space_group, "P 1");
    EXPECT_EQ(s.crystal.z, 1);
}

TEST(MmcifMeta, UnitCellDefaultsWhenOnlyScaleExists) {
    // wwPDB writes CRYST1 1 1 1 90 90 90 P 1 for entries without a cell (1L2Y).
    Structure s = read_meta(
        "_atom_sites.entry_id X\n_atom_sites.fract_transf_matrix[1][1] 1.0\n");
    EXPECT_EQ(records_of(s, "CRYST1"),
              (std::vector<std::string>{"CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1"}));
    EXPECT_TRUE(records_of(read_meta(""), "CRYST1").empty());
}

TEST(MmcifMeta, DbrefSeqadvModres) {
    Structure s = read_meta(R"(_entry.id 3HTB
_struct_ref.id 1
_struct_ref.db_name UNP
_struct_ref.db_code LYS_BPT4
_struct_ref.pdbx_db_accession P00720
_struct_ref.entity_id 1
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_PDB_id_code
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.pdbx_seq_align_beg_ins_code
_struct_ref_seq.seq_align_end
_struct_ref_seq.pdbx_seq_align_end_ins_code
_struct_ref_seq.pdbx_db_accession
_struct_ref_seq.db_align_beg
_struct_ref_seq.pdbx_db_align_beg_ins_code
_struct_ref_seq.db_align_end
_struct_ref_seq.pdbx_db_align_end_ins_code
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
1 1 3HTB A 1 ? 164 ? P00720 1 ? 164 ? 1 164
2 1 3HTB B 1 ? 164 ? A0A0123456789 1 ? 164 ? 1 164
_struct_ref_seq_dif.align_id 1
_struct_ref_seq_dif.pdbx_pdb_id_code 3HTB
_struct_ref_seq_dif.mon_id ASP
_struct_ref_seq_dif.pdbx_pdb_strand_id A
_struct_ref_seq_dif.seq_num 38
_struct_ref_seq_dif.pdbx_pdb_ins_code ?
_struct_ref_seq_dif.pdbx_seq_db_name UNP
_struct_ref_seq_dif.pdbx_seq_db_accession_code P00720
_struct_ref_seq_dif.db_mon_id SER
_struct_ref_seq_dif.pdbx_seq_db_seq_num 38
_struct_ref_seq_dif.details 'engineered mutation'
_struct_ref_seq_dif.pdbx_auth_seq_num 38
_struct_ref_seq_dif.pdbx_ordinal 1
_pdbx_struct_mod_residue.id 1
_pdbx_struct_mod_residue.auth_asym_id A
_pdbx_struct_mod_residue.auth_comp_id MSE
_pdbx_struct_mod_residue.auth_seq_id 1
_pdbx_struct_mod_residue.PDB_ins_code ?
_pdbx_struct_mod_residue.parent_comp_id MET
_pdbx_struct_mod_residue.details 'modified residue'
)");
    ASSERT_EQ(s.dbrefs.size(), 2u);
    EXPECT_FALSE(s.dbrefs[0].long_form);
    EXPECT_TRUE(s.dbrefs[1].long_form);
    EXPECT_EQ(records_of(s, "DBREF")[0],
              "DBREF  3HTB A    1   164  UNP    P00720   LYS_BPT4         1    164");
    ASSERT_EQ(s.seqadvs.size(), 1u);
    EXPECT_EQ(records_of(s, "SEQADV")[0],
              "SEQADV 3HTB ASP A   38  UNP  P00720    SER    38 ENGINEERED MUTATION");
    ASSERT_EQ(s.modres.size(), 1u);
    EXPECT_EQ(records_of(s, "MODRES")[0], "MODRES 3HTB MSE A    1  MET  MODIFIED RESIDUE");
}

TEST(MmcifMeta, ChemCompHetAndFormul) {
    Structure s = read_meta(R"(loop_
_entity.id
_entity.type
1 polymer
2 water
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.name
_chem_comp.pdbx_synonyms
_chem_comp.formula
_chem_comp.formula_weight
GLY 'peptide linking' GLYCINE ? 'C2 H5 N O2' 75.067
HOH non-polymer water ? 'H2 O' 18.015
PO4 non-polymer 'phosphate ion' 'orthophosphate' 'O4 P -3' 94.971
)");
    ASSERT_EQ(s.components.size(), 3u);
    const Component& po4 = s.components[2];
    EXPECT_EQ(po4.id, "PO4");
    EXPECT_EQ(po4.type, "non-polymer");
    EXPECT_EQ(po4.name, "phosphate ion");
    EXPECT_EQ(po4.synonyms, "orthophosphate");
    EXPECT_EQ(po4.formula, "O4 P 3-");
    EXPECT_EQ(s.components[0].formula, "C2 H5 N O2");
    // The model stores no null, so GLY's `?` synonyms stay as written.
    EXPECT_EQ(s.extra_items.at("_chem_comp").at("GLY").at(0),
              (std::pair<std::string, std::string>{"pdbx_synonyms", "?"}));
    EXPECT_EQ(s.extra_items.at("_chem_comp").at("GLY").at(1),
              (std::pair<std::string, std::string>{"formula_weight", "75.067"}));
    // One polymer chain is component 1, so water is 2.
    EXPECT_EQ(records_of(s, "FORMUL"), (std::vector<std::string>{"FORMUL   2  HOH   *1(H2 O)"}));
}

TEST(MmcifMeta, ChemCompAtomAndBondFillTemplates) {
    Structure s = read_meta(R"(loop_
_chem_comp.id
_chem_comp.type
BEN non-polymer
GLY 'peptide linking'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_ordinal
BEN C1 C 0 1
BEN N1 N 1 2
BEN O1 O ? 3
NEW X1 . -2 1
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
BEN C1 N1 DOUB Y
BEN C1 O1 arom N
BEN N1 O1 trip n
BEN O1 O1 quad .
BEN C1 C1 delo ?
)");
    ASSERT_EQ(s.components.size(), 3u);
    const Component& ben = s.components[0];
    EXPECT_TRUE(ben.has_template);
    ASSERT_EQ(ben.atoms.size(), 3u);
    EXPECT_EQ(ben.atoms[1].name, "N1");
    EXPECT_EQ(ben.atoms[1].element, "N");
    EXPECT_EQ(ben.atoms[1].charge, 1);
    EXPECT_FALSE(ben.atoms[2].charge.has_value());  // `?` is no charge, not 0
    ASSERT_EQ(ben.bonds.size(), 5u);
    EXPECT_EQ(ben.bonds[0].atom1, "C1");
    EXPECT_EQ(ben.bonds[0].atom2, "N1");
    EXPECT_EQ(ben.bonds[0].order, 2);
    EXPECT_TRUE(ben.bonds[0].aromatic);
    // An aromatic bond has no Kekule order of its own.
    EXPECT_EQ(ben.bonds[1].order, 1);
    EXPECT_TRUE(ben.bonds[1].aromatic);
    EXPECT_EQ(ben.bonds[2].order, 3);
    EXPECT_FALSE(ben.bonds[2].aromatic);
    EXPECT_EQ(ben.bonds[3].order, 4);
    EXPECT_EQ(ben.bonds[4].order, 1);
    EXPECT_FALSE(ben.bonds[4].aromatic);
    EXPECT_FALSE(s.components[1].has_template);
    // A template whose component has no _chem_comp row gets a component of its own.
    const Component& extra = s.components[2];
    EXPECT_EQ(extra.id, "NEW");
    EXPECT_TRUE(extra.has_template);
    ASSERT_EQ(extra.atoms.size(), 1u);
    EXPECT_EQ(extra.atoms[0].element, "");
    EXPECT_EQ(extra.atoms[0].charge, -2);
    // Regenerated categories keep no unmodelled items.
    EXPECT_EQ(s.extra_items.count("_chem_comp_atom"), 0u);
    EXPECT_EQ(find_extra(s, "_chem_comp_atom"), nullptr);
    EXPECT_EQ(find_rows(s, "_chem_comp_bond"), nullptr);
}

TEST(MmcifMeta, TemplateWithoutChargeColumnHasUnsetCharges) {
    // wwPDB entries copy _chem_comp_atom from the CCD without a charge column.
    Structure s = read_meta(R"(loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
ALA N N
ALA CA C
)");
    ASSERT_EQ(s.components.size(), 1u);
    ASSERT_EQ(s.components[0].atoms.size(), 2u);
    for (const ComponentAtom& a : s.components[0].atoms) EXPECT_FALSE(a.charge.has_value()) << a.name;
}

TEST(MmcifMeta, SchrodingerTemplates) {
    const Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s")
                            .read_block(0);
    const std::vector<std::tuple<std::string, std::size_t, std::size_t>> expected = {
        {"ALA1", 12, 11}, {"GLY", 7, 6}, {"CYS", 10, 9}, {"SER1", 13, 12}, {"LIG", 7, 6}};
    ASSERT_EQ(s.components.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const Component& c = s.components[i];
        EXPECT_EQ(c.id, std::get<0>(expected[i]));
        EXPECT_TRUE(c.has_template) << c.id;
        ASSERT_EQ(c.atoms.size(), std::get<1>(expected[i])) << c.id;
        ASSERT_EQ(c.bonds.size(), std::get<2>(expected[i])) << c.id;
    }
    const Component& ala = s.components[0];
    EXPECT_EQ(ala.atoms[0].name, "N");
    EXPECT_EQ(ala.atoms[0].charge, 1);
    const Component& lig = s.components[4];
    EXPECT_EQ(lig.atoms[3].name, "O2");
    EXPECT_EQ(lig.atoms[3].element, "O");
    EXPECT_EQ(lig.atoms[3].charge, -1);
    int doubles = 0;
    for (const Component& c : s.components) {
        for (const ComponentBond& b : c.bonds) {
            if (b.order == 2) {
                ++doubles;
                EXPECT_EQ(b.atom2, c.id == "LIG" ? "O1" : "O") << c.id;
            } else {
                EXPECT_EQ(b.order, 1) << c.id << " " << b.atom1 << "-" << b.atom2;
            }
            EXPECT_FALSE(b.aromatic);
        }
    }
    EXPECT_EQ(doubles, 5);
}

TEST(MmcifMeta, HelixAndSheet) {
    Structure s = read_meta(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.pdbx_beg_PDB_ins_code
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_end_PDB_ins_code
_struct_conf.pdbx_PDB_helix_class
_struct_conf.details
_struct_conf.pdbx_PDB_helix_length
HELX_P HELX_P1 H1 ILE A 7 ? PRO A 19 ? 1 '3/10 CONFORMATION RES 17,19' 13
HELX_P HELX_P2 H2 GLU A 23 ? THR A 30 A 5 ? 8
_struct_conf_type.id HELX_P
_struct_sheet.id A
_struct_sheet.number_strands 2
loop_
_struct_sheet_order.sheet_id
_struct_sheet_order.range_id_1
_struct_sheet_order.range_id_2
_struct_sheet_order.sense
A 1 2 anti-parallel
loop_
_struct_sheet_range.sheet_id
_struct_sheet_range.id
_struct_sheet_range.beg_auth_comp_id
_struct_sheet_range.beg_auth_asym_id
_struct_sheet_range.beg_auth_seq_id
_struct_sheet_range.pdbx_beg_PDB_ins_code
_struct_sheet_range.end_auth_comp_id
_struct_sheet_range.end_auth_asym_id
_struct_sheet_range.end_auth_seq_id
_struct_sheet_range.pdbx_end_PDB_ins_code
A 1 ARG A 14 ? LYS A 19 ?
A 2 TYR A 25 ? GLY A 28 ?
loop_
_pdbx_struct_sheet_hbond.sheet_id
_pdbx_struct_sheet_hbond.range_id_1
_pdbx_struct_sheet_hbond.range_id_2
_pdbx_struct_sheet_hbond.range_1_auth_atom_id
_pdbx_struct_sheet_hbond.range_1_auth_comp_id
_pdbx_struct_sheet_hbond.range_1_auth_asym_id
_pdbx_struct_sheet_hbond.range_1_auth_seq_id
_pdbx_struct_sheet_hbond.range_1_PDB_ins_code
_pdbx_struct_sheet_hbond.range_2_auth_atom_id
_pdbx_struct_sheet_hbond.range_2_auth_comp_id
_pdbx_struct_sheet_hbond.range_2_auth_asym_id
_pdbx_struct_sheet_hbond.range_2_auth_seq_id
_pdbx_struct_sheet_hbond.range_2_PDB_ins_code
A 1 2 N TYR A 18 ? O THR A 26 ?
)");
    EXPECT_EQ(records_of(s, "HELIX"),
              (std::vector<std::string>{
                  "HELIX    1  H1 ILE A    7  PRO A   19  13/10 CONFORMATION RES 17,19       13",
                  "HELIX    2  H2 GLU A   23  THR A   30A 5                                   8"}));
    EXPECT_EQ(records_of(s, "SHEET"),
              (std::vector<std::string>{
                  "SHEET    1   A 2 ARG A  14  LYS A  19  0",
                  "SHEET    2   A 2 TYR A  25  GLY A  28 -1  O  THR A  26   N  TYR A  18"}));
}

TEST(MmcifMeta, StructConnPartnersAndElements) {
    Structure s = read_meta(R"(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.pdbx_ptnr1_PDB_ins_code
_struct_conn.ptnr1_label_atom_id
_struct_conn.pdbx_ptnr1_label_alt_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.pdbx_ptnr2_PDB_ins_code
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_ptnr2_label_alt_id
_struct_conn.ptnr2_symmetry
_struct_conn.pdbx_dist_value
_struct_conn.details
disulf1 disulf A CYS 3 ? SG ? 1_555 A CYS 40 ? SG ? 1_555 2.004 ?
metalc1 metalc A GLY 5 ? CA ? 1_555 A HOH 101 ? O ? 1_555 2.15 ?
hydrog1 hydrog A DC 1 ? N3 ? 1_555 B DG 24 ? N1 ? 1_555 ? ?
)");
    ASSERT_EQ(s.connections.size(), 3u);
    const Connection& ss = s.connections[0];
    EXPECT_EQ(ss.type, "disulf");
    EXPECT_EQ(ss.serial, 1);
    EXPECT_EQ(ss.p1.res.chain, "A");
    EXPECT_EQ(ss.p2.res.seq_num, 40);
    EXPECT_EQ(ss.p1.symmetry, "1555");
    ASSERT_TRUE(ss.distance.has_value());
    EXPECT_DOUBLE_EQ(*ss.distance, 2.004);
    // GLY 5 CA is an atom of the block, so its element comes from type_symbol;
    // the DG partner has no atom here, so its element comes from the name laid
    // out in PDB columns (" N1 " -> N).
    const Connection& link = s.connections[1];
    EXPECT_EQ(link.p1.element, "C");
    EXPECT_EQ(link.p2.element, "O");
    EXPECT_EQ(s.connections[2].type, "hydrog");
    EXPECT_EQ(s.connections[2].p2.element, "N");
    // Keyed by identity: type, then residue, atom, alt loc and symmetry of each partner.
    const std::string ss_key = "disulf|A|3||CYS|SG||1555|A|40||CYS|SG||1555";
    EXPECT_EQ(s.extra_items.at("_struct_conn").at(ss_key).at(0),
              (std::pair<std::string, std::string>{"id", "disulf1"}));
    EXPECT_EQ(s.extra_items.at("_struct_conn").at(ss_key).at(1),
              (std::pair<std::string, std::string>{"pdbx_ptnr1_PDB_ins_code", "?"}));
    EXPECT_EQ(s.extra_items.at("_struct_conn").at(ss_key).back(),
              (std::pair<std::string, std::string>{"details", "?"}));
    EXPECT_EQ(records_of(s, "SSBOND"),
              (std::vector<std::string>{
                  "SSBOND   1 CYS A    3    CYS A   40                          1555   1555  2.00"}));
    EXPECT_EQ(records_of(s, "LINK"),
              (std::vector<std::string>{
                  "LINK         CA  GLY A   5                 O   HOH A 101     1555   1555  2.15"}));
}

TEST(MmcifMeta, StructConnLabelOnlyPartnersMapToAuthor) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    ASSERT_EQ(s.connections.size(), 1u);
    EXPECT_EQ(s.connections[0].p1.res.chain, "R");
    EXPECT_EQ(s.connections[0].p1.res.seq_num, 47);
    EXPECT_EQ(s.connections[0].p2.res.seq_num, 60);
    EXPECT_EQ(s.connections[0].p1.element, "S");
}

TEST(MmcifMeta, CisPepAndSite) {
    Structure s = read_meta(R"(_struct_mon_prot_cis.pdbx_id 1
_struct_mon_prot_cis.auth_comp_id LYS
_struct_mon_prot_cis.auth_seq_id 162
_struct_mon_prot_cis.auth_asym_id A
_struct_mon_prot_cis.pdbx_PDB_ins_code ?
_struct_mon_prot_cis.pdbx_auth_comp_id_2 ASN
_struct_mon_prot_cis.pdbx_auth_seq_id_2 163
_struct_mon_prot_cis.pdbx_auth_asym_id_2 A
_struct_mon_prot_cis.pdbx_PDB_ins_code_2 ?
_struct_mon_prot_cis.pdbx_PDB_model_num 1
_struct_mon_prot_cis.pdbx_omega_angle -10.12
_struct_site.id AC1
_struct_site.pdbx_evidence_code Software
_struct_site.details 'BINDING SITE FOR RESIDUE PO4 A 165'
loop_
_struct_site_gen.id
_struct_site_gen.site_id
_struct_site_gen.auth_comp_id
_struct_site_gen.auth_asym_id
_struct_site_gen.auth_seq_id
_struct_site_gen.pdbx_auth_ins_code
_struct_site_gen.symmetry
1 AC1 ARG A 14 ? 4_545
2 AC1 HOH A 296 ? 1_555
)");
    // A single-model entry writes model 0, as wwPDB does.
    EXPECT_EQ(records_of(s, "CISPEP"),
              (std::vector<std::string>{"CISPEP   1 LYS A  162    ASN A  163          0       -10.12"}));
    ASSERT_EQ(s.sites.size(), 1u);
    EXPECT_EQ(s.sites[0].evidence, "Software");
    EXPECT_EQ(s.sites[0].description, "BINDING SITE FOR RESIDUE PO4 A 165");
    EXPECT_EQ(records_of(s, "SITE"),
              (std::vector<std::string>{"SITE     1 AC1  2 ARG A  14  HOH A 296"}));
}

TEST(MmcifMeta, AssembliesAndOperators) {
    Structure s = read_meta(R"(loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
_pdbx_struct_assembly.method_details
_pdbx_struct_assembly.oligomeric_details
1 author_and_software_defined_assembly PISA monomeric
2 'icosahedral asymmetric unit' ? monomeric
3 author_defined_assembly ? dimeric
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1 A,B
2 1 A
3 '(1-2)' A
_pdbx_struct_assembly_prop.biol_id 1
_pdbx_struct_assembly_prop.type 'ABSA (A^2)'
_pdbx_struct_assembly_prop.value 1230
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 'identity operation' 1 0 0 0 0 1 0 0 0 0 1 0
2 'crystal symmetry operation' -1 0 0 10 0 -1 0 0 0 0 1 0
)");
    // Sub-assemblies of icosahedral entries have no REMARK 350 form.
    ASSERT_EQ(s.assemblies.size(), 2u);
    const Assembly& a = s.assemblies[0];
    EXPECT_EQ(a.id, "1");
    EXPECT_EQ(a.author_unit, "monomeric");
    EXPECT_EQ(a.software_unit, "monomeric");
    EXPECT_EQ(a.software, "PISA");
    // Label subchains A (GLY) and B (water) both belong to author chain A.
    ASSERT_EQ(a.gens.size(), 1u);
    EXPECT_EQ(a.gens[0].chains, (std::vector<std::string>{"A"}));
    EXPECT_EQ(a.gens[0].oper_ids, (std::vector<int>{1}));
    ASSERT_EQ(a.properties.size(), 1u);
    EXPECT_DOUBLE_EQ(a.properties[0].second, 1230.0);
    EXPECT_EQ(s.assemblies[1].author_unit, "dimeric");
    const std::vector<std::string> remarks = records_of(s, "REMARK");
    EXPECT_NE(std::find(remarks.begin(), remarks.end(),
                        "REMARK 350 AUTHOR DETERMINED BIOLOGICAL UNIT: MONOMERIC"),
              remarks.end());
    EXPECT_TRUE(s.assemblies[1].software_unit.empty());
    EXPECT_EQ(s.assemblies[1].gens[0].oper_ids, (std::vector<int>{1, 2}));
    ASSERT_EQ(s.operators.size(), 2u);
    EXPECT_EQ(s.operators[1].id, 2);
    EXPECT_DOUBLE_EQ(s.operators[1].op.t[0], 10.0);
    EXPECT_EQ(s.operators[1].type, "crystal symmetry operation");
    // The sub-assembly and its generator row are kept whole for the writer.
    const RawCategory* sub = find_rows(s, "_pdbx_struct_assembly");
    ASSERT_NE(sub, nullptr);
    EXPECT_EQ(sub->rows, (std::vector<std::vector<std::string>>{
                             {"2", "icosahedral asymmetric unit", "?", "monomeric"}}));
    const RawCategory* sub_gen = find_rows(s, "_pdbx_struct_assembly_gen");
    ASSERT_NE(sub_gen, nullptr);
    EXPECT_EQ(sub_gen->rows, (std::vector<std::vector<std::string>>{{"2", "1", "A"}}));
}

TEST(MmcifMeta, UnrepresentableOwnedRowsKeptWhole) {
    Structure s = read_meta(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.details
_struct_conf.beg_label_comp_id
HELX_P HELX_P1 ILE A 7 PRO A 19 ? ILE
TURN_P TURN_P1 GLY A 20 ALA A 23 'type I turn' GLY
loop_
_struct_conf_type.id
_struct_conf_type.criteria
HELX_P DSSP
TURN_P DSSP
loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
1 Y 1 A LEU 164
2 N 1 A HOH 500
)");
    ASSERT_EQ(s.helices.size(), 1u);
    const RawCategory* conf = find_rows(s, "_struct_conf");
    ASSERT_NE(conf, nullptr);
    EXPECT_EQ(conf->rows, (std::vector<std::vector<std::string>>{
                              {"TURN_P", "TURN_P1", "GLY", "A", "20", "ALA", "A", "23", "type I turn",
                               "GLY"}}));
    // The helix row keeps its unmodelled item; the skipped row files none.
    EXPECT_EQ(s.extra_items.at("_struct_conf").count("A|7||ILE|A|19||PRO"), 1u);
    EXPECT_EQ(s.extra_items.at("_struct_conf").count("A|20||GLY|A|23||ALA"), 0u);
    EXPECT_EQ(s.extra_items.at("_struct_conf").size(), 1u);
    const RawCategory* type = find_rows(s, "_struct_conf_type");
    ASSERT_NE(type, nullptr);
    EXPECT_EQ(type->rows, (std::vector<std::vector<std::string>>{{"TURN_P", "DSSP"}}));
    ASSERT_EQ(s.missing_residues.size(), 1u);
    const RawCategory* unobs = find_rows(s, "_pdbx_unobs_or_zero_occ_residues");
    ASSERT_NE(unobs, nullptr);
    EXPECT_EQ(unobs->rows,
              (std::vector<std::vector<std::string>>{{"2", "N", "1", "A", "HOH", "500"}}));
    // Neither row is in the PDB view.
    EXPECT_EQ(records_of(s, "HELIX").size(), 1u);
    EXPECT_EQ(s.extra_rows.size(), 3u);
}

TEST(MmcifMeta, IcosahedralAssembliesKeptWhole) {
    // 2BUK: REMARK 350 lists only the complete assembly; the sub-assemblies
    // and the non-numeric operators survive in extra_rows with raw values.
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("2buk.cif.gz")), "2buk").read_block(0);
    ASSERT_EQ(s.assemblies.size(), 1u);
    EXPECT_EQ(s.assemblies[0].id, "1");
    const RawCategory* assembly = find_rows(s, "_pdbx_struct_assembly");
    ASSERT_NE(assembly, nullptr);
    EXPECT_EQ(column(*assembly, "id"), (std::vector<std::string>{"2", "3", "4", "5", "6"}));
    EXPECT_EQ(column(*assembly, "details")[4], "crystal asymmetric unit, crystal frame");
    EXPECT_EQ(column(*assembly, "oligomeric_count")[2], "6");
    const RawCategory* gen = find_rows(s, "_pdbx_struct_assembly_gen");
    ASSERT_NE(gen, nullptr);
    EXPECT_EQ(column(*gen, "oper_expression"),
              (std::vector<std::string>{"1", "(1-5)", "(1,2,6,10,23,24)", "P", "(X0)(1-60)"}));
    const RawCategory* opers = find_rows(s, "_pdbx_struct_oper_list");
    ASSERT_NE(opers, nullptr);
    EXPECT_EQ(column(*opers, "id"), (std::vector<std::string>{"P", "X0"}));
    EXPECT_EQ(column(*opers, "matrix[1][1]"), (std::vector<std::string>{"-0.46431533", "1.00000000"}));
    EXPECT_EQ(column(*opers, "vector[2]")[0], "43.44080");
    EXPECT_EQ(column(*opers, "symmetry_operation")[1], "x,y,z");
    for (const char* id : {"2", "3", "4", "5", "6"}) {
        EXPECT_EQ(s.extra_items.at("_pdbx_struct_assembly").count(id), 0u) << id;
    }
    EXPECT_EQ(s.extra_items.at("_pdbx_struct_oper_list").count("P"), 0u);
    EXPECT_EQ(s.extra_items.at("_pdbx_struct_oper_list").count("X0"), 0u);
}

TEST(MmcifMeta, MissingResiduesAndAtoms) {
    Structure s = read_meta(R"(loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.PDB_model_num
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
_pdbx_unobs_or_zero_occ_residues.PDB_ins_code
1 1 Y 1 A LEU 164 ?
2 1 N 1 A HOH 500 ?
loop_
_pdbx_unobs_or_zero_occ_atoms.id
_pdbx_unobs_or_zero_occ_atoms.PDB_model_num
_pdbx_unobs_or_zero_occ_atoms.polymer_flag
_pdbx_unobs_or_zero_occ_atoms.occupancy_flag
_pdbx_unobs_or_zero_occ_atoms.auth_asym_id
_pdbx_unobs_or_zero_occ_atoms.auth_comp_id
_pdbx_unobs_or_zero_occ_atoms.auth_seq_id
_pdbx_unobs_or_zero_occ_atoms.PDB_ins_code
_pdbx_unobs_or_zero_occ_atoms.auth_atom_id
1 1 Y 1 A ASP 9 ? OD2
2 1 Y 1 A LYS 30 ? CD
3 1 Y 1 A LYS 30 ? CE
4 1 Y 0 A LYS 31 ? NZ
)");
    ASSERT_EQ(s.missing_residues.size(), 1u);
    EXPECT_EQ(s.missing_residues[0].model, 0);
    EXPECT_EQ(s.missing_residues[0].res.name, "LEU");
    ASSERT_EQ(s.missing_atoms.size(), 2u);
    EXPECT_EQ(s.missing_atoms[1].atoms, (std::vector<std::string>{"CD", "CE"}));
}

// --- every value of an owned row lands in the model, extra_items or extra_rows ---

using Items = std::vector<std::pair<std::string, std::string>>;
using Rows = std::vector<std::vector<std::string>>;

TEST(MmcifMeta, KeptAssemblyTextsNotHeldGoToExtraItems) {
    // 2BUK assembly 1 is neither author- nor software-defined, so Assembly
    // holds none of its texts; they stay for the writer.
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("2buk.cif.gz")), "2buk").read_block(0);
    EXPECT_EQ(s.extra_items.at("_pdbx_struct_assembly").at("1"),
              (Items{{"details", "complete icosahedral assembly"},
                     {"method_details", "?"},
                     {"oligomeric_details", "60-MERIC"},
                     {"oligomeric_count", "60"}}));
    // An author-defined assembly holds its oligomeric text but not details.
    const Structure a = read_meta("_pdbx_struct_assembly.id 1\n"
                                  "_pdbx_struct_assembly.details author_defined_assembly\n"
                                  "_pdbx_struct_assembly.method_details PISA\n"
                                  "_pdbx_struct_assembly.oligomeric_details dimeric\n");
    ASSERT_EQ(a.assemblies.size(), 1u);
    EXPECT_EQ(a.assemblies[0].author_unit, "dimeric");
    EXPECT_EQ(a.extra_items.at("_pdbx_struct_assembly").at("1"),
              (Items{{"details", "author_defined_assembly"}, {"method_details", "PISA"}}));
}

TEST(MmcifMeta, NonPolymerEntityValuesGoToExtraItems) {
    Structure s = read_meta(R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
_entity.pdbx_fragment
_entity.pdbx_ec
_entity.details
1 polymer Lysozyme ? ? ?
2 non-polymer 'PHOSPHATE ION' 'residues 1-2' 1.2.3.4 'bound ion'
)");
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_TRUE(s.entities[1].compnd.empty());
    EXPECT_EQ(s.extra_items.at("_entity").at("2"),
              (Items{{"pdbx_fragment", "residues 1-2"}, {"pdbx_ec", "1.2.3.4"}, {"details", "bound ion"}}));
    // The polymer row holds no null, so its `?` markers stay as written.
    EXPECT_EQ(s.extra_items.at("_entity").at("1"),
              (Items{{"pdbx_fragment", "?"}, {"pdbx_ec", "?"}, {"details", "?"}}));
}

TEST(MmcifMeta, NullMarkersOfUnheldItemsGoToExtraItems) {
    // `.` and `?` are distinct markers, and the model stores neither.
    Structure s = read_meta(R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
_entity.pdbx_fragment
_entity.pdbx_ec
1 polymer . . Lysozyme
2 non-polymer 'PHOSPHATE ION' . ?
)");
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_EQ(s.entities[0].description, "");
    EXPECT_EQ(s.extra_items.at("_entity").at("1"),
              (Items{{"pdbx_description", "."}, {"pdbx_fragment", "."}}));
    EXPECT_EQ(s.extra_items.at("_entity").at("2"), (Items{{"pdbx_fragment", "."}, {"pdbx_ec", "?"}}));
}

TEST(MmcifMeta, UnreferencedStructRefKeptWhole) {
    Structure s = read_meta(R"(loop_
_struct_ref.id
_struct_ref.db_name
_struct_ref.db_code
_struct_ref.pdbx_db_accession
_struct_ref.entity_id
1 UNP LYS_BPT4 P00720 1
2 UNP OTHER_X Q99999 2
_struct_ref_seq.align_id 1
_struct_ref_seq.ref_id 1
_struct_ref_seq.pdbx_PDB_id_code 3HTB
_struct_ref_seq.pdbx_strand_id A
_struct_ref_seq.pdbx_auth_seq_align_beg 1
_struct_ref_seq.pdbx_auth_seq_align_end 164
)");
    ASSERT_EQ(s.dbrefs.size(), 1u);
    EXPECT_EQ(s.dbrefs[0].db_id_code, "LYS_BPT4");
    const RawCategory* ref = find_rows(s, "_struct_ref");
    ASSERT_NE(ref, nullptr);
    EXPECT_EQ(ref->rows, (Rows{{"2", "UNP", "OTHER_X", "Q99999", "2"}}));
    EXPECT_EQ(s.extra_items.at("_struct_ref").count("2"), 0u);
    EXPECT_EQ(s.extra_items.at("_struct_ref").at("1"), (Items{{"entity_id", "1"}}));
    // DbRef does not hold the link to its _struct_ref row.
    EXPECT_EQ(s.extra_items.at("_struct_ref_seq").at("A|1||164|"), (Items{{"align_id", "1"}, {"ref_id", "1"}}));
}

TEST(MmcifMeta, LaterSourceRowsOfAnEntityKeptWhole) {
    Structure s = read_meta(R"(_entity.id 1
_entity.type polymer
_entity.src_method man
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_src_id
_entity_src_gen.pdbx_beg_seq_num
_entity_src_gen.pdbx_gene_src_scientific_name
_entity_src_gen.pdbx_gene_src_gene
1 1 1 'Homo sapiens' ABC
1 2 50 'Mus musculus' XYZ
)");
    ASSERT_EQ(s.entities.size(), 1u);
    const Entity& e = s.entities[0];
    EXPECT_EQ(e.source, (std::vector<SpecToken>{{"ORGANISM_SCIENTIFIC", "Homo sapiens"}, {"GENE", "ABC"}}));
    EXPECT_EQ(e.source_category, "_entity_src_gen");
    EXPECT_EQ(e.source_id, "1");
    const RawCategory* gen = find_rows(s, "_entity_src_gen");
    ASSERT_NE(gen, nullptr);
    // Items of a kept-whole row are in writer order: modelled items first.
    EXPECT_EQ(gen->items, (std::vector<std::string>{"entity_id", "pdbx_src_id", "pdbx_gene_src_scientific_name",
                                                    "pdbx_gene_src_gene", "pdbx_beg_seq_num"}));
    EXPECT_EQ(gen->rows, (Rows{{"1", "2", "Mus musculus", "XYZ", "50"}}));
    EXPECT_EQ(s.extra_items.at("_entity_src_gen").at("1|1"), (Items{{"pdbx_beg_seq_num", "1"}}));
    EXPECT_EQ(s.extra_items.at("_entity_src_gen").count("1|2"), 0u);
    const std::vector<std::string> source = records_of(s, "SOURCE");
    ASSERT_EQ(source.size(), 3u);
    EXPECT_EQ(source[1], "SOURCE   2 ORGANISM_SCIENTIFIC: HOMO SAPIENS;");
    EXPECT_EQ(source[2], "SOURCE   3 GENE: ABC");
}

TEST(MmcifMeta, OrphanAndRepeatedEntityPolyRowsKeptWhole) {
    Structure s = read_meta(R"(_entity.id 1
_entity.type polymer
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
9 'polypeptide(L)' Z
1 'polypeptide(D)' B
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
9 1 ALA
9 2 SER
)");
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].polymer_type, "polypeptide(L)");
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A"}));
    const RawCategory* poly = find_rows(s, "_entity_poly");
    ASSERT_NE(poly, nullptr);
    EXPECT_EQ(poly->rows, (Rows{{"9", "polypeptide(L)", "Z"}, {"1", "polypeptide(D)", "B"}}));
    const RawCategory* seq = find_rows(s, "_entity_poly_seq");
    ASSERT_NE(seq, nullptr);
    EXPECT_EQ(seq->rows, (Rows{{"9", "1", "ALA"}, {"9", "2", "SER"}}));
}

TEST(MmcifMeta, UnmatchedSheetOrderAndHbondRowsKeptWhole) {
    Structure s = read_meta(R"(_struct_sheet.id A
_struct_sheet.number_strands 2
loop_
_struct_sheet_order.sheet_id
_struct_sheet_order.range_id_1
_struct_sheet_order.range_id_2
_struct_sheet_order.sense
A 1 2 anti-parallel
A 2 3 parallel
loop_
_struct_sheet_range.sheet_id
_struct_sheet_range.id
_struct_sheet_range.beg_auth_comp_id
_struct_sheet_range.beg_auth_asym_id
_struct_sheet_range.beg_auth_seq_id
_struct_sheet_range.end_auth_comp_id
_struct_sheet_range.end_auth_asym_id
_struct_sheet_range.end_auth_seq_id
A 1 ARG A 14 LYS A 19
A 2 TYR A 25 GLY A 28
loop_
_pdbx_struct_sheet_hbond.sheet_id
_pdbx_struct_sheet_hbond.range_id_1
_pdbx_struct_sheet_hbond.range_id_2
_pdbx_struct_sheet_hbond.range_1_auth_atom_id
_pdbx_struct_sheet_hbond.range_1_auth_comp_id
_pdbx_struct_sheet_hbond.range_1_auth_asym_id
_pdbx_struct_sheet_hbond.range_1_auth_seq_id
_pdbx_struct_sheet_hbond.range_2_auth_atom_id
_pdbx_struct_sheet_hbond.range_2_auth_comp_id
_pdbx_struct_sheet_hbond.range_2_auth_asym_id
_pdbx_struct_sheet_hbond.range_2_auth_seq_id
A 1 2 N TYR A 18 O THR A 26
A 2 3 O GLY A 28 N VAL A 40
)");
    ASSERT_EQ(s.sheets.size(), 1u);
    ASSERT_EQ(s.sheets[0].strands.size(), 2u);
    EXPECT_EQ(s.sheets[0].strands[1].sense, -1);
    const RawCategory* order = find_rows(s, "_struct_sheet_order");
    ASSERT_NE(order, nullptr);
    EXPECT_EQ(order->rows, (Rows{{"A", "2", "3", "parallel"}}));
    const RawCategory* hbond = find_rows(s, "_pdbx_struct_sheet_hbond");
    ASSERT_NE(hbond, nullptr);
    EXPECT_EQ(hbond->rows, (Rows{{"A", "2", "3", "O", "GLY", "A", "28", "N", "VAL", "A", "40"}}));
}

TEST(MmcifMeta, SchemeValuesTheModelDoesNotDetermineGoToExtraItems) {
    // The model determines a scheme row's entity and, for an observed
    // residue, its author fields; ndb_seq_num and hetero it does not hold.
    Structure s = read_meta(R"(_entity.id 1
_entity.type polymer
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
1 2 ALA
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.ndb_seq_num
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.auth_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.auth_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
_pdbx_poly_seq_scheme.pdb_ins_code
_pdbx_poly_seq_scheme.hetero
A 1 1 GLY 1 5 5 GLY GLY A . n
A 1 2 ALA 2 6 ? ? ? A . n
Z 1 1 GLY 1 1 1 GLY GLY Z . n
loop_
_exptl.entry_id
_exptl.method
X 'X-RAY DIFFRACTION'
X ?
)");
    EXPECT_EQ(s.extra_items.at("_pdbx_poly_seq_scheme").at("A|1|GLY"),
              (Items{{"ndb_seq_num", "1"}, {"pdb_ins_code", "."}, {"hetero", "n"}}));
    // ALA 2 is not observed: its numbering and strand come from the file only.
    EXPECT_EQ(s.extra_items.at("_pdbx_poly_seq_scheme").at("A|2|ALA"),
              (Items{{"ndb_seq_num", "2"},
                     {"pdb_seq_num", "6"},
                     {"auth_seq_num", "?"},
                     {"pdb_mon_id", "?"},
                     {"auth_mon_id", "?"},
                     {"pdb_strand_id", "A"},
                     {"pdb_ins_code", "."},
                     {"hetero", "n"}}));
    // Subchain Z belongs to no entity, so the writer would not produce the row.
    const RawCategory* scheme = find_rows(s, "_pdbx_poly_seq_scheme");
    ASSERT_NE(scheme, nullptr);
    EXPECT_EQ(scheme->rows, (Rows{{"Z", "1", "1", "GLY", "1", "1", "1", "GLY", "GLY", "Z", ".", "n"}}));
    // An _exptl row without a method is not one of Metadata::methods.
    EXPECT_EQ(s.meta.methods, (std::vector<std::string>{"X-RAY DIFFRACTION"}));
    const RawCategory* exptl = find_rows(s, "_exptl");
    ASSERT_NE(exptl, nullptr);
    EXPECT_EQ(exptl->rows, (Rows{{"X", "?"}}));
}

// --- fixtures -----------------------------------------------------------------

std::vector<PdbRecord> oechem_pairs(const std::string& path) {
    OEChem::oemolistream ifs(path);
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    std::vector<PdbRecord> out;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out.push_back({p->GetTag(), p->GetValue()});
    return out;
}

/// Mapped records only: the mmCIF carriers cover the mapped families, while
/// REVDAT, JRNL and most REMARKs have no carrier outside _oeio_pdb_record.
std::string mapped_text(const std::vector<PdbRecord>& records) {
    std::string text;
    for (const PdbRecord& r : records) {
        if (is_mapped_record(r)) text += join_line(r) + "\n";
    }
    return text;
}

::testing::AssertionResult header_matches(const std::string& id) {
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path(id + ".cif.gz")), id).read_block(0);
    const std::vector<PdbRecord> expected =
        repair_oechem_compnd(oechem_pairs(oeio::test::fixture_path(id + ".pdb.gz")));
    return oeio::test::pdb_logically_equal(mapped_text(expected), mapped_text(to_pdb_records(s)));
}

TEST(MmcifMeta, RowsAreKeyedByTheWriterKeyAndDifferingRawKeysFiled) {
    // Row ids the model does not store are regenerated by the writer; the
    // reader files a row's extra items under that key and keeps any raw key
    // value the writer would not reproduce.
    Structure s = read_meta(R"(_exptl.entry_id X
_exptl.method 'X-RAY DIFFRACTION'
loop_
_audit_author.name
_audit_author.pdbx_ordinal
'Doe, J.' 1
'Roe, R.' 5
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
SS1     disulf A GLY 5 CA A GLY 5 N
disulf2 disulf A GLY 5 N  A GLY 5 CA
loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
1 author_defined_assembly
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1       A,B
1 '(1,2)' B,A
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
1 'identity operation'
2 'crystal symmetry operation'
)");
    // No _entry: the writer's entry id is empty, so the raw one is filed.
    EXPECT_EQ(s.extra_items.at("_exptl").at("|X-RAY DIFFRACTION"), (Items{{"entry_id", "X"}}));
    // Position-numbered rows are filed under their element's identity, each
    // with its raw id, also where that is the positional one.
    EXPECT_EQ(s.extra_items.at("_audit_author").at("Doe, J."), (Items{{"pdbx_ordinal", "1"}}));
    EXPECT_EQ(s.extra_items.at("_audit_author").at("Roe, R."), (Items{{"pdbx_ordinal", "5"}}));
    EXPECT_EQ(s.extra_items.at("_struct_conn").at("disulf|A|5||GLY|CA|||A|5||GLY|N||"),
              (Items{{"id", "SS1"}}));
    EXPECT_EQ(s.extra_items.at("_struct_conn").at("disulf|A|5||GLY|N|||A|5||GLY|CA||"),
              (Items{{"id", "disulf2"}}));
    EXPECT_EQ(s.extra_items.at("_struct_conn").size(), 2u);
    // Generator keys: the author chain A expands back to subchains A,B.
    EXPECT_EQ(s.extra_items.count("_pdbx_struct_assembly_gen"), 1u);
    EXPECT_EQ(s.extra_items.at("_pdbx_struct_assembly_gen").count("1|1|A,B"), 0u);
    EXPECT_EQ(s.extra_items.at("_pdbx_struct_assembly_gen").at("1|(1,2)|A,B"),
              (Items{{"asym_id_list", "B,A"}}));
}

TEST(MmcifMeta, FormulaHeldOnlyWhenTheWriterInvertsItExactly) {
    Structure s = read_meta(R"(loop_
_chem_comp.id
_chem_comp.type
_chem_comp.formula
PO4 non-polymer 'O4 P -3'
CL  non-polymer 'Cl -1'
ZN  non-polymer 'Zn +2'
)");
    ASSERT_EQ(s.components.size(), 3u);
    EXPECT_EQ(s.components[1].formula, "CL 1-");
    EXPECT_EQ(s.extra_items.count("_chem_comp") ? s.extra_items.at("_chem_comp").count("PO4") : 0u, 0u);
    EXPECT_EQ(s.extra_items.at("_chem_comp").count("CL"), 0u);
    EXPECT_EQ(s.extra_items.at("_chem_comp").at("ZN"), (Items{{"formula", "Zn +2"}}));
}

TEST(MmcifMeta, FixtureHeadersMatchOEChemPdb) {
    for (const char* id : {"1crn", "3htb", "1bna", "1aho", "2buk", "1l2y"}) {
        // compare to_pdb_records(read_block(0)) with OEGetPDBDataPairs of the .pdb.gz
        SCOPED_TRACE(id);
        EXPECT_TRUE(header_matches(id));  // helper defined in this file
    }
}

TEST(MmcifRead, QuotedQuestionMarkIsNotNull) {
    // A quoted '?' or '.' is the one-character string; only the bare token
    // is a null marker, in the model and in the raw values alike.
    Structure s = read_meta(R"(_struct.entry_id 1ABC
_struct.title '?'
_struct_keywords.entry_id 1ABC
_struct_keywords.pdbx_keywords ?
_struct_keywords.text "."
loop_
_t.id
_t.v
1 ?
2 '?'
3 .
4 '.'
5 "'?'"
6
;?
;
)");
    EXPECT_EQ(s.meta.title, "?");
    EXPECT_EQ(s.meta.keywords, ".");
    EXPECT_EQ(s.meta.classification, "");
    const RawCategory* t = find_extra(s, "_t");
    ASSERT_NE(t, nullptr);
    const std::vector<std::string> v = column(*t, "v");
    ASSERT_EQ(v.size(), 6u);
    EXPECT_EQ(v[0], "?");
    EXPECT_EQ(v[2], ".");
    // Every literal differs from both nulls and from every other literal.
    EXPECT_EQ(std::set<std::string>(v.begin(), v.end()).size(), 5u) << ::testing::PrintToString(v);
    EXPECT_NE(v[1], "?");
    EXPECT_NE(v[3], ".");
    EXPECT_EQ(v[1], v[5]);  // a text field holding "?" is the same string
}

TEST(MmcifMeta, NonpolyComponentsFromEitherCategory) {
    const std::string scheme_head =
        "loop_\n_pdbx_nonpoly_scheme.asym_id\n_pdbx_nonpoly_scheme.entity_id\n_pdbx_nonpoly_scheme.mon_id\n";
    using Map = std::map<std::string, std::string>;
    // `_pdbx_entity_nonpoly` first; the scheme only for entities it lacks.
    const std::string both = "data_t\nloop_\n_pdbx_entity_nonpoly.entity_id\n_pdbx_entity_nonpoly.name\n"
                             "_pdbx_entity_nonpoly.comp_id\n2 HEME HEM\n3 'SULFATE ION' SO4\n" +
                             scheme_head + "C 2 XXX\nD 4 ZN\n";
    EXPECT_EQ(ParsedMetadata(both).nonpoly_components(), (Map{{"HEM", "2"}, {"SO4", "3"}, {"ZN", "4"}}));
    const std::string scheme_only = "data_t\n" + scheme_head + "B 2 HEM\nC 2 HEM\nD 5 HOH\n";
    EXPECT_EQ(ParsedMetadata(scheme_only).nonpoly_components(), (Map{{"HEM", "2"}, {"HOH", "5"}}));
    // GOL under two entities, entity 4 under two components: all left out.
    const std::string ambiguous = "data_t\n" + scheme_head + "B 2 GOL\nC 3 GOL\nD 4 EDO\nE 4 PEG\nF 6 MG\n";
    EXPECT_EQ(ParsedMetadata(ambiguous).nonpoly_components(), (Map{{"MG", "6"}}));
}

TEST(MmcifMeta, EntityAtomChainsByEntity) {
    using Map = std::map<std::string, std::vector<std::string>>;
    const std::string text = "data_t\nloop_\n_oeio_entity_atom_chains.entity_id\n"
                             "_oeio_entity_atom_chains.auth_asym_ids\n1 A,C\n2 ?\n";
    EXPECT_EQ(ParsedMetadata(text).entity_atom_chains(), (Map{{"1", {"A", "C"}}, {"2", {}}}));
    EXPECT_EQ(ParsedMetadata("data_t\n_entry.id x\n").entity_atom_chains(), Map{});
}

/// Rows the accessor skips: a null or empty label_comp_id, a null or empty
/// auth_comp_id, and a repeated label_comp_id (the first row wins). Identity
/// rows are kept: they tell a block with the category from one without.
TEST(MmcifMeta, SeqresNamesByLabelId) {
    const std::string text =
        "data_t\nloop_\n_oeio_seqres_names.label_comp_id\n_oeio_seqres_names.auth_comp_id\n"
        "ALA1 ALA\nGLY GLY\nSER1 ?\n? CYS\n'' CYS\nTRP ''\nALA1 VAL\nHIS HIE\n";
    EXPECT_EQ(ParsedMetadata(text).seqres_names(),
              (std::map<std::string, std::string>{{"ALA1", "ALA"}, {"GLY", "GLY"}, {"HIS", "HIE"}}));
    EXPECT_TRUE(ParsedMetadata("data_t\n_entry.id x\n").seqres_names().empty());
}

TEST(MmcifMeta, ConnIdsMatchConnIdForInterleavedTypes) {
    const char* const types[] = {"covale", "disulf", "covale", "metalc", "disulf", "covale", "hydrog"};
    std::vector<Connection> connections(7);
    for (std::size_t i = 0; i < connections.size(); ++i) connections[i].type = types[i];
    const std::vector<std::string> ids = conn_ids(connections);
    ASSERT_EQ(ids.size(), connections.size());
    for (std::size_t i = 0; i < connections.size(); ++i) EXPECT_EQ(ids[i], conn_id(connections, i)) << i;
    EXPECT_EQ(ids, (std::vector<std::string>{"covale1", "disulf1", "covale2", "metalc1", "disulf2",
                                             "covale3", "hydrog1"}));
    EXPECT_TRUE(conn_ids({}).empty());
}

}  // namespace
