#include <gtest/gtest.h>

#include <sstream>
#include <vector>

#include "oeio/exceptions.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "support/fixtures.h"

namespace {
using namespace oeio::structure;

const std::string MINIMAL = std::string("data_min\n") + oeio::test::MINIMAL_ATOMS;

TEST(MmcifRead, MinimalBlock) {
    MmcifDocument doc(MINIMAL, "mem");
    ASSERT_EQ(doc.kind(), DocumentKind::MMCIF);
    ASSERT_EQ(doc.num_blocks(), 1u);
    Structure s = doc.read_block(0);
    ASSERT_EQ(s.models.size(), 1u);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const auto& res = s.models[0].chains[0].residues;
    ASSERT_EQ(res.size(), 2u);
    EXPECT_EQ(res[0].name, "GLY");
    EXPECT_EQ(res[0].seq_num, 5);
    EXPECT_EQ(res[0].label_seq_id, 1);
    EXPECT_FALSE(res[0].het);
    EXPECT_TRUE(res[1].het);
    EXPECT_DOUBLE_EQ(res[1].atoms[0].occupancy, 0.5);
    EXPECT_FALSE(res[0].atoms[0].charge.has_value());
    EXPECT_EQ(res[0].segment, 1);
    EXPECT_EQ(res[1].segment, 2);  // after the last atom of polymer subchain A
}

TEST(MmcifRead, SegmentByLabelAsymWhenAnyResidueIsAtom) {
    // Without _entity, subchain A is a polymer because one of its residues
    // is ATOM, so its HETATM cap stays in its segment and ends it.
    const std::string text = R"(data_cap
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM   1 N N  GLY A 1 0.000 0.000 0.000 1 A
ATOM   2 C CA GLY A 1 1.458 0.000 0.000 1 A
HETATM 3 N N  NME A 2 3.300 1.600 0.000 2 A
HETATM 4 C C  NME A 2 4.000 2.900 0.000 2 A
HETATM 5 O O  HOH B . 9.000 9.000 9.000 101 A
)";
    const Structure s = MmcifDocument(text, "cap").read_block(0);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const auto& res = s.models[0].chains[0].residues;
    ASSERT_EQ(res.size(), 3u);
    EXPECT_EQ(res[0].segment, 1);
    EXPECT_EQ(res[1].segment, 1);
    EXPECT_EQ(res[2].segment, 2);
}

TEST(MmcifRead, SegmentsOfABlockWithEntitiesFollowTheEntityTypes) {
    // With _entity, a subchain is a polymer when one of its residues has a
    // polymer entity; residues without a typed entity take their subchain's
    // type and never make it a polymer by being ATOM. So subchain B (an ATOM
    // ligand and a HETATM, no entity) does not end a segment, while the NME
    // cap of polymer subchain D stays in it and ends it.
    const std::string text = R"(data_seg
loop_
_entity.id
_entity.type
1 polymer
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
ATOM   1 N N  GLY A 1 1 0.000 0.000 0.000 1 A
ATOM   2 C C1 UNL B . . 2.000 0.000 0.000 2 A
HETATM 3 C C1 NME B . . 3.000 0.000 0.000 3 A
HETATM 4 O O  HOH C . . 9.000 9.000 9.000 101 A
ATOM   5 N N  GLY D 1 1 0.000 5.000 0.000 1 B
HETATM 6 N N  NME D . . 1.000 5.000 0.000 2 B
HETATM 7 O O  HOH E . . 9.000 5.000 9.000 101 B
)";
    const Structure s = MmcifDocument(text, "seg").read_block(0);
    std::vector<int> segments;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) segments.push_back(r.segment);
    }
    EXPECT_EQ(segments, (std::vector<int>{1, 2, 2, 2, 2, 2, 3}));
    // The writer derives the same segments, so it lists none.
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(out.str().find("_oeio_segment"), std::string::npos) << out.str();
}

TEST(MmcifRead, OeioBondFillsModelBondsAndSkipsUnknownAtoms) {
    const std::string text = MINIMAL + R"(loop_
_oeio_bond.model_num
_oeio_bond.atom_id_1
_oeio_bond.atom_id_2
_oeio_bond.value_order
_oeio_bond.pdbx_aromatic_flag
1 1 2 sing N
1 2 99 doub N
2 1 2 doub N
1 2 3 trip Y
1 3 1 quad n
)";
    const Structure s = MmcifDocument(text, "mem").read_block(0);
    const std::vector<Bond>& bonds = s.models[0].bonds;
    ASSERT_EQ(bonds.size(), 3u);  // atom 99 and model 2 do not exist
    EXPECT_EQ(bonds[0].a.atom, 0u);
    EXPECT_EQ(bonds[0].b.atom, 1u);
    EXPECT_EQ(bonds[0].order, 1);
    EXPECT_FALSE(bonds[0].aromatic);
    EXPECT_EQ(bonds[1].a.atom, 1u);
    EXPECT_EQ(bonds[1].b.residue, 1u);
    EXPECT_EQ(bonds[1].order, 3);
    EXPECT_TRUE(bonds[1].aromatic);
    EXPECT_EQ(bonds[2].a.residue, 1u);
    EXPECT_EQ(bonds[2].order, 4);
    EXPECT_FALSE(bonds[2].aromatic);
    for (const RawCategory& c : s.extra_categories) EXPECT_NE(c.name, "_oeio_bond");
}

TEST(MmcifRead, OeioBondSkipsAnAtomIdRepeatedInTheModel) {
    // A fourth atom reuses id 2, so a row naming 2 could mean either atom.
    const std::string text = MINIMAL +
                             "HETATM 2 O O . HOH B 2 . ? 6.000 0.000 0.000 0.50 20.00 ? 102 HOH A O 1\n" +
                             R"(loop_
_oeio_bond.model_num
_oeio_bond.atom_id_1
_oeio_bond.atom_id_2
_oeio_bond.value_order
_oeio_bond.pdbx_aromatic_flag
1 1 2 sing N
1 1 3 doub N
1 2 3 sing N
)";
    const Structure s = MmcifDocument(text, "mem").read_block(0);
    std::size_t atoms = 0;
    for (const Residue& r : s.models[0].chains[0].residues) atoms += r.atoms.size();
    ASSERT_EQ(atoms, 4u);
    const std::vector<Bond>& bonds = s.models[0].bonds;
    ASSERT_EQ(bonds.size(), 1u);  // only the row with no id 2
    EXPECT_EQ(bonds[0].a.residue, 0u);
    EXPECT_EQ(bonds[0].a.atom, 0u);
    EXPECT_EQ(bonds[0].b.residue, 1u);
    EXPECT_EQ(bonds[0].b.atom, 0u);
    EXPECT_EQ(bonds[0].order, 2);
}

TEST(MmcifRead, InterleavedModelRowsRejoinTheirModel) {
    // Loop order is not a grouping: rows of model 1 after a model 2 row
    // continue model 1's residue, and the bond names atoms from both runs.
    const std::string header = R"(data_interleaved
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
)";
    const std::string m1a = "ATOM 1 N N  GLY A 1 0.000 0.000 0.000 1 A 1\n";
    const std::string m2a = "ATOM 3 N N  GLY A 1 0.100 0.000 0.000 1 A 2\n";
    const std::string m1b = "ATOM 2 C CA GLY A 1 1.458 0.000 0.000 1 A 1\n";
    const std::string m2b = "ATOM 4 C CA GLY A 1 1.558 0.000 0.000 1 A 2\n";
    const std::string bonds = R"(loop_
_oeio_bond.model_num
_oeio_bond.atom_id_1
_oeio_bond.atom_id_2
_oeio_bond.value_order
_oeio_bond.pdbx_aromatic_flag
1 1 2 sing N
2 3 4 sing N
)";
    const Structure s = MmcifDocument(header + m1a + m2a + m1b + m2b + bonds, "mem").read_block(0);
    ASSERT_EQ(s.models.size(), 2u);
    for (std::size_t mi = 0; mi < 2; ++mi) {
        const Model& m = s.models[mi];
        EXPECT_EQ(m.number, static_cast<int>(mi) + 1);
        ASSERT_EQ(m.chains.size(), 1u);
        ASSERT_EQ(m.chains[0].residues.size(), 1u);
        const auto& atoms = m.chains[0].residues[0].atoms;
        ASSERT_EQ(atoms.size(), 2u);
        EXPECT_EQ(atoms[0].name, "N");
        EXPECT_EQ(atoms[1].name, "CA");
        EXPECT_EQ(atoms[0].serial, static_cast<int>(mi) * 2 + 1);
        ASSERT_EQ(m.bonds.size(), 1u);
        EXPECT_EQ(m.bonds[0].a.atom, 0u);
        EXPECT_EQ(m.bonds[0].b.atom, 1u);
    }
    // The same rows grouped by model read the same, and so does the write.
    const Structure grouped = MmcifDocument(header + m1a + m1b + m2a + m2b + bonds, "mem").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, grouped, &why)) << why;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_TRUE(structures_equal(s, MmcifDocument(out.str(), "mem").read_block(0), &why)) << why;
}

TEST(MmcifRead, NoOeioBondLeavesModelBondsEmpty) {
    const Structure s = MmcifDocument(MINIMAL, "mem").read_block(0);
    EXPECT_TRUE(s.models[0].bonds.empty());
}

TEST(MmcifRead, SchrodingerStyleDefaultsAndAuthNames) {
    MmcifDocument doc(oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s");
    Structure s = doc.read_block(0);
    ASSERT_EQ(s.models.size(), 1u);
    EXPECT_EQ(s.models[0].number, 1);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const auto& chain = s.models[0].chains[0];
    EXPECT_EQ(chain.auth_id, "R");
    ASSERT_EQ(chain.residues.size(), 7u);
    EXPECT_EQ(chain.residues[0].name, "ALA");
    EXPECT_EQ(chain.residues[0].label_comp_id, "ALA1");
    EXPECT_DOUBLE_EQ(chain.residues[0].atoms[0].occupancy, 1.0);
    EXPECT_DOUBLE_EQ(chain.residues[0].atoms[0].b_iso, 0.0);
    EXPECT_FALSE(chain.residues[0].het);
    EXPECT_TRUE(chain.residues[6].het);
    EXPECT_EQ(chain.residues[2].segment, 1);
    EXPECT_EQ(chain.residues[3].segment, 2);
    EXPECT_EQ(chain.residues[6].segment, 3);
}

TEST(MmcifRead, HetDecisionUsesTheFirstRowOfARepeatedKey) {
    // Without group_PDB the entity and component types decide HETATM. Only
    // the first row of a repeated _entity or _chem_comp id is the model's,
    // so the decision must follow that row, not the repeat.
    const std::string text = R"(data_dup
loop_
_entity.id
_entity.type
1 polymer
1 non-polymer
2 polymer
loop_
_chem_comp.id
_chem_comp.type
GLY 'peptide linking'
ALA 'L-peptide linking'
ALA non-polymer
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
1 N N GLY A 1 1 0 0 0
2 N N ALA B 2 1 1 0 0
)";
    const Structure a = MmcifDocument(text, "dup").read_block(0);
    ASSERT_EQ(a.entities.size(), 2u);
    EXPECT_EQ(a.entities[0].type, "polymer");
    ASSERT_EQ(a.components.size(), 2u);
    EXPECT_EQ(a.components[1].type, "L-peptide linking");
    ASSERT_EQ(a.models.size(), 1u);
    ASSERT_EQ(a.models[0].chains.size(), 2u);
    EXPECT_FALSE(a.models[0].chains[0].residues[0].het);  // entity 1: first row polymer
    EXPECT_FALSE(a.models[0].chains[1].residues[0].het);  // ALA: first row a peptide
    std::ostringstream out;
    write_mmcif_block(a, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why << "\n" << out.str();
}

TEST(MmcifRead, SyntaxErrorIsFormatErrorWithLine) {
    try {
        MmcifDocument doc("data_x\n_x.a 1\n_x.b 2\nloop_\n_a.b\n_a.c\n1\n", "bad.cif");
        FAIL() << "expected FormatError";
    } catch (const oeio::FormatError& e) {
        // gemmi reports a short loop at the line of its loop_.
        EXPECT_NE(std::string(e.what()).find("bad.cif:4:"), std::string::npos) << e.what();
    }
}

TEST(MmcifRead, NonNumericAtomIdFallsBackToRowNumber) {
    std::string text(MINIMAL);
    text.replace(text.find("ATOM   1 "), 9, "ATOM   10 ");
    text.replace(text.find("ATOM   2 "), 9, "ATOM   N2 ");
    text.replace(text.find("HETATM 3 "), 9, "HETATM 30 ");
    const Structure s = MmcifDocument(text, "ids").read_block(0);
    const auto& res = s.models[0].chains[0].residues;
    EXPECT_EQ(res[0].atoms[0].serial, 10);
    EXPECT_EQ(res[0].atoms[1].serial, 2);
    EXPECT_EQ(res[1].atoms[0].serial, 30);
}

TEST(MmcifRead, DuplicateItemDifferingOnlyInCaseIsBlockError) {
    std::string text = std::string(MINIMAL) + "_cell.length_a 10\n_CELL.Length_A 11\n";
    MmcifDocument doc(text, "dup");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, NullLabelSeqIdLeavesItUnset) {
    for (const char* null_value : {".", "?"}) {
        std::string text(MINIMAL);
        for (std::size_t at = text.find("GLY A 1 1 ?"); at != std::string::npos; at = text.find("GLY A 1 1 ?", at))
            text.replace(at, 11, std::string("GLY A 1 ") + null_value + " ?");
        const Structure s = MmcifDocument(text, "seq").read_block(0);
        const auto& res = s.models[0].chains[0].residues;
        EXPECT_FALSE(res[0].label_seq_id.has_value()) << null_value;
        EXPECT_EQ(res[0].seq_num, 5) << null_value;  // the author number is unaffected
        EXPECT_FALSE(res[1].label_seq_id.has_value()) << null_value;  // the water's "."
    }
}

TEST(MmcifRead, MissingCoordinatesIsBlockError) {
    MmcifDocument doc("data_x\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n", "m");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, DuplicateItemIsBlockError) {
    std::string text = std::string(MINIMAL) + "_cell.length_a 10\n_cell.length_a 11\n";
    MmcifDocument doc(text, "dup");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, BadNumberIsBlockError) {
    std::string text(MINIMAL);
    text.replace(text.find("1.458"), 5, "1.4x8");
    MmcifDocument doc(text, "num");
    EXPECT_THROW(doc.read_block(0), BlockError);
}

TEST(MmcifRead, NullCoordinateIsBlockError) {
    for (const char* null_value : {"?", "."}) {
        std::string text(MINIMAL);
        text.replace(text.find("1.458"), 5, null_value);
        MmcifDocument doc(text, "null");
        EXPECT_THROW(doc.read_block(0), BlockError) << null_value;
    }
}

namespace {
/// Two-row atom table without type_symbol, so the element must be guessed.
Structure read_without_type_symbol(const char* group, const char* comp, const char* atom_name) {
    std::string text =
        "data_g\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n"
        "_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_seq_id\n"
        "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n";
    text += std::string(group) + " 1 " + atom_name + " " + comp + " A 1 0.0 0.0 0.0\n";
    MmcifDocument doc(text, "guess");
    return doc.read_block(0);
}

std::string guessed_element(const char* group, const char* comp, const char* atom_name) {
    return read_without_type_symbol(group, comp, atom_name).models[0].chains[0].residues[0].atoms[0].element;
}
}  // namespace

TEST(MmcifRead, ElementFallbackWithoutTypeSymbol) {
    EXPECT_EQ(guessed_element("ATOM", "GLY", "CA"), "C");
    EXPECT_EQ(guessed_element("HETATM", "HEM", "FE"), "FE");
    EXPECT_EQ(guessed_element("ATOM", "GLY", "1HG1"), "H");
    EXPECT_EQ(guessed_element("ATOM", "GLY", "1H"), "H");
    EXPECT_EQ(guessed_element("HETATM", "LIG", "1HG1"), "H");
    EXPECT_EQ(guessed_element("HETATM", "LIG", "1H"), "H");
}

TEST(MmcifRead, MetadataOnlyFirstBlockIsSkipped) {
    std::string text = "data_meta\n_entry.id META\n" + std::string(MINIMAL);
    MmcifDocument doc(text, "multi");
    EXPECT_EQ(doc.kind(), DocumentKind::MMCIF);
    EXPECT_EQ(doc.num_blocks(), 1u);
    EXPECT_EQ(doc.skipped_blocks(), (std::vector<std::string>{"meta"}));
    EXPECT_EQ(doc.block_name(0), "min");
}

TEST(MmcifRead, SmallMoleculeCifClassified) {
    MmcifDocument doc("data_nacl\n_cell_length_a 5.64\nloop_\n_atom_site_label\n_atom_site_fract_x\nNa1 0.0\n", "sm");
    EXPECT_EQ(doc.kind(), DocumentKind::SMALL_MOLECULE);
    EXPECT_EQ(doc.num_blocks(), 0u);
}

TEST(MmcifRead, MultiModelFixture) {
    MmcifDocument doc(oeio::structure::read_text_file(oeio::test::fixture_path("1l2y.cif.gz")), "1l2y");
    Structure s = doc.read_block(0);
    EXPECT_EQ(s.models.size(), 38u);
    EXPECT_EQ(s.models[37].number, 38);
}

}  // namespace
