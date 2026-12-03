#include <gtest/gtest.h>

#include <oechem.h>

#include "oeio/serialize.h"
#include "oeio/exceptions.h"
#include "support/fixtures.h"

using namespace OEChem;

namespace {

OEGraphMol make_ethanol() {
    OEGraphMol mol;
    OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    return mol;
}

}  // namespace

TEST(Serialize, StringRoundTripSmiles) {
    OEGraphMol mol = make_ethanol();
    const std::string s = oeio::mol_to_string(mol, "smi");
    ASSERT_FALSE(s.empty());

    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "smi"));
    EXPECT_EQ(back.NumAtoms(), 3u);
    EXPECT_STREQ(back.GetTitle(), "ethanol");
}

TEST(Serialize, StringRoundTripSdfPreservesSdTag) {
    OEGraphMol mol = make_ethanol();
    OESetSDData(mol, "prop", "42");
    const std::string s = oeio::mol_to_string(mol, "sdf");

    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "sdf"));
    EXPECT_TRUE(OEHasSDData(back, "prop"));
    EXPECT_EQ(OEGetSDData(back, "prop"), "42");
}

TEST(Serialize, UnknownFormatThrows) {
    OEGraphMol mol = make_ethanol();
    EXPECT_THROW(oeio::mol_to_string(mol, "cube"), oeio::FormatError);
    EXPECT_THROW(oeio::mol_to_string(mol, "not_a_format"), oeio::FormatError);
}

TEST(Serialize, SingleConfOEMolKeepsMoleculeTitle) {
    // A single-conformer OEMol (OEMCMolBase) must serialize via the OEMolBase
    // path so the molecule-level title survives, not a per-conformer record.
    OEMol mol;
    OESmilesToMol(mol, "CCO");
    mol.SetTitle("mol-level-title");
    const std::string s = oeio::mol_to_string(mol, "sdf");
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, s, "sdf"));
    EXPECT_STREQ(back.GetTitle(), "mol-level-title");
}

namespace {

// An OEMol read from a tagged SDF record. OEChem puts the record's SD tags on
// the conformer, not the molecule.
OEMol make_tagged_oemol() {
    OEGraphMol src = make_ethanol();
    OESetSDData(src, "foo", "bar");
    OEMol mol;
    oeio::mol_from_string(mol, oeio::mol_to_string(src, "sdf"), "sdf");
    return mol;
}

}  // namespace

class SerializeSingleConfOEMol : public ::testing::TestWithParam<const char*> {};

TEST_P(SerializeSingleConfOEMol, KeepsTitleAndConformerTag) {
    OEMol mol = make_tagged_oemol();
    ASSERT_EQ(mol.NumConfs(), 1u);
    ASSERT_EQ(OEGetSDData(*mol.GetActive(), "foo"), "bar");

    const std::string b = oeio::mol_to_bytes(mol, GetParam());
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b, GetParam()));
    EXPECT_STREQ(back.GetTitle(), "ethanol");
    EXPECT_EQ(OEGetSDData(back, "foo"), "bar");
}

TEST_P(SerializeSingleConfOEMol, MoleculeTitleWinsAndCallerIsUnchanged) {
    OEMol mol = make_tagged_oemol();
    mol.SetTitle("renamed");

    const std::string b = oeio::mol_to_bytes(mol, GetParam());
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b, GetParam()));
    EXPECT_STREQ(back.GetTitle(), "renamed");
    EXPECT_EQ(OEGetSDData(back, "foo"), "bar");
    EXPECT_STREQ(mol.GetActive()->GetTitle(), "ethanol");
}

INSTANTIATE_TEST_SUITE_P(Formats, SerializeSingleConfOEMol,
                         ::testing::Values("oeb", "sdf"));

TEST(Serialize, OebBytesRoundTrip) {
    OEGraphMol mol = make_ethanol();
    const std::string b = oeio::mol_to_bytes(mol);  // default OEB
    ASSERT_FALSE(b.empty());
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b));
    EXPECT_EQ(back.NumAtoms(), 3u);
    EXPECT_STREQ(back.GetTitle(), "ethanol");
}

TEST(Serialize, GzipSdfBytesRoundTrip) {
    OEGraphMol mol = make_ethanol();
    const std::string b = oeio::mol_to_bytes(mol, "sdf", /*flavor=*/0, /*gzip=*/true);
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b, "sdf", /*flavor=*/0, /*gzip=*/true));
    EXPECT_EQ(back.NumAtoms(), 3u);
}

TEST(Serialize, MultiConformerOebPreservesConformers) {
    OEMol mol;
    OESmilesToMol(mol, "CCO");
    OEAddExplicitHydrogens(mol);
    // Create a second conformer by duplicating the first.
    OEMol src(mol);
    OESystem::OEIter<OEConfBase> iter = src.GetConfs();
    while (iter) {
        mol.NewConf(&*iter);
        ++iter;
    }
    ASSERT_GT(mol.NumConfs(), 1u);

    const std::string b = oeio::mol_to_bytes(mol);  // OEB
    OEMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, b));
    EXPECT_EQ(back.NumConfs(), mol.NumConfs());
}

// ---------------------------------------------------------------------------
// mmCIF string tokens route to oeio's adapter
// ---------------------------------------------------------------------------

TEST(Serialize, MmcifTokenUsesOeioAdapter) {
    OEChem::OEGraphMol mol;
    { OEChem::oemolistream ifs(oeio::test::fixture_path("1crn.pdb.gz")); ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol)); }
    const std::string text = oeio::mol_to_string(mol, "cif");
    EXPECT_NE(text.find("_oeio_pdb_record"), std::string::npos);  // REVDAT etc. passthrough
    OEChem::OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, text, ".MMCIF"));
    EXPECT_EQ(back.NumAtoms(), mol.NumAtoms());
    EXPECT_TRUE(OEChem::OEHasPDBData(back, "SEQRES"));
}

TEST(Serialize, MmcifBytesGzipRoundTrip) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO"); mol.SetTitle("ethanol");
    const std::string gz = oeio::mol_to_bytes(mol, "cif", 0, true);
    ASSERT_GE(gz.size(), 2u);
    EXPECT_EQ(static_cast<unsigned char>(gz[0]), 0x1f);
    OEChem::OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_bytes(back, gz, "cif", 0, true));
    EXPECT_EQ(back.NumAtoms(), 3u);
}

TEST(Serialize, NumericMmcifCodeStillUsesOEChem) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO");
    const std::string text = oeio::mol_to_string(mol, OEChem::OEFormat::MMCIF);
    EXPECT_EQ(text.find("_oeio_"), std::string::npos);
}

TEST(Serialize, IsMmcifTokenIgnoresCaseAndLeadingDot) {
    for (const char* t : {"cif", "mmcif", ".cif", ".MMCIF", "CiF"})
        EXPECT_TRUE(oeio::is_mmcif_token(t)) << t;
    for (const char* t : {"", ".", "pdb", "cif.gz", "..cif", "mmcif "})
        EXPECT_FALSE(oeio::is_mmcif_token(t)) << t;
}

TEST(Serialize, MmcifStringRoundTripKeepsTitleAndChemistry) {
    OEGraphMol mol = make_ethanol();
    const std::string text = oeio::mol_to_string(mol, "mmcif");
    EXPECT_EQ(text.rfind("data_ethanol", 0), 0u) << text.substr(0, 40);
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, text, "cif"));
    EXPECT_STREQ(back.GetTitle(), "ethanol");
    EXPECT_EQ(back.NumAtoms(), 3u);
    EXPECT_EQ(back.NumBonds(), 2u);
}

TEST(Serialize, MmcifTruncatedGzipBytesFail) {
    // Dropping only the ISIZE trailer leaves the deflate data whole, so a
    // decoder that skips the trailer check would read the complete text.
    const std::string gz = oeio::mol_to_bytes(make_ethanol(), "cif", 0, true);
    ASSERT_GT(gz.size(), 4u);
    OEGraphMol back;
    oeio::test::CapturedWarnings warnings;
    EXPECT_FALSE(oeio::mol_from_bytes(back, gz.substr(0, gz.size() - 4), "cif", 0, true));
    EXPECT_EQ(back.NumAtoms(), 0u);
    EXPECT_NE(warnings.str().find("truncated gzip"), std::string::npos) << warnings.str();
}

TEST(Serialize, MmcifSyntaxErrorReturnsFalse) {
    OEGraphMol back;
    oeio::test::CapturedWarnings warnings;
    EXPECT_FALSE(oeio::mol_from_string(back, "data_x\nloop_\n_a.b\n_a.c\n1\n", "cif"));
    EXPECT_EQ(back.NumAtoms(), 0u);
    EXPECT_NE(warnings.str().find("syntax error"), std::string::npos) << warnings.str();
}

TEST(Serialize, MmcifBlockErrorReturnsFalse) {
    // Start from a populated molecule, so the check shows the failed read
    // cleared it rather than that nothing was ever there.
    OEGraphMol back = make_ethanol();
    ASSERT_GT(back.NumAtoms(), 0u);
    oeio::test::CapturedWarnings warnings;
    EXPECT_FALSE(oeio::mol_from_string(
        back, "data_x\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n", "cif"));
    EXPECT_EQ(back.NumAtoms(), 0u);
    EXPECT_NE(warnings.str().find("Cartn_x is missing"), std::string::npos) << warnings.str();
}

TEST(Serialize, MmcifTokenWriteOfUnrepresentableValueThrowsFormatError) {
    // A passthrough value with a line starting with ';' cannot be written in
    // CIF 1.1; the token writers have no false to return, so they throw.
    OEGraphMol mol = make_ethanol();
    OEChem::OEAddPDBData(mol, "USER  ", "line one\n;line two");
    EXPECT_THROW(oeio::mol_to_string(mol, "cif"), oeio::FormatError);
    EXPECT_THROW(oeio::mol_to_bytes(mol, "mmcif", 0, false), oeio::FormatError);
    EXPECT_THROW(oeio::mol_to_bytes(mol, "cif", 0, true), oeio::FormatError);
}

TEST(Serialize, MmcifModelWithOnlyAltLocBReturnsFalse) {
    std::string atoms = oeio::test::MINIMAL_ATOMS;
    // Every atom at alt loc B: OEChem's PDB rule keeps none of them.
    for (std::size_t at = atoms.find(" . GLY"); at != std::string::npos;
         at = atoms.find(" . GLY", at))
        atoms.replace(at, 3, " B ");
    for (std::size_t at = atoms.find(" . HOH"); at != std::string::npos;
         at = atoms.find(" . HOH", at))
        atoms.replace(at, 3, " B ");
    OEGraphMol back;
    oeio::test::CapturedWarnings warnings;
    EXPECT_FALSE(oeio::mol_from_string(back, "data_alt\n" + atoms, "cif"));
    EXPECT_EQ(back.NumAtoms(), 0u);
    EXPECT_NE(warnings.str().find("alternate locations"), std::string::npos) << warnings.str();
}

TEST(Serialize, MmcifTokenReadsSmallMoleculeCifThroughOEChem) {
    const std::string nacl = R"(data_nacl
_cell_length_a 5.64
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0.0 0.0 0.0
Cl1 Cl 0.5 0.5 0.5
)";
    OEGraphMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, nacl, "cif"));
    EXPECT_GT(back.NumAtoms(), 0u);
}

TEST(Serialize, MmcifTokenIntoOEMolGivesOneConformer) {
    const std::string text = oeio::mol_to_string(make_ethanol(), "cif");
    OEMol back;
    ASSERT_TRUE(oeio::mol_from_string(back, text, "cif"));
    EXPECT_EQ(back.NumConfs(), 1u);
    EXPECT_EQ(back.NumAtoms(), 3u);
}
