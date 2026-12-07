/// \file test_roundtrip.cpp
/// \brief Acceptance tests for the lossless requirement (spec 9.4.2 and
/// 9.4.3): PDB -> oeio mmCIF -> PDB matches OEChem's own PDB -> PDB under the
/// spec 9.2 rule, and mmCIF -> OEMol -> mmCIF keeps every metadata value. Also
/// the bridge metadata passes of spec 9.3 driven through a written file.

#include <gtest/gtest-spi.h>
#include <gtest/gtest.h>

#include <oechem.h>
#include <oeplatform.h>
#include <oesystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../../../src/structure/mmcif_carriers.h"
#include "../../../src/structure/pdb_format.h"
#include "gemmi/cif.hpp"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {

using namespace oeio::structure;
using oeio::test::fixture_path;

/// Writes molecules as PDB text with OEChem's default PDB flavor.
class PdbWriter {
public:
    PdbWriter() : ofs_(&text_, false) { ofs_.SetFormat(OEChem::OEFormat::PDB); }
    void write(OEChem::OEMolBase& mol) { OEChem::OEWriteMolecule(ofs_, mol); }
    std::string str() {
        ofs_.flush();
        return text_.str();
    }

private:
    OEPlatform::oeosstream text_;
    OEChem::oemolostream ofs_;
};

/// OEChem read of a PDB file, every record, written back by OEChem to PDB text.
std::string oechem_pdb_to_pdb(const std::string& pdb_path) {
    OEChem::oemolistream ifs(pdb_path);
    EXPECT_TRUE(static_cast<bool>(ifs)) << pdb_path;
    PdbWriter out;
    OEChem::OEGraphMol mol;
    while (OEChem::OEReadMolecule(ifs, mol)) {
        out.write(mol);
        mol.Clear();
    }
    return out.str();
}

/// A molecule converted for writing, and its title.
struct Record {
    Structure structure;
    std::string title;
};

Record record_of(const OEChem::OEMolBase& mol) { return {from_oemol(mol), mol.GetTitle()}; }

/// One block per molecule, named from its title, as oeio's mmCIF writer
/// emits a record stream.
std::string write_blocks(std::vector<Record> records) {
    std::ostringstream text;
    BlockNames used;
    for (Record& r : records) {
        r.structure.block_name = make_block_name(r.title, used);
        write_mmcif_block(r.structure, text);
    }
    return text.str();
}

/// OEChem read -> from_oemol -> write_mmcif_block (one block per record) ->
/// MmcifDocument -> to_oemol per block/model -> OEChem PDB write of every record.
std::string pdb_via_oeio_mmcif(const std::string& pdb_path) {
    OEChem::oemolistream ifs(pdb_path);
    EXPECT_TRUE(static_cast<bool>(ifs)) << pdb_path;
    std::vector<Record> records;
    OEChem::OEGraphMol mol;
    while (OEChem::OEReadMolecule(ifs, mol)) {
        records.push_back(record_of(mol));
        mol.Clear();
    }
    const MmcifDocument doc(write_blocks(std::move(records)), "roundtrip");
    PdbWriter out;
    for (std::size_t b = 0; b < doc.num_blocks(); ++b) {
        const Structure s = doc.read_block(b);
        for (std::size_t m = 0; m < s.models.size(); ++m) {
            OEChem::OEGraphMol back;
            to_oemol(s, m, back);
            out.write(back);
        }
    }
    return out.str();
}

/// OEChem's PDB reader drops the ';' after the first COMPND MOLECULE value
/// and its writer prints the pairs as they are, so OEChem's own PDB -> PDB
/// loses it; the oeio path restores it (repair_oechem_compnd in from_oemol).
/// The fixture tests compare OEChem's pairs after the same repair.
std::string repair_compnd(const std::string& pdb_text) {
    std::vector<PdbRecord> records;
    std::istringstream in(pdb_text);
    std::string line;
    while (std::getline(in, line)) records.push_back(split_line(line));
    std::string out;
    for (const PdbRecord& r : repair_oechem_compnd(std::move(records))) out += join_line(r) + "\n";
    return out;
}

void expect_lossless(const std::string& file) {
    const std::string path = fixture_path(file);
    EXPECT_TRUE(oeio::test::pdb_logically_equal(repair_compnd(oechem_pdb_to_pdb(path)), pdb_via_oeio_mmcif(path)));
}

TEST(Roundtrip, Lossless_Crn) { expect_lossless("1crn.pdb.gz"); }
TEST(Roundtrip, Lossless_Htb) { expect_lossless("3htb.pdb.gz"); }
TEST(Roundtrip, Lossless_L2y) { expect_lossless("1l2y.pdb.gz"); }
TEST(Roundtrip, Lossless_Bna) { expect_lossless("1bna.pdb.gz"); }
TEST(Roundtrip, Lossless_Aho) { expect_lossless("1aho.pdb.gz"); }
TEST(Roundtrip, Lossless_Buk) { expect_lossless("2buk.pdb.gz"); }
TEST(Roundtrip, Lossless_InterleavedModel1) { expect_lossless("interleaved_model1.pdb"); }

/// A PDB file from a program that writes COMPND as free text, without
/// tokens: the family cannot be decoded, so it passes through verbatim.
constexpr const char* FREE_TEXT_COMPND = R"(HEADER    TEST STRUCTURE                          01-JAN-20   9ZZZ
COMPND    LYSOZYME FROM AN OLDER PROGRAM
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
END
)";

/// PDB text after the oeio mmCIF path, checked lossless against OEChem's own
/// PDB -> PDB of \p text (written to a temporary file named \p name).
std::string expect_lossless_text(const std::string& name, const std::string& text) {
    const std::string path = ::testing::TempDir() + name;
    {
        std::ofstream out(path);
        out << text;
    }
    const std::string via = pdb_via_oeio_mmcif(path);
    EXPECT_TRUE(oeio::test::pdb_logically_equal(repair_compnd(oechem_pdb_to_pdb(path)), via));
    std::remove(path.c_str());
    return via;
}

TEST(Roundtrip, Lossless_FreeTextCompnd) { expect_lossless_text("free_text_compnd.pdb", FREE_TEXT_COMPND); }

/// Lines of \p pdb_text starting with \p prefix.
std::vector<std::string> lines_starting(const std::string& pdb_text, const std::string& prefix) {
    std::vector<std::string> out;
    std::istringstream in(pdb_text);
    std::string line;
    while (std::getline(in, line)) {
        if (line.compare(0, prefix.size(), prefix) == 0) out.push_back(line.substr(0, line.find_last_not_of(' ') + 1));
    }
    return out;
}

/// A glycine and an EDO ligand; HET_LINES go between HEADER and the atoms.
std::string het_test_pdb(const std::string& het_lines) {
    return std::string("HEADER    TEST STRUCTURE                          01-JAN-20   9ZZY\n") + het_lines +
           R"(ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
HETATM    6  C1  EDO A 101       6.000   0.000   0.000  1.00 20.00           C
HETATM    7  O1  EDO A 101       6.000   1.430   0.000  1.00 20.00           O
HETATM    8  C2  EDO A 101       7.520   0.000   0.000  1.00 20.00           C
HETATM    9  O2  EDO A 101       7.520  -1.430   0.000  1.00 20.00           O
END
)";
}

constexpr const char* EDO_HET = "HET    EDO  A 101       4\n";
constexpr const char* ORPHAN_HET = "HET    SO4  A 201       5\n";

/// The codec decodes the first HET of a residue and passes a duplicate
/// through; the decoded one must not take the duplicate's private row with it.
TEST(Roundtrip, Lossless_DuplicateHet) {
    const std::string via = expect_lossless_text("duplicate_het.pdb", het_test_pdb(std::string(EDO_HET) + EDO_HET));
    EXPECT_EQ(lines_starting(via, "HET   ").size(), 2u) << via;
}

/// A HET for a residue absent from the atoms cannot be decoded, so it passes
/// through next to the HET regenerated for the residue that is present.
TEST(Roundtrip, Lossless_HetWithoutAtoms) {
    const std::string via = expect_lossless_text("orphan_het.pdb", het_test_pdb(std::string(EDO_HET) + ORPHAN_HET));
    EXPECT_EQ(lines_starting(via, "HET    SO4"), (std::vector<std::string>{"HET    SO4  A 201       5"})) << via;
}

/// The orphan HET comes before the decoded one, and must stay there.
TEST(Roundtrip, Lossless_HetWithoutAtomsBeforeDecodedHet) {
    const std::string via = expect_lossless_text("orphan_first.pdb", het_test_pdb(std::string(ORPHAN_HET) + EDO_HET));
    EXPECT_EQ(lines_starting(via, "HET   "),
              (std::vector<std::string>{"HET    SO4  A 201       5", "HET    EDO  A 101       4"}))
        << via;
}

/// The codec decodes the first HEADER; a second one passes through.
TEST(Roundtrip, Lossless_SecondHeader) {
    const std::string via = expect_lossless_text(
        "second_header.pdb",
        het_test_pdb(std::string(EDO_HET) + "HEADER    SECOND HEADER                           02-FEB-21   8YYY\n"));
    EXPECT_EQ(lines_starting(via, "HEADER").size(), 2u) << via;
}

// The mmCIF reader derives REMARK 2 "NOT APPLICABLE" from _exptl.method, the
// PDB codec only from a canonical REMARK 2 pair; the two must agree on every
// record the codec did or did not decode.

/// A lone RESOLUTION line is not the canonical pair, so it passes through;
/// the method must not make the reader regenerate REMARK 2 next to it.
TEST(Roundtrip, Lossless_NmrNonCanonicalRemark2) {
    const std::string via = expect_lossless_text(
        "nmr_remark2.pdb", het_test_pdb(std::string(EDO_HET) + "EXPDTA    SOLUTION NMR\n"
                                                               "REMARK   2 RESOLUTION. NOT APPLICABLE.\n"));
    EXPECT_EQ(lines_starting(via, "REMARK   2"),
              (std::vector<std::string>{"REMARK   2 RESOLUTION. NOT APPLICABLE."}))
        << via;
}

TEST(Roundtrip, Lossless_NmrWithoutRemark2) {
    const std::string via =
        expect_lossless_text("nmr_no_remark2.pdb", het_test_pdb(std::string(EDO_HET) + "EXPDTA    SOLUTION NMR\n"));
    EXPECT_TRUE(lines_starting(via, "REMARK   2").empty()) << via;
}

/// A canonical NOT APPLICABLE pair is decoded whatever the method says.
TEST(Roundtrip, Lossless_NotApplicableWithoutNmrMethod) {
    const std::string pair = "REMARK   2\nREMARK   2 RESOLUTION. NOT APPLICABLE.\n";
    expect_lossless_text("na_no_method.pdb", het_test_pdb(std::string(EDO_HET) + pair));
    expect_lossless_text("na_xray.pdb",
                         het_test_pdb(std::string(EDO_HET) + "EXPDTA    X-RAY DIFFRACTION\n" + pair));
}

// The reader also derives a unit cell and an identity ORIGX from SCALE
// (_atom_sites) for wwPDB files, which a PDB file need not have.

constexpr const char* TEST_CRYST1 = "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1\n";
constexpr const char* TEST_SCALE = "SCALE1      0.100000  0.000000  0.000000        0.00000\n"
                                   "SCALE2      0.000000  0.100000  0.000000        0.00000\n"
                                   "SCALE3      0.000000  0.000000  0.100000        0.00000\n";

/// An incomplete ORIGX passes through; it must not be regenerated as well.
TEST(Roundtrip, Lossless_PartialOrigxWithScale) {
    const std::string via = expect_lossless_text(
        "partial_origx.pdb", het_test_pdb(std::string(EDO_HET) + TEST_CRYST1 +
                                          "ORIGX1      1.000000  0.000000  0.000000        0.00000\n" + TEST_SCALE));
    EXPECT_EQ(lines_starting(via, "ORIGX").size(), 1u) << via;
}

TEST(Roundtrip, Lossless_ScaleWithoutOrigx) {
    const std::string via =
        expect_lossless_text("no_origx.pdb", het_test_pdb(std::string(EDO_HET) + TEST_CRYST1 + TEST_SCALE));
    EXPECT_TRUE(lines_starting(via, "ORIGX").empty()) << via;
}

TEST(Roundtrip, Lossless_ScaleWithoutCryst1) {
    const std::string via = expect_lossless_text("no_cryst1.pdb", het_test_pdb(std::string(EDO_HET) + TEST_SCALE));
    EXPECT_TRUE(lines_starting(via, "CRYST1").empty()) << via;
}

// --- PDB files that do not follow wwPDB conventions (docking output, hand edits) ---
//
// Each family below is decoded into the model where it can be, kept verbatim
// while the decoded family is unedited, and regenerated once it is edited.

/// het_test_pdb with two waters after the ligand.
std::string het_water_pdb(const std::string& header_lines) {
    std::string text = het_test_pdb(header_lines);
    text.erase(text.rfind("END\n"));
    return text + R"(HETATM   10  O   HOH A 201      10.000  10.000  10.000  1.00 30.00           O
HETATM   11  O   HOH A 202      12.000  10.000  10.000  1.00 30.00           O
END
)";
}

/// The record of PDB \p text (written to a temporary file named \p name):
/// OEChem read -> from_oemol.
Record record_of_pdb(const std::string& name, const std::string& text) {
    const std::string path = ::testing::TempDir() + name;
    {
        std::ofstream out(path);
        out << text;
    }
    OEChem::OEGraphMol mol;
    {
        OEChem::oemolistream ifs(path);
        EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol)) << path;
    }
    std::remove(path.c_str());
    return record_of(mol);
}

/// Structure read back from the oeio mmCIF block of \p text: OEChem read ->
/// from_oemol -> write_mmcif_block -> MmcifDocument.
Structure structure_via_mmcif(const std::string& name, const std::string& text) {
    return MmcifDocument(write_blocks({record_of_pdb(name, text)}), name).read_block(0);
}

/// \p s written by oeio's mmCIF writer and read back.
Structure mmcif_round_trip(Structure s) {
    return MmcifDocument(write_blocks({{std::move(s), "edited"}}), "edited").read_block(0);
}

/// PDB records of \p s with \p tag (trimmed), as right-trimmed lines.
std::vector<std::string> record_lines(const Structure& s, const std::string& tag) {
    std::vector<std::string> out;
    for (const PdbRecord& r : to_pdb_records(s)) {
        if (r.first.substr(0, r.first.find_last_not_of(' ') + 1) != tag) continue;
        const std::string line = join_line(r);
        out.push_back(line.substr(0, line.find_last_not_of(' ') + 1));
    }
    return out;
}

Component* component_named(Structure& s, const std::string& id) {
    for (Component& c : s.components) {
        if (c.id == id) return &c;
    }
    return nullptr;
}

/// HETATM residues without HET, HETNAM or FORMUL, as docking programs write.
TEST(Roundtrip, Lossless_NoHetRecords) {
    const std::string via = expect_lossless_text("no_het.pdb", het_water_pdb(""));
    EXPECT_TRUE(lines_starting(via, "HET   ").empty()) << via;
    EXPECT_TRUE(lines_starting(via, "FORMUL").empty()) << via;
}

/// Naming a component is an edit of the HET family, which is then written.
TEST(Roundtrip, Lossless_NoHetRecordsEdited) {
    Structure s = structure_via_mmcif("no_het_edit.pdb", het_water_pdb(""));
    EXPECT_TRUE(record_lines(s, "HET").empty());
    Component* edo = component_named(s, "EDO");
    ASSERT_NE(edo, nullptr);
    edo->name = "1,2-ETHANEDIOL";
    EXPECT_EQ(record_lines(s, "HETNAM"), (std::vector<std::string>{"HETNAM     EDO 1,2-ETHANEDIOL"}));
}

/// Inserts a copy of the first \p name residue of models[0] right after it,
/// numbered \p seq_num.
void add_residue_copy(Structure& s, const std::string& name, int seq_num) {
    for (Chain& c : s.models[0].chains) {
        for (std::size_t i = 0; i < c.residues.size(); ++i) {
            if (c.residues[i].name != name) continue;
            Residue copy = c.residues[i];
            copy.seq_num = seq_num;
            c.residues.insert(c.residues.begin() + static_cast<std::ptrdiff_t>(i) + 1, copy);
            return;
        }
    }
    ADD_FAILURE() << "no " << name << " residue";
}

/// HET text for a docked ligand is an edit of the HET family, so its HET
/// records are written again.
TEST(Roundtrip, Lossless_NoHetRecordsHetTextEdited) {
    Structure s = structure_via_mmcif("no_het_text_edit.pdb", het_water_pdb(""));
    s.het_text["A 101 EDO"] = "DOCKED POSE";
    EXPECT_EQ(record_lines(s, "HET"), (std::vector<std::string>{"HET    EDO  A 101       4     DOCKED POSE"}));
}

/// So is a ligand added to docking output; the docked ligand gets its HET too.
TEST(Roundtrip, Lossless_NoHetRecordsLigandAdded) {
    Structure s = structure_via_mmcif("no_het_ligand_added.pdb", het_water_pdb(""));
    add_residue_copy(s, "EDO", 102);
    EXPECT_EQ(record_lines(s, "HET"),
              (std::vector<std::string>{"HET    EDO  A 101       4", "HET    EDO  A 102       4"}));
}

/// A water added to a file without a water FORMUL brings the FORMUL back.
TEST(Roundtrip, Lossless_NoWaterFormulWaterAdded) {
    Structure s = structure_via_mmcif("no_water_formul_added.pdb", het_water_pdb(""));
    add_residue_copy(s, "HOH", 203);
    EXPECT_EQ(record_lines(s, "FORMUL"), (std::vector<std::string>{"FORMUL   3  HOH   *3(H2 O)"}));
    EXPECT_TRUE(record_lines(s, "HET").empty());
}

/// A formula given to the water component alone is an edit of the water
/// FORMUL, so the record comes back with it.
TEST(Roundtrip, Lossless_NoWaterFormulFormulaEdited) {
    Structure s = structure_via_mmcif("no_water_formul_formula.pdb", het_water_pdb(""));
    EXPECT_TRUE(record_lines(s, "FORMUL").empty());
    const auto water = std::find_if(s.components.begin(), s.components.end(),
                                    [](const Component& c) { return c.id == "HOH"; });
    ASSERT_NE(water, s.components.end());
    water->formula = "D2 O";
    EXPECT_EQ(record_lines(s, "FORMUL"), (std::vector<std::string>{"FORMUL   3  HOH   *2(D2 O)"}));
}

/// HET text is free text a program adds after the atom count; mmCIF has no
/// item for it.
constexpr const char* EDO_HET_WITH_TEXT = "HET    EDO  A 101       4     ETHYLENE GLYCOL FROM DOCKING\n";

TEST(Roundtrip, Lossless_HetText) {
    const std::string via = expect_lossless_text("het_text.pdb", het_test_pdb(EDO_HET_WITH_TEXT));
    EXPECT_EQ(lines_starting(via, "HET   "),
              (std::vector<std::string>{"HET    EDO  A 101       4     ETHYLENE GLYCOL FROM DOCKING"}))
        << via;
}

/// The HET family's private items appear only for files that need them; the
/// wwPDB fixtures have HET records without text, a water FORMUL, and a
/// COMPND MOLECULE beside their TITLE.
TEST(Roundtrip, WwpdbPdbFixturesWriteNoHetFamilyItems) {
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna", "1l2y"}) {
        OEChem::oemolistream ifs(fixture_path(std::string(id) + ".pdb.gz"));
        OEChem::OEGraphMol mol;
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol)) << id;
        const std::string text = write_blocks({record_of(mol)});
        for (const char* item : {"_oeio_het_text", "het_absent", "water_formul_absent", "pdb_title_without_molecule"}) {
            EXPECT_EQ(text.find(item), std::string::npos) << id << ": " << item;
        }
    }
}

TEST(Roundtrip, Lossless_HetTextEdited) {
    Structure s = structure_via_mmcif("het_text_edit.pdb", het_test_pdb(EDO_HET_WITH_TEXT));
    EXPECT_EQ(s.het_text["A 101 EDO"], "ETHYLENE GLYCOL FROM DOCKING");
    s.het_text["A 101 EDO"] = "SECOND POSE";
    EXPECT_EQ(record_lines(s, "HET"), (std::vector<std::string>{"HET    EDO  A 101       4     SECOND POSE"}));
}

/// The '*' sits in the continuation column, so the codec cannot decode it.
constexpr const char* UNDECODABLE_WATER_FORMUL = "FORMUL   3  HOH  *2(H2 O)\n";

TEST(Roundtrip, Lossless_UndecodableWaterFormul) {
    const std::string via = expect_lossless_text(
        "water_formul.pdb", het_water_pdb(std::string(EDO_HET) + UNDECODABLE_WATER_FORMUL));
    EXPECT_EQ(lines_starting(via, "FORMUL"), (std::vector<std::string>{"FORMUL   3  HOH  *2(H2 O)"})) << via;
}

/// An edited HET family is regenerated, but the water FORMUL kept verbatim
/// still stands in for the one the writer would add.
TEST(Roundtrip, Lossless_UndecodableWaterFormulEdited) {
    Structure s = structure_via_mmcif("water_formul_edit.pdb",
                                      het_water_pdb(std::string(EDO_HET) + UNDECODABLE_WATER_FORMUL));
    Component* edo = component_named(s, "EDO");
    ASSERT_NE(edo, nullptr);
    edo->formula = "C2 H6 O2";
    const std::vector<std::string> formul = record_lines(s, "FORMUL");
    ASSERT_EQ(formul.size(), 2u) << formul.size();
    EXPECT_EQ(std::count(formul.begin(), formul.end(), "FORMUL   3  HOH  *2(H2 O)"), 1);
    EXPECT_EQ(std::count_if(formul.begin(), formul.end(),
                            [](const std::string& l) { return l.find("EDO    C2 H6 O2") != std::string::npos; }),
              1);
}

/// COMPND and SOURCE as some programs write them: no MOL_ID, no CHAIN.
constexpr const char* COMPND_WITHOUT_MOL_ID = "COMPND    ENGINEERED: YES;\n"
                                              "COMPND   2 MOLECULE: TEST PROTEIN;\n"
                                              "COMPND   3 BIOLOGICAL_UNIT: MONOMER\n"
                                              "SOURCE    ORGANISM_TAXID: 9606;\n"
                                              "SOURCE   2 ORGANISM_SCIENTIFIC: HOMO SAPIENS\n";

/// With MOL_ID but no CHAIN, tokens out of wwPDB order and an unknown token:
/// the codec decodes them, mmCIF has no item for BIOLOGICAL_UNIT or SECRETION
/// and its own token order.
constexpr const char* COMPND_UNKNOWN_TOKENS = "COMPND    MOL_ID: 1;\n"
                                              "COMPND   2 ENGINEERED: YES;\n"
                                              "COMPND   3 MOLECULE: TEST PROTEIN;\n"
                                              "COMPND   4 BIOLOGICAL_UNIT: MONOMER\n"
                                              "SOURCE    MOL_ID: 1;\n"
                                              "SOURCE   2 ORGANISM_TAXID: 9606;\n"
                                              "SOURCE   3 SECRETION: NONE;\n"
                                              "SOURCE   4 ORGANISM_SCIENTIFIC: HOMO SAPIENS\n";

TEST(Roundtrip, Lossless_CompndTokensVerbatim) {
    const std::string a = expect_lossless_text("compnd_no_mol_id.pdb", het_test_pdb(COMPND_WITHOUT_MOL_ID));
    EXPECT_EQ(lines_starting(a, "COMPND").size(), 3u) << a;
    EXPECT_EQ(lines_starting(a, "SOURCE").size(), 2u) << a;
    const std::string b = expect_lossless_text("compnd_tokens.pdb", het_test_pdb(COMPND_UNKNOWN_TOKENS));
    EXPECT_EQ(lines_starting(b, "COMPND").size(), 4u) << b;
    EXPECT_EQ(lines_starting(b, "SOURCE").size(), 4u) << b;
}

/// An edited token is written, in the source's token order.
TEST(Roundtrip, Lossless_CompndTokensEdited) {
    Structure s = structure_via_mmcif("compnd_tokens_edit.pdb", het_test_pdb(COMPND_UNKNOWN_TOKENS));
    ASSERT_FALSE(s.entities.empty());
    Entity& e = s.entities.front();
    for (SpecToken& t : e.compnd) {
        if (t.first == "MOLECULE") t.second = "EDITED PROTEIN";
    }
    for (SpecToken& t : e.source) {
        if (t.first == "ORGANISM_TAXID") t.second = "10090";
    }
    EXPECT_EQ(record_lines(s, "COMPND"),
              (std::vector<std::string>{"COMPND    MOL_ID: 1;", "COMPND   2 ENGINEERED: YES;",
                                        "COMPND   3 MOLECULE: EDITED PROTEIN;",
                                        "COMPND   4 BIOLOGICAL_UNIT: MONOMER"}));
    EXPECT_EQ(record_lines(s, "SOURCE"),
              (std::vector<std::string>{"SOURCE    MOL_ID: 1;", "SOURCE   2 ORGANISM_TAXID: 10090;",
                                        "SOURCE   3 SECRETION: NONE;",
                                        "SOURCE   4 ORGANISM_SCIENTIFIC: HOMO SAPIENS"}));
}

/// The entity whose COMPND tokens name a MOLECULE.
Entity& named_entity(Structure& s) {
    const auto e = std::find_if(s.entities.begin(), s.entities.end(), [](const Entity& x) {
        return std::any_of(x.compnd.begin(), x.compnd.end(), [](const SpecToken& t) { return t.first == "MOLECULE"; });
    });
    EXPECT_NE(e, s.entities.end());
    return *e;
}

const std::vector<std::string> UNKNOWN_TOKENS_SOURCE = {
    "SOURCE    MOL_ID: 1;", "SOURCE   2 ORGANISM_TAXID: 9606;", "SOURCE   3 SECRETION: NONE;",
    "SOURCE   4 ORGANISM_SCIENTIFIC: HOMO SAPIENS"};

/// MOLECULE comes from `_entity.pdbx_description`, so an edited entity
/// description reaches COMPND through mmCIF even when the token list is one
/// the carriers cannot reproduce; the other tokens and their order stay.
TEST(Roundtrip, Lossless_CompndTokensDescriptionEdited) {
    const std::vector<std::string> expected = {"COMPND    MOL_ID: 1;", "COMPND   2 ENGINEERED: YES;",
                                               "COMPND   3 MOLECULE: EDITED PROTEIN;",
                                               "COMPND   4 BIOLOGICAL_UNIT: MONOMER"};
    // A Structure from the PDB records (no description of its own) ...
    Record r = record_of_pdb("compnd_description_edit.pdb", het_test_pdb(COMPND_UNKNOWN_TOKENS));
    named_entity(r.structure).description = "EDITED PROTEIN";
    const Structure from_pdb = mmcif_round_trip(r.structure);
    EXPECT_EQ(record_lines(from_pdb, "COMPND"), expected);
    EXPECT_EQ(record_lines(from_pdb, "SOURCE"), UNKNOWN_TOKENS_SOURCE);
    // ... and one read from oeio's mmCIF, whose description the reader set.
    Structure s = structure_via_mmcif("compnd_description_edit2.pdb", het_test_pdb(COMPND_UNKNOWN_TOKENS));
    named_entity(s).description = "EDITED PROTEIN";
    const Structure from_mmcif = mmcif_round_trip(s);
    EXPECT_EQ(record_lines(from_mmcif, "COMPND"), expected);
    EXPECT_EQ(record_lines(from_mmcif, "SOURCE"), UNKNOWN_TOKENS_SOURCE);
}

/// Replaces the first \p from after \p anchor in \p text with \p to.
void replace_after(std::string& text, const std::string& anchor, const std::string& from, const std::string& to) {
    const std::size_t at = text.find(anchor);
    ASSERT_NE(at, std::string::npos) << anchor;
    const std::size_t value = text.find(from, at);
    ASSERT_NE(value, std::string::npos) << from;
    text.replace(value, from.size(), to);
}

/// The same for the carrier items edited in the mmCIF text: COMPND MOLECULE
/// follows `_entity.pdbx_description`, SOURCE ORGANISM_TAXID its taxonomy item.
TEST(Roundtrip, Lossless_CompndTokensItemsEditedInMmcif) {
    std::string text = write_blocks({record_of_pdb("compnd_items_edit.pdb", het_test_pdb(COMPND_UNKNOWN_TOKENS))});
    replace_after(text, "_entity.pdbx_description", "TEST PROTEIN", "EDITED PROTEIN");
    replace_after(text, "taxonomy_id", "9606", "10090");
    const Structure s = MmcifDocument(text, "edited").read_block(0);
    EXPECT_EQ(record_lines(s, "COMPND"),
              (std::vector<std::string>{"COMPND    MOL_ID: 1;", "COMPND   2 ENGINEERED: YES;",
                                        "COMPND   3 MOLECULE: EDITED PROTEIN;",
                                        "COMPND   4 BIOLOGICAL_UNIT: MONOMER"}))
        << text;
    EXPECT_EQ(record_lines(s, "SOURCE"),
              (std::vector<std::string>{"SOURCE    MOL_ID: 1;", "SOURCE   2 ORGANISM_TAXID: 10090;",
                                        "SOURCE   3 SECRETION: NONE;",
                                        "SOURCE   4 ORGANISM_SCIENTIFIC: HOMO SAPIENS"}));
}

/// A COMPND synonym list, which wwPDB mmCIF holds as one comma-joined row.
constexpr const char* COMPND_SYNONYM_LIST = "COMPND    MOL_ID: 1;\n"
                                            "COMPND   2 MOLECULE: TEST PROTEIN;\n"
                                            "COMPND   3 CHAIN: A;\n"
                                            "COMPND   4 SYNONYM: FIRST NAME, SECOND NAME\n";

/// Name rows of entity 1 in \p text as oeio's mmCIF writer printed them.
std::vector<std::string> written_name_rows(const std::string& text) {
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "w");
    gemmi::cif::Block block = doc.blocks.at(0);
    std::vector<std::string> names;
    for (const auto& row : block.find("_entity_name_com.", {"entity_id", "name"})) {
        if (row[0] == "1") names.push_back(row[1]);
    }
    return names;
}

TEST(Roundtrip, Lossless_CompndSynonymList) {
    const std::string pdb = expect_lossless_text("compnd_synonym.pdb", het_test_pdb(COMPND_SYNONYM_LIST));
    EXPECT_EQ(lines_starting(pdb, "COMPND   4"), (std::vector<std::string>{"COMPND   4 SYNONYM: FIRST NAME, SECOND NAME"}))
        << pdb;
    const std::string text = write_blocks({record_of_pdb("compnd_synonym2.pdb", het_test_pdb(COMPND_SYNONYM_LIST))});
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST NAME, SECOND NAME'"})) << text;
}

/// mmCIF with several name rows -> OEMol -> mmCIF, through the bridge's
/// second pass (an added pair makes the PDB view win): the rows come back as
/// rows, not as the joined COMPND text plus the second row again.
TEST(Roundtrip, CompndSynonymRowsSurviveThePairsPass) {
    const std::string source = std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
loop_
_entity_name_com.entity_id
_entity_name_com.name
1 'FIRST NAME'
1 'SECOND NAME'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
)") + oeio::test::MINIMAL_ATOMS;
    const Structure s = MmcifDocument(source, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST NAME'", "'SECOND NAME'"})) << text;
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(record_lines(back, "COMPND"), record_lines(s, "COMPND"));
    EXPECT_NE(record_lines(s, "COMPND").back().find("SYNONYM: FIRST NAME, SECOND NAME"), std::string::npos);

    // An edited synonym in the pairs replaces both rows.
    OEChem::OEGraphMol edited;
    to_oemol(s, 0, edited);
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(edited); p; ++p) {
        pairs.emplace_back(p->GetTag(), p->GetValue());
    }
    OEChem::OEClearPDBData(edited);
    for (auto& [tag, value] : pairs) {
        const std::size_t at = value.find("FIRST NAME, SECOND NAME");
        if (at != std::string::npos) value.replace(at, std::string("FIRST NAME, SECOND NAME").size(), "ONLY NAME");
        OEChem::OEAddPDBData(edited, tag, value);
    }
    const std::string edited_text = write_blocks({record_of(edited)});
    EXPECT_EQ(written_name_rows(edited_text), (std::vector<std::string>{"'ONLY NAME'"})) << edited_text;
}

/// An mmCIF block whose polymer entity 1 has the name rows 'FIRST NAME' and
/// \p second (a CIF-quoted value).
std::string two_name_rows(const std::string& second) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
loop_
_entity_name_com.entity_id
_entity_name_com.name
1 'FIRST NAME'
1 )") + second + R"(
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
)" + oeio::test::MINIMAL_ATOMS;
}

/// \p s through OEMol and back to mmCIF text, with an added pair forcing the
/// bridge's second pass.
std::string written_after_pairs_pass(const Structure& s) {
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    return write_blocks({record_of(mol)});
}

/// COMPND collapses a name's spacing; the decoder still matches the row and
/// the row keeps its own text.
TEST(Roundtrip, CompndSynonymSpacingKeepsItsRows) {
    for (const std::string second : {"'SECOND  NAME'", "'SECOND NAME '"}) {
        const Structure s = MmcifDocument(two_name_rows(second), "t").read_block(0);
        EXPECT_NE(record_lines(s, "COMPND").back().find("SYNONYM: FIRST NAME, SECOND NAME"), std::string::npos)
            << second;
        const std::string text = written_after_pairs_pass(s);
        EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST NAME'", second})) << text;
        const Structure back = MmcifDocument(text, "w").read_block(0);
        EXPECT_EQ(record_lines(back, "COMPND"), record_lines(s, "COMPND")) << text;
    }
}

/// A name holding "; MOLECULE: " would end SYNONYM early when COMPND is
/// parsed back, so COMPND leaves it out and its row passes through mmCIF. The
/// PDB view upper-cases mmCIF text, so a lower-case name is no safer.
TEST(Roundtrip, CompndUnsafeSynonymStaysOutOfCompnd) {
    for (const std::string second : {"'A; MOLECULE: X'", "'a; molecule: x'"}) {
        const Structure s = MmcifDocument(two_name_rows(second), "t").read_block(0);
        const std::vector<std::string> compnd = record_lines(s, "COMPND");
        ASSERT_FALSE(compnd.empty()) << second;
        EXPECT_NE(compnd.back().find("SYNONYM: FIRST NAME"), std::string::npos) << second;
        for (const std::string& line : compnd) EXPECT_EQ(line.find("MOLECULE: X"), std::string::npos) << line;
        for (const std::string& line : compnd) EXPECT_EQ(line.find("FIRST NAME,"), std::string::npos) << line;

        const std::string text = written_after_pairs_pass(s);
        EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST NAME'", second})) << text;
        EXPECT_EQ(text.find("compnd_absent"), std::string::npos) << text;
        const Structure back = MmcifDocument(text, "w").read_block(0);
        ASSERT_FALSE(back.entities.empty()) << second;
        EXPECT_EQ(back.entities[0].description, "TEST PROTEIN") << text;
        for (const PdbRecord& r : back.extra_pdb_records) EXPECT_NE(r.first, "COMPND") << r.second;
        EXPECT_EQ(record_lines(back, "COMPND"), compnd) << text;
    }
}

/// A value PDB text cannot delimit ("; EC: " inside MOLECULE or the first
/// name, a last name ending in ';') splits when COMPND is parsed back. An
/// unedited COMPND keeps the block's values even when another edit forces
/// the bridge's second pass.
constexpr const char* UNDELIMITABLE_COMPND = R"(data_t
_struct.title 'A TITLE'
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN; EC: 1.1.1.1'
_entity.pdbx_ec 3.3.3.3
loop_
_entity_name_com.entity_id
_entity_name_com.name
1 'FIRST; EC: 2.2.2.2'
1 'SECOND NAME;'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
)";

TEST(Roundtrip, UneditedCompndKeepsUndelimitableValues) {
    const Structure s =
        MmcifDocument(std::string(UNDELIMITABLE_COMPND) + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN; EC: 1.1.1.1") << text;
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST; EC: 2.2.2.2'", "'SECOND NAME;'"}))
        << text;
    EXPECT_EQ(back.entities[0].compnd, s.entities[0].compnd) << text;
    EXPECT_EQ(back.entities[0].strand_ids, s.entities[0].strand_ids) << text;
    // Restored, the family is typed again: no passthrough copy of its records
    // and no flag saying the title has no MOLECULE.
    for (const PdbRecord& r : back.extra_pdb_records) EXPECT_NE(r.first, "COMPND") << r.second;
    EXPECT_EQ(text.find("pdb_title_without_molecule"), std::string::npos) << text;
    EXPECT_EQ(text.find("compnd_absent"), std::string::npos) << text;
}

/// The SOURCE counterpart: a SOURCE-mapped value holding
/// "; EXPRESSION_SYSTEM: " keeps the block's value while SOURCE is unedited.
constexpr const char* UNDELIMITABLE_SOURCE = R"(data_t
_entity.id 1
_entity.type polymer
_entity.src_method man
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
_entity_src_gen.entity_id 1
_entity_src_gen.pdbx_src_id 1
_entity_src_gen.pdbx_gene_src_scientific_name 'HOMO SAPIENS; EXPRESSION_SYSTEM: X'
)";

/// Scientific names of entity 1's `_entity_src_gen` rows in \p text as oeio's
/// mmCIF writer printed them.
std::vector<std::string> written_scientific_names(const std::string& text) {
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "w");
    gemmi::cif::Block block = doc.blocks.at(0);
    std::vector<std::string> names;
    for (const auto& row : block.find("_entity_src_gen.", {"entity_id", "pdbx_gene_src_scientific_name"})) {
        if (row[0] == "1") names.push_back(row[1]);
    }
    return names;
}

TEST(Roundtrip, UneditedSourceKeepsUndelimitableValues) {
    const Structure s =
        MmcifDocument(std::string(UNDELIMITABLE_SOURCE) + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    const std::string text = written_after_pairs_pass(s);
    EXPECT_EQ(written_scientific_names(text), (std::vector<std::string>{"'HOMO SAPIENS; EXPRESSION_SYSTEM: X'"}))
        << text;
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].source, s.entities[0].source) << text;
    for (const PdbRecord& r : back.extra_pdb_records) EXPECT_NE(r.first, "SOURCE") << r.second;
}

/// Passthrough records of \p s with \p tag.
std::vector<PdbRecord> passthrough_records(const Structure& s, const std::string& tag) {
    std::vector<PdbRecord> out;
    for (const PdbRecord& r : s.extra_pdb_records) {
        if (r.first.substr(0, r.first.find_last_not_of(' ') + 1) == tag) out.push_back(r);
    }
    return out;
}

/// COMPND and SOURCE as free text, which the codec cannot decode.
constexpr const char* FREE_TEXT_COMPND_SOURCE = R"(HEADER    TEST STRUCTURE                          01-JAN-20   9ZZZ
COMPND    LYSOZYME FROM AN OLDER PROGRAM
SOURCE    HEN EGG WHITE
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
END
)";

/// A family the block holds as passthrough records is unedited too: the
/// pairs pass keeps its records.
TEST(Roundtrip, UneditedPassthroughFamiliesSurviveThePairsPass) {
    const Structure s = structure_via_mmcif("free_text_families.pdb", FREE_TEXT_COMPND_SOURCE);
    for (const std::string tag : {"COMPND", "SOURCE"}) ASSERT_EQ(passthrough_records(s, tag).size(), 1u) << tag;
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    for (const std::string tag : {"COMPND", "SOURCE"}) {
        EXPECT_EQ(passthrough_records(back, tag), passthrough_records(s, tag)) << text;
        EXPECT_EQ(record_lines(back, tag), record_lines(s, tag)) << text;
    }
}

/// A block whose COMPND is passthrough text only (compnd_absent, so entity
/// 1 has no COMPND tokens) and whose `_entity.pdbx_description` and
/// `_entity_poly.pdbx_strand_id` (A,C; the atoms are on chain A only) no
/// COMPND token carries.
constexpr const char* PASSTHROUGH_ONLY_COMPND = R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A,C
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)";

/// An unedited passthrough-only COMPND keeps the block's polymer description
/// and strand ids through the pairs pass, which cleared them, and still
/// renders exactly its passthrough record.
TEST(Roundtrip, UneditedPassthroughCompndKeepsDescriptionAndStrandIds) {
    const Structure s =
        MmcifDocument(std::string(PASSTHROUGH_ONLY_COMPND) + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.entities[0].compnd.empty());
    ASSERT_EQ(s.entities[0].description, "TEST PROTEIN");
    ASSERT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "C"}));
    ASSERT_EQ(passthrough_records(s, "COMPND").size(), 1u);
    const std::vector<std::string> compnd = record_lines(s, "COMPND");
    ASSERT_EQ(compnd.size(), 1u);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN") << text;
    EXPECT_EQ(back.entities[0].strand_ids, (std::vector<std::string>{"A", "C"})) << text;
    EXPECT_TRUE(back.entities[0].compnd.empty()) << text;
    EXPECT_EQ(passthrough_records(back, "COMPND"), passthrough_records(s, "COMPND")) << text;
    EXPECT_EQ(record_lines(back, "COMPND"), compnd) << text;
}

/// A passthrough-only COMPND block whose sequenced polymer entity 1 has the
/// strand ids \p strands (atoms on chain A only), so the PDB view has one
/// SEQRES block per strand.
std::string passthrough_compnd_with_seqres(const std::string& strands) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id )") + strands + R"(
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)" + oeio::test::MINIMAL_ATOMS;
}

/// The COMPND family carries no strand ids for a tokenless entity, so it
/// being unedited says nothing about them: a polymer whose atoms and SEQRES
/// the caller moved from chain A to chain B is written on chain B alone, not
/// with the block's chain A as well.
TEST(Roundtrip, PassthroughCompndPolymerMovedToAnotherChainKeepsOnlyTheNewChain) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A"), "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.entities[0].compnd.empty());
    ASSERT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A"}));
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"}));

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetChainID('B');
        OEChem::OEAtomSetResidue(atom, r);
    }
    std::vector<std::pair<std::string, std::string>> pairs;
    bool moved = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES" && value.compare(0, 6, "   1 A") == 0) {
            value[5] = 'B';
            moved = true;
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    ASSERT_TRUE(moved);
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);

    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (std::vector<std::string>{"B"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 B    1  GLY"})) << text;
    // The unedited family still renders as before, description included.
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN") << text;
    EXPECT_EQ(record_lines(back, "COMPND"), record_lines(s, "COMPND")) << text;
}

/// SEQRES names every chain of a sequenced entity, so a chain the caller
/// dropped from SEQRES stays dropped, though the block listed it and the
/// passthrough-only COMPND is unedited.
TEST(Roundtrip, PassthroughCompndDroppedSeqresChainStaysDropped) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A,C"), "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.entities[0].compnd.empty());
    ASSERT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "C"}));
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 A    1  GLY", "SEQRES   1 C    1  GLY"}));

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    bool dropped = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        const std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES" && value.compare(0, 6, "   1 C") == 0) {
            dropped = true;
            continue;
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    ASSERT_TRUE(dropped);
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);

    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (std::vector<std::string>{"A"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"})) << text;
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN") << text;
}

/// A passthrough-only COMPND block whose unsequenced polymer entity 1 has the
/// strand ids \p strands, with atoms on chain A only (spec 10.3).
std::string passthrough_compnd_unsequenced(const std::string& strands) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id )") + strands + R"(
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)" + oeio::test::MINIMAL_ATOMS;
}

/// The strand ids written after entity 1's GLY atoms move from chain A to
/// chain C in the molecule, with pass 2 forced by an added pair when
/// \p force_pass2, and with the block's `_oeio_entity_atom_chains` removed
/// first when \p strip_record (a block 0.7.2 wrote).
std::vector<std::string> strands_after_moving_a_to_c(const std::string& strands, bool force_pass2,
                                                     bool strip_record = false) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced(strands), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetChainID('C');
        OEChem::OEAtomSetResidue(atom, r);
    }
    if (strip_record) {
        std::istringstream in(OEChem::OEGetMMCIFData(mol));
        std::string kept, line;
        while (std::getline(in, line)) {
            if (line.find("_oeio_entity_atom_chains") == std::string::npos) kept += line + "\n";
        }
        OEChem::OESetMMCIFData(mol, kept);
    }
    if (force_pass2) OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_FALSE(back.entities.empty()) << text;
    return back.entities.empty() ? std::vector<std::string>{} : back.entities[0].strand_ids;
}

using Strands = std::vector<std::string>;

/// Nothing but the block names a tokenless unsequenced entity's atomless
/// strands, so the recorded atom chains tell a move from an unedited list:
/// atoms moved from A to C leave C alone, with or without another edit.
TEST(Roundtrip, TokenlessUnsequencedMovedBetweenListedChainsKeepsTheNewChain) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/true), (Strands{"C"}));
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/false), (Strands{"C"}));
}

/// A strand that was atomless when the block was written stays listed.
TEST(Roundtrip, TokenlessUnsequencedMoveKeepsAtomlessStrands) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C,D", /*force_pass2=*/true), (Strands{"C", "D"}));
    EXPECT_EQ(strands_after_moving_a_to_c("A,C,D", /*force_pass2=*/false), (Strands{"C", "D"}));
}

/// An unedited entity keeps the block's list, atomless strand included.
TEST(Roundtrip, TokenlessUnsequencedUneditedKeepsTheListedChains) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced("A,C"), "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A", "C"})) << text;
}

/// Atoms on an author chain the block does not list (listed A, atoms on B)
/// are unedited, so the list stays: only a chain that newly holds atoms is added.
TEST(Roundtrip, TokenlessUnsequencedUnlistedAtomChainKeepsTheListedChains) {
    std::string text = passthrough_compnd_unsequenced("A");
    for (const char* row : {"? 5 GLY A N ", "? 5 GLY A CA"}) {
        const std::string from = row;
        std::string to = from;
        to[8] = 'B';
        const std::size_t at = text.find(from);
        ASSERT_NE(at, std::string::npos);
        text.replace(at, from.size(), to);
    }
    const Structure s = MmcifDocument(text, "t").read_block(0);

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const Structure unforced = MmcifDocument(write_blocks({record_of(mol)}), "w").read_block(0);
    ASSERT_FALSE(unforced.entities.empty());
    EXPECT_EQ(unforced.entities[0].strand_ids, (Strands{"A"}));

    const std::string forced_text = written_after_pairs_pass(s);
    const Structure forced = MmcifDocument(forced_text, "w").read_block(0);
    ASSERT_FALSE(forced.entities.empty()) << forced_text;
    EXPECT_EQ(forced.entities[0].strand_ids, (Strands{"A"})) << forced_text;
}

/// A block without the record, as 0.7.2 wrote it, keeps the earlier result.
TEST(Roundtrip, TokenlessUnsequencedWithoutRecordKeepsEarlierBehaviour) {
    EXPECT_EQ(strands_after_moving_a_to_c("A,C", /*force_pass2=*/true, /*strip_record=*/true),
              (Strands{"A", "C"}));
}

/// A molecule written to mmCIF by from_oemol and converted back has no label
/// ids in its residues (the block only records that they are derived), so the
/// entity a recorded atom chain belongs to is unknown until they are derived
/// again. After an edit that leaves the derivation stale, the one tokenless
/// unsequenced polymer entity must stay one entity with the strand ids of the
/// chain holding its atoms.
TEST(Roundtrip, TokenlessUnsequencedUnlabelledMoleculeKeepsOneEntity) {
    // A PDB-origin record (so its label ids are derived, not on the residues)
    // whose COMPND passes through, with no SEQRES. The polymer entity gets the
    // strand list another program would have written for it.
    Record r = record_of_pdb("unlabelled_tokenless.pdb", het_test_pdb("COMPND    LYSOZYME FROM AN OLDER PROGRAM\n"));
    const auto polymer = std::find_if(r.structure.entities.begin(), r.structure.entities.end(),
                                      [](const Entity& e) { return e.type == "polymer"; });
    ASSERT_NE(polymer, r.structure.entities.end());
    polymer->polymer_type = "polypeptide(L)";
    polymer->strand_ids = {"A"};
    const std::string written = write_blocks({r});
    ASSERT_NE(written.find("_oeio_structure.labels_derived"), std::string::npos) << written;
    ASSERT_NE(written.find("_entity_poly.pdbx_strand_id"), std::string::npos) << written;
    const Structure s = MmcifDocument(written, "u").read_block(0);

    // A residue-number edit leaves labels_derived stale.
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    // The block kept with the molecule (atom-free) carries the atom chains.
    const std::string block = OEChem::OEGetMMCIFData(mol);
    ASSERT_NE(block.find("_oeio_entity_atom_chains"), std::string::npos) << block;
    ASSERT_NE(block.find("_oeio_structure.labels_derived"), std::string::npos) << block;
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res = OEChem::OEAtomGetResidue(atom);
        if (std::string(res.GetName()) != "GLY") continue;
        res.SetResidueNumber(7);
        OEChem::OEAtomSetResidue(atom, res);
    }
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    int polymers = 0;
    for (const Entity& e : back.entities) {
        if (e.type != "polymer") continue;
        ++polymers;
        EXPECT_EQ(e.strand_ids, (Strands{"A"})) << text;
    }
    EXPECT_EQ(polymers, 1) << text;
}

/// One recorded tokenless unsequenced polymer entity (1, GLY on chain A) and a
/// second polymer entity (2, ALA on chain B). When only entity 1's residues
/// lose their label ids, the molecule is still partly labelled and entity 1's
/// chain membership is unknown: the earlier behaviour must keep one entity per
/// block entity and entity 1's strand ids.
TEST(Roundtrip, TokenlessUnsequencedPartlyUnlabelledMoleculeKeepsOneEntity) {
    const std::string block = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 polymer 'OTHER PROTEIN'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
2 'polypeptide(L)' B
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1
ATOM 2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 5 GLY A CA 1
ATOM 3 N N  . ALA B 2 1 ? 9.000 0.000 0.000 1.00 10.00 ? 6 ALA B N  1
ATOM 4 C CA . ALA B 2 1 ? 10.458 0.000 0.000 1.00 10.00 ? 6 ALA B CA 1
)");
    const Structure s = MmcifDocument(block, "t").read_block(0);
    const auto polymer_count = [](const Structure& st) {
        return std::count_if(st.entities.begin(), st.entities.end(),
                             [](const Entity& e) { return e.type == "polymer"; });
    };
    ASSERT_EQ(polymer_count(s), 2);

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    ASSERT_NE(std::string(OEChem::OEGetMMCIFData(mol)).find("_oeio_entity_atom_chains"), std::string::npos);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res = OEChem::OEAtomGetResidue(atom);
        if (std::string(res.GetName()) != "GLY") continue;
        res.SetEntityID("");
        OEChem::OEAtomSetResidue(atom, res);
    }
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(polymer_count(back), 2) << text;
    const auto first = std::find_if(back.entities.begin(), back.entities.end(),
                                    [](const Entity& e) { return e.id == "1"; });
    ASSERT_NE(first, back.entities.end()) << text;
    EXPECT_EQ(first->strand_ids, (Strands{"A"})) << text;
}

/// The atom_site loop of MINIMAL_ATOMS, with the rows \p rows.
std::string atom_site_with(const std::string& rows) {
    return R"(loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
)" + rows;
}

const char* const PASSTHROUGH_COMPND = R"(_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)";

/// A sequenced tokenless entity with no atoms: SEQRES must still find it on
/// pass 2, so it keeps its sequence and no new entity takes its chain.
TEST(Roundtrip, AtomlessTokenlessEntityKeepsItsSequence) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
)") + PASSTHROUGH_COMPND +
                            atom_site_with("HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    const auto polymers = std::count_if(back.entities.begin(), back.entities.end(),
                                        [](const Entity& e) { return e.type == "polymer"; });
    EXPECT_EQ(polymers, 1) << text;
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].id, "1") << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A"})) << text;
}

/// The same fixture once every atom is deleted: the molecule has no residues,
/// so none lacks label ids and the entity still finds its chain on pass 2
/// instead of a second entity taking the SEQRES chain.
TEST(Roundtrip, AtomlessTokenlessEntityWithoutAnyAtomsKeepsItsSequence) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
)") + PASSTHROUGH_COMPND +
                            atom_site_with("HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    // The reader cannot produce an atom-free model, so delete the atoms here.
    std::vector<OEChem::OEAtomBase*> atoms;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) atoms.push_back(&*a);
    for (OEChem::OEAtomBase* a : atoms) mol.DeleteAtom(a);
    ASSERT_EQ(mol.NumAtoms(), 0u);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    // A block with no atoms has no coordinate block, so the reader cannot take
    // it back; the entity, strand and sequence rows are checked in the text.
    EXPECT_NE(text.find("\n1 polymer 'TEST PROTEIN'\n"), std::string::npos) << text;
    EXPECT_NE(text.find("_entity_poly.pdbx_strand_id A\n"), std::string::npos) << text;
    EXPECT_NE(text.find("_entity_poly_seq.entity_id 1\n"), std::string::npos) << text;
    EXPECT_EQ(text.find("3 polymer"), std::string::npos) << text;
    EXPECT_EQ(text.find("\n3 "), std::string::npos) << text;
}

/// The same entity next to a polymer that holds atoms: SEQRES used to pass
/// through as text, and both entities lost their sequences.
TEST(Roundtrip, AtomlessTokenlessEntityBesidePolymerKeepsBothSequences) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
3 polymer OTHER
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
3 'polypeptide(L)' B
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
3 1 ALA
)") + PASSTHROUGH_COMPND +
                            atom_site_with("ATOM   2 N N  . ALA C 3 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA B N  1\n"
                                           "HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    std::map<std::string, std::vector<std::string>> sequences;
    for (const Entity& e : back.entities) {
        if (e.type == "polymer") sequences[e.id] = e.sequence;
    }
    EXPECT_EQ(sequences, (std::map<std::string, std::vector<std::string>>{{"1", {"GLY"}}, {"3", {"ALA"}}})) << text;
}

/// An entity listed A,C with atoms only on A keeps its sequence and both
/// chains through pass 2.
TEST(Roundtrip, TokenlessEntityWithAtomlessSeqresStrandKeepsItsSequence) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A,C"), "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 A    1  GLY", "SEQRES   1 C    1  GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A", "C"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), record_lines(s, "SEQRES")) << text;
}

/// The pass-2 seed that gives a tokenless sequenced entity its SEQRES-only
/// atomless chains needs every residue's entity membership. With one residue
/// lacking label ids, the molecule is partly labelled, so the earlier seed
/// (the chains holding the entity's atoms) must apply and chain C stays out.
TEST(Roundtrip, PartlyUnlabelledMoleculeKeepsTheEarlierSeqresSeed) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
3 polymer OTHER
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A,C
3 'polypeptide(L)' B
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
3 1 ALA
)") + PASSTHROUGH_COMPND +
                            atom_site_with("ATOM 1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1\n"
                                           "ATOM 2 N N  . ALA B 3 1 ? 9.000 0.000 0.000 1.00 10.00 ? 6 ALA B N  1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 A    1  GLY", "SEQRES   1 B    1  ALA", "SEQRES   1 C    1  GLY"}));

    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue res = OEChem::OEAtomGetResidue(atom);
        if (std::string(res.GetName()) != "ALA") continue;
        res.SetEntityID("");
        OEChem::OEAtomSetResidue(atom, res);
    }
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    const auto first = std::find_if(back.entities.begin(), back.entities.end(),
                                    [](const Entity& e) { return e.id == "1"; });
    ASSERT_NE(first, back.entities.end()) << text;
    // The earlier seed leaves chain C without an entity, so SEQRES stays
    // passthrough text and the entity keeps the block's strands but no
    // sequence; the full seed would have typed the sequence.
    EXPECT_EQ(first->strand_ids, (Strands{"A", "C"})) << text;
    EXPECT_TRUE(first->sequence.empty()) << text;
}

/// A family the block holds partly typed and partly as passthrough records
/// keeps both through the pairs pass while unedited.
TEST(Roundtrip, UneditedMixedFamiliesKeepTypedAndPassthroughRecords) {
    Structure s = MmcifDocument(two_name_rows("'SECOND NAME'"), "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.extra_pdb_records.empty());
    s.entities[0].source = {{"ORGANISM_SCIENTIFIC", "HOMO SAPIENS"}};
    s.extra_pdb_records = {{"COMPND", "   5 A NOTE FROM ANOTHER PROGRAM"}, {"SOURCE", "   3 ANOTHER NOTE"}};
    const std::vector<std::string> compnd = record_lines(s, "COMPND");
    const std::vector<std::string> source = record_lines(s, "SOURCE");
    ASSERT_EQ(compnd.back(), "COMPND   5 A NOTE FROM ANOTHER PROGRAM");
    ASSERT_EQ(source.back(), "SOURCE   3 ANOTHER NOTE");

    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].description, "TEST PROTEIN") << text;
    EXPECT_EQ(back.entities[0].compnd, s.entities[0].compnd) << text;
    EXPECT_EQ(back.entities[0].source, s.entities[0].source) << text;
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST NAME'", "'SECOND NAME'"})) << text;
    EXPECT_EQ(record_lines(back, "COMPND"), compnd) << text;
    EXPECT_EQ(record_lines(back, "SOURCE"), source) << text;
}

/// \p s through OEMol and back, with \p added appended to the molecule's
/// \p tag (COMPND or SOURCE) records: each string is one continuation line's
/// text, numbered after the family's existing lines. This edits that family
/// alone and forces the bridge's second pass.
Structure after_family_extended(const Structure& s, const std::string& tag, const std::vector<std::string>& added) {
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        pairs.emplace_back(p->GetTag(), p->GetValue());
    }
    std::size_t last = pairs.size(), count = 0;
    for (std::size_t i = 0; i < pairs.size(); ++i) {
        if (pairs[i].first.substr(0, pairs[i].first.find_last_not_of(' ') + 1) != tag) continue;
        last = i;
        ++count;
    }
    std::vector<std::pair<std::string, std::string>> lines;
    for (const std::string& text : added) {
        ++count;
        lines.emplace_back(tag, count == 1 ? "    " + text : " " + rjust(std::to_string(count), 3) + " " + text);
    }
    if (last == pairs.size()) {
        pairs.insert(pairs.end(), lines.begin(), lines.end());
    } else {
        // The family's last token now has a successor, so it takes the ';'.
        std::string& value = pairs[last].second;
        value = value.substr(0, value.find_last_not_of(' ') + 1) + ";";
        pairs.insert(pairs.begin() + static_cast<std::ptrdiff_t>(last) + 1, lines.begin(), lines.end());
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [t, value] : pairs) OEChem::OEAddPDBData(mol, t, value);
    return from_oemol(mol);
}

const Entity* entity_with_id(const Structure& s, const std::string& id) {
    for (const Entity& e : s.entities) {
        if (e.id == id) return &e;
    }
    return nullptr;
}

/// An edited COMPND that adds an entity edits only COMPND: the unedited
/// SOURCE keeps the block's values for the entities the block had, and
/// renders no block for the new one.
TEST(Roundtrip, UneditedSourceKeepsValuesWhenCompndAddsAnEntity) {
    const Structure s =
        MmcifDocument(std::string(UNDELIMITABLE_SOURCE) + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_EQ(entity_with_id(s, "3"), nullptr);
    const Structure t = after_family_extended(s, "COMPND", {"MOL_ID: 3;", "MOLECULE: NEW PART"});
    const Entity* added = entity_with_id(t, "3");
    ASSERT_NE(added, nullptr);
    EXPECT_EQ(added->compnd, (std::vector<SpecToken>{{"MOLECULE", "NEW PART"}}));
    EXPECT_TRUE(added->source.empty());
    const Entity* kept = entity_with_id(t, "1");
    ASSERT_NE(kept, nullptr);
    EXPECT_EQ(kept->source, s.entities[0].source);
    EXPECT_EQ(record_lines(t, "SOURCE"), record_lines(s, "SOURCE"));
    EXPECT_TRUE(passthrough_records(t, "SOURCE").empty());

    const std::string text = write_blocks({{t, "edited"}});
    EXPECT_EQ(written_scientific_names(text), (std::vector<std::string>{"'HOMO SAPIENS; EXPRESSION_SYSTEM: X'"}))
        << text;
}

/// The reverse: an edited SOURCE that adds an entity leaves the unedited
/// COMPND with the block's values, and COMPND renders no block for the new
/// entity.
TEST(Roundtrip, UneditedCompndKeepsValuesWhenSourceAddsAnEntity) {
    const Structure s =
        MmcifDocument(std::string(UNDELIMITABLE_COMPND) + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_EQ(entity_with_id(s, "3"), nullptr);
    ASSERT_TRUE(record_lines(s, "SOURCE").empty());
    const Structure t = after_family_extended(s, "SOURCE", {"MOL_ID: 3;", "ORGANISM_SCIENTIFIC: MUS MUSCULUS"});
    const Entity* added = entity_with_id(t, "3");
    ASSERT_NE(added, nullptr);
    EXPECT_EQ(added->source, (std::vector<SpecToken>{{"ORGANISM_SCIENTIFIC", "MUS MUSCULUS"}}));
    EXPECT_TRUE(added->compnd.empty());
    const Entity* kept = entity_with_id(t, "1");
    ASSERT_NE(kept, nullptr);
    EXPECT_EQ(kept->description, "TEST PROTEIN; EC: 1.1.1.1");
    EXPECT_EQ(kept->compnd, s.entities[0].compnd);
    EXPECT_EQ(kept->strand_ids, s.entities[0].strand_ids);
    EXPECT_EQ(record_lines(t, "COMPND"), record_lines(s, "COMPND"));
    EXPECT_TRUE(passthrough_records(t, "COMPND").empty());

    const std::string text = write_blocks({{t, "edited"}});
    EXPECT_EQ(written_name_rows(text), (std::vector<std::string>{"'FIRST; EC: 2.2.2.2'", "'SECOND NAME;'"}))
        << text;
}

/// A passthrough family whose text names an entity the block lacks can
/// decode on the pairs pass, which creates that entity. The block has no
/// typed value for it, so the family keeps what the pass parsed and renders
/// its records once, not typed and passed through both.
TEST(Roundtrip, UneditedPassthroughFamilyNamingANewEntityRendersOnce) {
    Structure s = MmcifDocument(two_name_rows("'SECOND NAME'"), "t").read_block(0);
    ASSERT_EQ(entity_with_id(s, "3"), nullptr);
    s.extra_pdb_records = {{"SOURCE", "    MOL_ID: 3;"}, {"SOURCE", "   2 ORGANISM_SCIENTIFIC: MUS MUSCULUS"}};
    const std::vector<std::string> source = record_lines(s, "SOURCE");
    ASSERT_EQ(source.size(), 2u);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const Structure t = from_oemol(mol);
    EXPECT_EQ(record_lines(t, "SOURCE"), source);
}

/// FORMUL numbers a program chose, not the wwPDB numbering (EDO would be 2).
constexpr const char* NUMBERED_FORMUL = "HET    EDO  A 101       4\n"
                                        "HETNAM     EDO 1,2-ETHANEDIOL\n"
                                        "FORMUL   7  EDO    C2 H6 O2\n"
                                        "FORMUL   9  HOH   *2(H2 O)\n";

TEST(Roundtrip, Lossless_FormulNumbers) {
    const std::string via = expect_lossless_text("formul_numbers.pdb", het_water_pdb(NUMBERED_FORMUL));
    EXPECT_EQ(lines_starting(via, "FORMUL"),
              (std::vector<std::string>{"FORMUL   7  EDO    C2 H6 O2", "FORMUL   9  HOH   *2(H2 O)"}))
        << via;
}

TEST(Roundtrip, Lossless_FormulNumbersEdited) {
    Structure s = structure_via_mmcif("formul_numbers_edit.pdb", het_water_pdb(NUMBERED_FORMUL));
    Component* edo = component_named(s, "EDO");
    ASSERT_NE(edo, nullptr);
    EXPECT_EQ(edo->formul_number, 7);
    edo->formul_number = 5;
    EXPECT_EQ(record_lines(s, "FORMUL"),
              (std::vector<std::string>{"FORMUL   5  EDO    C2 H6 O2", "FORMUL   9  HOH   *2(H2 O)"}));
}

constexpr const char* TITLE_ONLY = "TITLE     A TITLE WITHOUT ANY COMPND RECORD\n";

/// No COMPND is gained, and the molecule's title is the one OEChem's PDB
/// reader gives the same file.
TEST(Roundtrip, Lossless_TitleWithoutCompnd) {
    const std::string text = het_test_pdb(TITLE_ONLY);
    const std::string via = expect_lossless_text("title_only.pdb", text);
    EXPECT_TRUE(lines_starting(via, "COMPND").empty()) << via;

    const std::string path = ::testing::TempDir() + "title_only_title.pdb";
    {
        std::ofstream out(path);
        out << text;
    }
    OEChem::OEGraphMol oechem;
    {
        OEChem::oemolistream ifs(path);
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, oechem));
    }
    std::remove(path.c_str());
    const Structure s = structure_via_mmcif("title_only_oeio.pdb", text);
    OEChem::OEGraphMol back;
    to_oemol(s, 0, back);
    EXPECT_EQ(std::string(back.GetTitle()), std::string(oechem.GetTitle()));
}

TEST(Roundtrip, Lossless_TitleWithoutCompndEdited) {
    Structure s = structure_via_mmcif("title_only_edit.pdb", het_test_pdb(TITLE_ONLY));
    s.meta.title = "AN EDITED TITLE";
    EXPECT_EQ(record_lines(s, "TITLE"), (std::vector<std::string>{"TITLE     AN EDITED TITLE"}));
    EXPECT_TRUE(record_lines(s, "COMPND").empty());
    OEChem::OEGraphMol untitled;
    to_oemol(s, 0, untitled);
    EXPECT_EQ(std::string(untitled.GetTitle()), "");

    // Adding a COMPND MOLECULE names the record, as OEChem's reader would.
    const auto polymer = std::find_if(s.entities.begin(), s.entities.end(),
                                      [](const Entity& e) { return lower(e.type) == "polymer"; });
    ASSERT_NE(polymer, s.entities.end());
    polymer->compnd = {{"MOLECULE", "AN ADDED PROTEIN"}};
    EXPECT_EQ(record_lines(s, "COMPND"), (std::vector<std::string>{"COMPND    MOL_ID: 1;",
                                                                    "COMPND   2 MOLECULE: AN ADDED PROTEIN"}));
    OEChem::OEGraphMol named;
    to_oemol(s, 0, named);
    EXPECT_EQ(std::string(named.GetTitle()), "AN ADDED PROTEIN");
}

/// Two incomplete MTRIX sets whose rows interleave by serial, then a
/// complete one the codec decodes.
constexpr const char* INTERLEAVED_MTRIX = "MTRIX1   1  1.000000  0.000000  0.000000        0.00000    1\n"
                                          "MTRIX1   2  0.000000  1.000000  0.000000        1.00000    1\n"
                                          "MTRIX2   1  0.000000  1.000000  0.000000        0.00000    1\n"
                                          "MTRIX2   2  1.000000  0.000000  0.000000        2.00000    1\n"
                                          "MTRIX1   3  1.000000  0.000000  0.000000        3.00000    1\n"
                                          "MTRIX2   3  0.000000  1.000000  0.000000        3.00000    1\n"
                                          "MTRIX3   3  0.000000  0.000000  1.000000        3.00000    1\n";

TEST(Roundtrip, Lossless_InterleavedIncompleteMtrix) {
    const std::string via =
        expect_lossless_text("interleaved_mtrix.pdb", het_test_pdb(std::string(EDO_HET) + INTERLEAVED_MTRIX));
    const std::vector<std::string> mtrix = lines_starting(via, "MTRIX");
    ASSERT_EQ(mtrix.size(), 7u) << via;
    EXPECT_EQ(mtrix[1].substr(0, 10), "MTRIX1   2");
    EXPECT_EQ(mtrix[2].substr(0, 10), "MTRIX2   1");
}

/// The decoded set follows an edit; the incomplete ones keep their order.
TEST(Roundtrip, Lossless_InterleavedIncompleteMtrixEdited) {
    Structure s = structure_via_mmcif("interleaved_mtrix_edit.pdb",
                                      het_test_pdb(std::string(EDO_HET) + INTERLEAVED_MTRIX));
    ASSERT_EQ(s.crystal.ncs.size(), 1u);
    s.crystal.ncs[0].op.t[0] = 4.0;
    const std::vector<std::string> mtrix = record_lines(s, "MTRIX1");
    ASSERT_EQ(mtrix.size(), 3u);
    EXPECT_EQ(mtrix[0].substr(0, 10), "MTRIX1   1");
    EXPECT_EQ(mtrix[1].substr(0, 10), "MTRIX1   2");
    EXPECT_EQ(mtrix[2], "MTRIX1   3  1.000000  0.000000  0.000000        4.00000    1");
    const std::vector<std::string> all = [&] {
        std::vector<std::string> out;
        for (const PdbRecord& r : to_pdb_records(s)) {
            if (r.first.compare(0, 5, "MTRIX") == 0) out.push_back(join_line(r).substr(0, 10));
        }
        return out;
    }();
    EXPECT_EQ(all, (std::vector<std::string>{"MTRIX1   1", "MTRIX1   2", "MTRIX2   1", "MTRIX2   2",
                                             "MTRIX1   3", "MTRIX2   3", "MTRIX3   3"}));
}

/// MODEL, ATOM, HETATM, TER and ENDMDL lines, right-trimmed.
std::string coordinate_section(const std::string& pdb_text) {
    std::istringstream in(pdb_text);
    std::string line, out;
    while (std::getline(in, line)) {
        const std::string tag = line.substr(0, 6);
        if (tag == "MODEL " || tag == "ATOM  " || tag == "HETATM" || tag == "TER   " || tag == "ENDMDL") {
            line.erase(line.find_last_not_of(' ') + 1);
            out += line + "\n";
        }
    }
    return out;
}

/// The plan's TER assumption on its own: OEChem's PDB writer places TER
/// records from fragment-number changes, which to_oemol restores from the
/// segments. Lossless_* compare the same lines among all others.
void expect_same_coordinate_section(const std::string& file) {
    const std::string path = fixture_path(file);
    const std::string expected = coordinate_section(oechem_pdb_to_pdb(path));
    ASSERT_NE(expected.find("TER"), std::string::npos);
    EXPECT_EQ(coordinate_section(pdb_via_oeio_mmcif(path)), expected);
}

TEST(Roundtrip, TerPlacement_Htb) { expect_same_coordinate_section("3htb.pdb.gz"); }
TEST(Roundtrip, TerPlacement_L2y) { expect_same_coordinate_section("1l2y.pdb.gz"); }

// --- layouts of non-wwPDB writers ----------------------------------------------------------

/// A protein residue and a ligand without chain ids and with no TER between
/// them, as modelling programs write.
constexpr const char* BLANK_CHAINS = R"(ATOM      1  N   ALA     1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA     1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA     1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA     1       1.251   2.390   0.000  1.00  0.00           O
HETATM    5  C1  LIG     2       5.000   5.000   5.000  1.00  0.00           C
HETATM    6  O1  LIG     2       6.200   5.000   5.000  1.00  0.00           O
END
)";

TEST(Roundtrip, Lossless_BlankChainIds) {
    const std::string via = expect_lossless_text("blank_chains.pdb", BLANK_CHAINS);
    for (const std::string& line : lines_starting(via, "ATOM"))
        EXPECT_EQ(line.substr(21, 1), " ") << line;
    for (const std::string& line : lines_starting(via, "HETATM"))
        EXPECT_EQ(line.substr(21, 1), " ") << line;
}

/// MOE's layout: a chain, then a ligand without a chain id that no HET
/// record describes.
constexpr const char* MOE_LIGAND = R"(CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
HETATM    6  C1  LIG   901       6.000   0.000   0.000  1.00 20.00           C
HETATM    7  O1  LIG   901       6.000   1.430   0.000  1.00 20.00           O
HETATM    8  C2  LIG   901       7.520   0.000   0.000  1.00 20.00           C
END
)";

TEST(Roundtrip, Lossless_BlankChainLigandWithHetAbsent) {
    const std::string via = expect_lossless_text("moe_ligand.pdb", MOE_LIGAND);
    EXPECT_TRUE(lines_starting(via, "HET   ").empty()) << via;
    for (const std::string& line : lines_starting(via, "HETATM"))
        EXPECT_EQ(line.substr(21, 1), " ") << line;
}

/// Phenix's layout: a metal of the chain written after its last residue,
/// and the chain's TER after the metal.
constexpr const char* PHENIX_TER = R"(CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY B 427       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY B 427       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY B 427       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY B 427       1.251   2.390   0.000  1.00 10.00           O
ATOM      5  N   ASP B 428       3.300   1.600   0.000  1.00 10.00           N
ATOM      6  CA  ASP B 428       4.000   2.900   0.000  1.00 10.00           C
ATOM      7  C   ASP B 428       5.500   2.700   0.000  1.00 10.00           C
ATOM      8  O   ASP B 428       6.000   1.600   0.000  1.00 10.00           O
HETATM    9 ZN    ZN B3999      12.000  12.000  12.000  1.00 30.00          ZN
TER      10       ZN B3999
END
)";

TEST(Roundtrip, Lossless_PhenixTerAfterHetatm) {
    const std::string via = expect_lossless_text("phenix_ter.pdb", PHENIX_TER);
    const std::string coords = coordinate_section(via);
    EXPECT_LT(coords.find("ZN B3999"), coords.find("TER")) << via;
}

/// A chain ending in an NME cap written as HETATM, then the chain's TER and
/// a water.
constexpr const char* HETATM_CAP = R"(CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
HETATM    5  N   NME A   2       3.300   1.600   0.000  1.00 10.00           N
HETATM    6  C   NME A   2       4.000   2.900   0.000  1.00 10.00           C
TER       7      NME A   2
HETATM    8  O   HOH A 101      10.000  10.000  10.000  1.00 30.00           O
END
)";

TEST(Roundtrip, Lossless_HetatmCapStaysInChain) {
    const std::string via = expect_lossless_text("hetatm_cap.pdb", HETATM_CAP);
    const std::string coords = coordinate_section(via);
    EXPECT_LT(coords.find("NME A   2"), coords.find("TER")) << via;
    EXPECT_LT(coords.find("TER"), coords.find("HOH")) << via;
}

/// Phenix real_space_refine output: a unit cell and atoms, no COMPND or
/// TITLE to name the record.
constexpr const char* PAIRS_WITHOUT_TITLE = R"(CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
END
)";

TEST(Roundtrip, Lossless_PairsWithoutCompndOrTitle) {
    const std::string via = expect_lossless_text("pairs_without_title.pdb", PAIRS_WITHOUT_TITLE);
    EXPECT_TRUE(lines_starting(via, "COMPND").empty()) << via;
}

/// A HEADER with an id code, a unit cell and atoms: OEChem's PDB reader gives
/// no title, while the mmCIF reader would title the record from `_entry.id`.
constexpr const char* HEADER_PAIRS_WITHOUT_TITLE =
    R"(HEADER    TEST STRUCTURE                          01-JAN-20   1ABC
CRYST1   40.000   50.000   60.000  90.00  90.00  90.00 P 1           1
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
END
)";

TEST(Roundtrip, Lossless_HeaderPairsWithoutCompndOrTitle) {
    const std::string via = expect_lossless_text("header_pairs_without_title.pdb", HEADER_PAIRS_WITHOUT_TITLE);
    EXPECT_TRUE(lines_starting(via, "COMPND").empty()) << via;

    // OEChem's PDB writer prints no COMPND for a title when there is a
    // HEADER, so only the molecule shows a gained title.
    const std::string path = ::testing::TempDir() + "header_pairs_title.pdb";
    {
        std::ofstream out(path);
        out << HEADER_PAIRS_WITHOUT_TITLE;
    }
    OEChem::OEGraphMol oechem;
    {
        OEChem::oemolistream ifs(path);
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, oechem));
    }
    std::remove(path.c_str());
    const Structure s = structure_via_mmcif("header_pairs_oeio.pdb", HEADER_PAIRS_WITHOUT_TITLE);
    OEChem::OEGraphMol back;
    to_oemol(s, 0, back);
    EXPECT_EQ(std::string(back.GetTitle()), std::string(oechem.GetTitle()));
}

// --- Task 25: PDB pairs win over bond-derived connections ---------------------------------

/// Two cysteines whose SG atoms OEChem bonds, in a file with no SSBOND.
constexpr const char* UNLISTED_DISULFIDE = R"(HEADER    TEST                                    01-JAN-20   9ZZW
COMPND    MOL_ID: 1;
COMPND   2 MOLECULE: TEST;
COMPND   3 CHAIN: A
ATOM      1  N   CYS A   1       0.000   0.000   0.000  1.00 20.00           N
ATOM      2  CA  CYS A   1       1.458   0.000   0.000  1.00 20.00           C
ATOM      3  C   CYS A   1       2.009   1.420   0.000  1.00 20.00           C
ATOM      4  O   CYS A   1       1.251   2.390   0.000  1.00 20.00           O
ATOM      5  CB  CYS A   1       1.990  -0.780   1.200  1.00 20.00           C
ATOM      6  SG  CYS A   1       3.800  -0.800   1.200  1.00 20.00           S
ATOM      7  N   CYS A  10       8.000   0.000   0.000  1.00 20.00           N
ATOM      8  CA  CYS A  10       8.000  -1.458   0.000  1.00 20.00           C
ATOM      9  C   CYS A  10       9.420  -2.009   0.000  1.00 20.00           C
ATOM     10  O   CYS A  10      10.390  -1.251   0.000  1.00 20.00           O
ATOM     11  CB  CYS A  10       6.900  -2.000   1.000  1.00 20.00           C
ATOM     12  SG  CYS A  10       5.840  -0.800   1.200  1.00 20.00           S
TER      13      CYS A  10
END
)";

/// The disulfide stays a bond of the molecule; the file gains no SSBOND.
TEST(Roundtrip, Lossless_UnlistedDisulfide) {
    const std::string via = expect_lossless_text("unlisted_disulfide.pdb", UNLISTED_DISULFIDE);
    EXPECT_TRUE(lines_starting(via, "SSBOND").empty()) << via;
}

/// Maestro's Protein Preparation Wizard appends caps after every other atom,
/// so the NME cap of chain A follows chain B, numbered 1, bonded to THR 680
/// through CONECT only.
constexpr const char* MAESTRO_NME_CAP = R"(HEADER    TRANSFERASE                             01-JAN-20   9ZZV
COMPND    MOL_ID: 1;
COMPND   2 MOLECULE: TEST KINASE;
COMPND   3 CHAIN: A, B
ATOM      1  N   GLY A 679      -2.920   0.000   0.000  1.00 20.00           N
ATOM      2  CA  GLY A 679      -1.462   0.000   0.000  1.00 20.00           C
ATOM      3  C   GLY A 679      -0.911   1.420   0.000  1.00 20.00           C
ATOM      4  O   GLY A 679      -1.669   2.390   0.000  1.00 20.00           O
ATOM      5  N   THR A 680       0.411   1.540   0.000  1.00 20.00           N
ATOM      6  CA  THR A 680       1.080   2.840   0.000  1.00 20.00           C
ATOM      7  C   THR A 680       2.590   2.700   0.000  1.00 20.00           C
ATOM      8  O   THR A 680       3.140   1.600   0.000  1.00 20.00           O
ATOM      9  CB  THR A 680       0.650   3.700   1.200  1.00 20.00           C
ATOM     10  OG1 THR A 680      -0.770   3.800   1.200  1.00 20.00           O
ATOM     11  CG2 THR A 680       1.200   5.120   1.200  1.00 20.00           C
TER      12      THR A 680
ATOM     13  N   ALA B   1      20.000   0.000   0.000  1.00 20.00           N
ATOM     14  CA  ALA B   1      21.458   0.000   0.000  1.00 20.00           C
ATOM     15  C   ALA B   1      22.009   1.420   0.000  1.00 20.00           C
ATOM     16  O   ALA B   1      21.251   2.390   0.000  1.00 20.00           O
ATOM     17  CB  ALA B   1      22.000  -0.780   1.200  1.00 20.00           C
TER      18      ALA B   1
HETATM   19  N   NME A   1       3.250   3.850   0.000  1.00 20.00           N
HETATM   20  C   NME A   1       4.700   3.850   0.000  1.00 20.00           C
CONECT    7   19
CONECT   19    7   20
CONECT   20   19
END
)";

/// The cap's peptide bond is not a backbone link of the model (the residues
/// are not neighbours), yet the file gains no LINK for it.
TEST(Roundtrip, Lossless_MaestroNmeCap) {
    const std::string via = expect_lossless_text("maestro_nme_cap.pdb", MAESTRO_NME_CAP);
    EXPECT_TRUE(lines_starting(via, "LINK").empty()) << via;
}

// --- Task 25: residue grouping -------------------------------------------------------------

/// Docking output: two poses share the residue id LIG A 101, each after its
/// own TER, with an EDO between them.
constexpr const char* REPEATED_RESIDUE_ID = R"(HEADER    TEST                                    01-JAN-20   9ZZU
COMPND    MOL_ID: 1;
COMPND   2 MOLECULE: TEST;
COMPND   3 CHAIN: A
ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
HETATM    6  C1  LIG A 101      10.000   0.000   0.000  1.00 20.00           C
HETATM    7  O1  LIG A 101      11.400   0.000   0.000  1.00 20.00           O
TER       8      LIG A 101
HETATM    9  C1  EDO A 102      20.000   0.000   0.000  1.00 20.00           C
HETATM   10  O1  EDO A 102      21.400   0.000   0.000  1.00 20.00           O
TER      11      EDO A 102
HETATM   12  C1  LIG A 101      30.000   0.000   0.000  1.00 20.00           C
HETATM   13  O1  LIG A 101      31.400   0.000   0.000  1.00 20.00           O
TER      14      LIG A 101
END
)";

/// The two LIG residues stay apart, so the EDO stays between them.
TEST(Roundtrip, Lossless_RepeatedResidueIdInOtherSegments) {
    expect_lossless_text("repeated_residue_id.pdb", REPEATED_RESIDUE_ID);
}

/// The layout of wwPDB entry 1AON after each chain's TER: MG 550 before
/// ADP 1 in one segment.
constexpr const char* HET_RESIDUES_OUT_OF_NUMBER_ORDER = R"(HEADER    CHAPERONE                               01-JAN-20   9ZZT
COMPND    MOL_ID: 1;
COMPND   2 MOLECULE: TEST CHAPERONIN;
COMPND   3 CHAIN: A
ATOM      1  N   GLY A   2       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   2       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   2       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   2       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   2
HETATM    6 MG    MG A 550      31.673 -41.439 -20.552  1.00  2.09          MG
HETATM    7  PB  ADP A   1      32.511 -43.953 -18.720  1.00 30.28           P
HETATM    8  O1B ADP A   1      31.212 -43.493 -19.291  1.00 14.00           O
HETATM    9  O2B ADP A   1      32.573 -45.354 -18.259  1.00 15.96           O
HETATM   10  O3B ADP A   1      33.755 -43.410 -19.349  1.00 26.73           O
TER      11      ADP A   1
END
)";

/// OEChem's PDB writer orders the residues of a chain by fragment, then
/// OEResidue::EntityID, then residue number. OEChem's PDB reader leaves
/// EntityID blank, so its own PDB -> PDB writes ADP 1 before MG 550; the
/// label entity ids from_oemol derives (MG before ADP) must stay off the
/// molecule to_oemol builds.
TEST(Roundtrip, Lossless_HetResiduesOutOfNumberOrder) {
    expect_lossless_text("het_residue_order.pdb", HET_RESIDUES_OUT_OF_NUMBER_ORDER);
}

/// The 1AON pattern of a PDB entry whose ADP copies differ (here chain B's
/// lacks O3B), so from_oemol writes the second as component variant ADP1,
/// named after ADP's HETNAM. COMPND and SEQRES name chains A and B.
constexpr const char* PDB_COMPONENT_VARIANT = R"(HEADER    CHAPERONE                               01-JAN-20   9ZZS
COMPND    MOL_ID: 1;
COMPND   2 MOLECULE: TEST CHAPERONIN;
COMPND   3 CHAIN: A, B
SEQRES   1 A    1  GLY
SEQRES   1 B    1  GLY
HET    ADP  A   1       4
HET    ADP  B   1       3
HETNAM     ADP ADENOSINE-5'-DIPHOSPHATE
FORMUL   3  ADP    2(C10 H15 N5 O10 P2)
ATOM      1  N   GLY A   2       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   2       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   2       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   2       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   2
ATOM      6  N   GLY B   2      10.000   0.000   0.000  1.00 10.00           N
ATOM      7  CA  GLY B   2      11.458   0.000   0.000  1.00 10.00           C
ATOM      8  C   GLY B   2      12.009   1.420   0.000  1.00 10.00           C
ATOM      9  O   GLY B   2      11.251   2.390   0.000  1.00 10.00           O
TER      10      GLY B   2
HETATM   11  PB  ADP A   1      32.511 -43.953 -18.720  1.00 30.28           P
HETATM   12  O1B ADP A   1      31.212 -43.493 -19.291  1.00 14.00           O
HETATM   13  O2B ADP A   1      32.573 -45.354 -18.259  1.00 15.96           O
HETATM   14  O3B ADP A   1      33.755 -43.410 -19.349  1.00 26.73           O
HETATM   15  PB  ADP B   1      42.511 -43.953 -18.720  1.00 30.28           P
HETATM   16  O1B ADP B   1      41.212 -43.493 -19.291  1.00 14.00           O
HETATM   17  O2B ADP B   1      42.573 -45.354 -18.259  1.00 15.96           O
END
)";

/// The oeio mmCIF text of a PDB-read molecule carries derived label ids,
/// which to_oemol leaves off the molecule. Back through OEMol, from_oemol
/// derives them again before it reads the block, so the block's chain lists
/// match the pairs, pass 2 does not run, and variant ADP1 keeps its row.
TEST(Roundtrip, MmcifToMmcif_PdbOriginComponentVariantIsIdempotent) {
    Record first = record_of_pdb("component_variant.pdb", PDB_COMPONENT_VARIANT);
    const std::string title = first.title;
    const std::string text1 = write_blocks({std::move(first)});
    ASSERT_NE(text1.find("_oeio_structure.labels_derived"), std::string::npos);
    ASSERT_NE(text1.find("ADP1 ADENOSINE-5'-DIPHOSPHATE"), std::string::npos) << text1;
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(text1, "variant").read_block(0), 0, mol);
    const std::string text2 = write_blocks({{from_oemol(mol), title}});
    EXPECT_EQ(text2, text1);
}

/// \p text written as mmCIF again after mmCIF -> OEMol -> from_oemol.
std::string through_oemol(const std::string& text, const std::string& title) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(text, "variant").read_block(0), 0, mol);
    return write_blocks({{from_oemol(mol), title}});
}

/// An edit of a variant's `_chem_comp` row, which no PDB record carries,
/// survives OEMol on a block with derived label ids just as on one without
/// them: the block is read against the label ids derived again, so pass 2
/// does not run and clear the components.
TEST(Roundtrip, MmcifToMmcif_PdbOriginVariantNameEditIsKept) {
    Record first = record_of_pdb("component_variant.pdb", PDB_COMPONENT_VARIANT);
    const std::string title = first.title;
    const std::string text1 = write_blocks({std::move(first)});
    const std::string row = "ADP1 ADENOSINE-5'-DIPHOSPHATE ?";
    ASSERT_NE(text1.find("_oeio_structure.labels_derived"), std::string::npos);
    ASSERT_NE(text1.find(row), std::string::npos) << text1;
    for (const std::string edited_row : {"ADP1 'ADP VARIANT X' ?", "ADP1 ? ?"}) {
        std::string edited = text1;
        edited.replace(edited.find(row), row.size(), edited_row);
        EXPECT_EQ(through_oemol(edited, title), edited) << edited_row;
    }
}

TEST(Roundtrip, MmcifToMmcif_PdbOriginVariantFormulaEditIsKept) {
    Record first = record_of_pdb("component_variant.pdb", PDB_COMPONENT_VARIANT);
    const std::string title = first.title;
    const std::string text1 = write_blocks({std::move(first)});
    const std::string row = "ADP1 ADENOSINE-5'-DIPHOSPHATE ?";
    ASSERT_NE(text1.find("_oeio_structure.labels_derived"), std::string::npos);
    ASSERT_NE(text1.find(row), std::string::npos) << text1;
    std::string edited = text1;
    edited.replace(edited.find(row), row.size(), "ADP1 ADENOSINE-5'-DIPHOSPHATE 'C10 H14 N5 O10 P2'");
    EXPECT_EQ(through_oemol(edited, title), edited);
}

/// A description given to a derived non-polymer entity is no residue edit:
/// the residues keep the label ids naming that entity, rather than being
/// derived again around an entity id the description now reserves.
TEST(Roundtrip, MmcifToMmcif_DescribedDerivedEntityKeepsItsResidues) {
    Record first = record_of_pdb("component_variant.pdb", PDB_COMPONENT_VARIANT);
    const std::string title = first.title;
    Structure& s = first.structure;
    ASSERT_FALSE(s.meta.labels_derived.empty());
    std::string adp_entity;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.name == "ADP" && adp_entity.empty()) adp_entity = r.entity_id;
        }
    }
    ASSERT_FALSE(adp_entity.empty());
    for (Entity& e : s.entities) {
        if (e.id == adp_entity) e.description = "ADP LIGAND";
    }
    const std::string text1 = write_blocks({std::move(first)});
    EXPECT_EQ(through_oemol(text1, title), text1);
}

/// \p text read by OEChem's PDB reader.
OEChem::OEGraphMol oechem_mol_of_pdb(const std::string& text) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ifs.openstring(text);
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    return mol;
}

const char* const PDB_THR_MG_HOH =
    "HEADER    TEST                                    01-JAN-00   1ABC\n"
    "ATOM      1  N   THR A   1      17.047  14.099   3.625  1.00 13.79           N\n"
    "ATOM      2  CA  THR A   1      16.967  12.784   4.338  1.00 10.80           C\n"
    "ATOM      3  C   THR A   1      15.685  12.755   5.133  1.00  9.19           C\n"
    "ATOM      4  O   THR A   1      15.268  13.825   5.594  1.00  9.85           O\n"
    "ATOM      5  N   THR A   2      15.115  11.555   5.265  1.00  7.81           N\n"
    "ATOM      6  CA  THR A   2      13.856  11.469   6.066  1.00  8.31           C\n"
    "ATOM      7  C   THR A   2      14.164  10.785   7.379  1.00  5.80           C\n"
    "ATOM      8  O   THR A   2      14.993   9.862   7.443  1.00  6.94           O\n"
    "TER       9      THR A   2\n"
    "HETATM   10 MG    MG A 101      20.000  20.000  20.000  1.00 10.00          MG\n"
    "HETATM   11  O   HOH A 201      25.000  25.000  25.000  1.00 10.00           O\n"
    "END\n";

/// A molecule without label ids whose own MMCIF block holds entities: their
/// ids are reserved and the water takes the block's water entity, so the
/// derivation differs from the one PDB pairs alone give. mmCIF -> OEMol ->
/// mmCIF must still be idempotent. Whether or not the block changes the
/// derivation, the molecule with its block derives the label ids again, so
/// they stay off the molecule (spec 10.1).
TEST(Roundtrip, MmcifToMmcif_UnlabelledMoleculeWithItsOwnBlockIsIdempotent) {
    const std::vector<std::string> blocks = {
        "data_x\nloop_\n_entity.id\n_entity.type\n1 polymer\n5 water\n",
        "data_x\nloop_\n_entity.id\n_entity.type\n1 polymer\n2 non-polymer\n3 water\n",
        "data_x\n_struct_keywords.pdbx_keywords TEST\n",
    };
    for (const std::string& block : blocks) {
        OEChem::OEGraphMol mol = oechem_mol_of_pdb(PDB_THR_MG_HOH);
        OEChem::OESetMMCIFData(mol, block);
        const std::string title = mol.GetTitle();
        const std::string text1 = write_blocks({record_of(mol)});
        EXPECT_NE(text1.find("_oeio_structure.labels_derived"), std::string::npos) << block;
        EXPECT_EQ(through_oemol(text1, title), text1) << block;
    }
}

// --- mmCIF -> OEMol -> mmCIF --------------------------------------------------------------

/// \p s without what the bridge regenerates: atoms (compared separately),
/// the templates of components no polymer or branched residue uses (rebuilt
/// from the molecule, decision 10; the others keep the header's template) and
/// model_numbers_explicit, which from_oemol sets from the residue model
/// numbers (spec 7.1): each model of a multi-model block becomes a record of
/// its own, whose block must then keep its number. The model numbers
/// themselves are compared per model.
Structure header_of(Structure s) {
    std::set<std::string> polymer_comps;
    for (const Model& m : s.models) {
        for (const Chain& c : m.chains) {
            for (const Residue& r : c.residues) {
                const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                            [&](const Entity& x) { return x.id == r.entity_id; });
                if (e == s.entities.end()) continue;
                const std::string type = lower(e->type);
                if (type != "polymer" && type != "branched") continue;
                polymer_comps.insert(r.name);
                polymer_comps.insert(r.label_comp_id);
            }
        }
    }
    s.block_name.clear();
    s.models.clear();
    s.meta.model_numbers_explicit = false;
    for (Component& c : s.components) {
        if (polymer_comps.count(c.id) != 0) continue;
        c.has_template = false;
        c.atoms.clear();
        c.bonds.clear();
    }
    return s;
}

/// Every atom in model order with its chain and residue identity.
struct FlatAtom {
    const Chain* chain;
    const Residue* res;
    const Atom* atom;
};

std::vector<FlatAtom> flat_atoms(const Model& m) {
    std::vector<FlatAtom> out;
    for (const Chain& c : m.chains)
        for (const Residue& r : c.residues)
            for (const Atom& a : r.atoms) out.push_back({&c, &r, &a});
    return out;
}

std::string describe(const FlatAtom& f) {
    std::ostringstream out;
    out << "[" << f.chain->auth_id << "] " << (f.res->het ? "HETATM " : "") << f.res->name << " "
        << f.res->seq_num << (f.res->icode == ' ' ? "" : std::string(1, f.res->icode)) << " " << f.atom->name
        << (f.atom->alt_loc == ' ' ? "" : std::string(1, f.atom->alt_loc)) << " " << f.atom->element;
    return out.str();
}

/// Atoms of \p src and \p out by chain, residue (with its HETATM flag), name,
/// element, coordinates, occupancy and B.
/// The source charges are null in wwPDB files; from_oemol writes the
/// molecule's formal charges (exact chemistry), so \p charges are the charges
/// to_oemol gave each atom, and a charge the source does give must agree.
::testing::AssertionResult atoms_survive(const Model& src, const Model& out,
                                         const std::vector<int>& charges) {
    const auto a = flat_atoms(src);
    const auto b = flat_atoms(out);
    if (a.size() != b.size())
        return ::testing::AssertionFailure() << "atom count " << a.size() << " -> " << b.size();
    if (charges.size() != a.size())
        return ::testing::AssertionFailure() << "molecule has " << charges.size() << " atoms, model " << a.size();
    std::size_t diffs = 0;
    std::string text;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const Atom& x = *a[i].atom;
        const Atom& y = *b[i].atom;
        const bool same = a[i].chain->auth_id == b[i].chain->auth_id && a[i].res->het == b[i].res->het &&
                          a[i].res->name == b[i].res->name && a[i].res->seq_num == b[i].res->seq_num &&
                          a[i].res->icode == b[i].res->icode && x.name == y.name && x.element == y.element &&
                          x.alt_loc == y.alt_loc &&
                          std::fabs(x.xyz.x - y.xyz.x) < 0.0005 && std::fabs(x.xyz.y - y.xyz.y) < 0.0005 &&
                          std::fabs(x.xyz.z - y.xyz.z) < 0.0005 &&
                          std::fabs(x.occupancy - y.occupancy) < 0.005 && std::fabs(x.b_iso - y.b_iso) < 0.005 &&
                          y.charge == charges[i] && (!x.charge || x.charge == y.charge);
        if (!same && diffs++ < 10) text += "\n  " + std::to_string(i) + ": " + describe(a[i]) + " -> " + describe(b[i]);
    }
    if (diffs == 0) return ::testing::AssertionSuccess();
    return ::testing::AssertionFailure() << diffs << " atoms differ" << text;
}

/// The mapped items of patched categories, which the writer rewrites from
/// Metadata (deposition_date, resolution); structures_equal compares them.
bool rewritten_from_model(const std::string& category, const std::string& item) {
    static const std::set<std::pair<std::string, std::string>> ITEMS = {
        {"_pdbx_database_status", "recvd_initial_deposition_date"},
        {"_refine", "ls_d_res_high"},
        {"_reflns", "d_resolution_high"},
        {"_em_3d_reconstruction", "resolution"},
    };
    return ITEMS.count({lower(category), lower(item)}) != 0;
}

const RawCategory* find_category(const std::vector<RawCategory>& cats, const std::string& name) {
    for (const RawCategory& c : cats) {
        if (lower(c.name) == lower(name)) return &c;
    }
    return nullptr;
}

int column(const RawCategory& c, const std::string& item) {
    for (std::size_t i = 0; i < c.items.size(); ++i) {
        if (lower(c.items[i]) == lower(item)) return static_cast<int>(i);
    }
    return -1;
}

/// Rows of \p c restricted to \p items, as a multiset: owned categories are
/// rewritten in model order, so rows the model cannot represent may move.
std::multiset<std::vector<std::string>> rows_of(const RawCategory& c, const std::vector<std::string>& items) {
    std::multiset<std::vector<std::string>> out;
    std::vector<int> cols;
    for (const std::string& item : items) cols.push_back(column(c, item));
    for (const auto& row : c.rows) {
        std::vector<std::string> values;
        for (int col : cols) values.push_back(col < 0 ? "<absent>" : row[static_cast<std::size_t>(col)]);
        out.insert(std::move(values));
    }
    return out;
}

/// Spec 9.4.3 direct check: every category that is neither owned nor
/// regenerated keeps all its rows and values, and every unmodelled item of an
/// owned category keeps its values, except the patched items the writer
/// rewrites from the model. An owned category's key items go with its
/// unmodelled items, so each row's values stay with their row.
void expect_raw_values_survive(const std::vector<RawCategory>& before, const std::vector<RawCategory>& after) {
    for (const RawCategory& src : before) {
        const std::string cat = lower(src.name);
        if (is_regenerated_category(cat) || cat.rfind("_oeio_", 0) == 0) continue;
        const RawCategory* dst = find_category(after, src.name);
        if (dst == nullptr) {
            ADD_FAILURE() << cat << " missing";
            continue;
        }
        std::vector<std::string> items;
        const CarrierSpec* owned = is_owned_category(cat) ? find_carrier(cat) : nullptr;
        for (const std::string& item : src.items) {
            if (rewritten_from_model(cat, item)) continue;
            const auto named = [&](const char* m) { return lower(m) == lower(item); };
            if (owned != nullptr && std::none_of(owned->key_items.begin(), owned->key_items.end(), named) &&
                std::any_of(owned->modelled_items.begin(), owned->modelled_items.end(), named)) {
                continue;
            }
            items.push_back(item);
        }
        if (items.empty()) continue;
        const auto want = rows_of(src, items);
        const auto got = rows_of(*dst, items);
        if (want == got) continue;
        std::string text;
        for (const auto& row : want) {
            if (got.count(row) >= want.count(row)) continue;
            text += "\n  lost:";
            for (std::size_t i = 0; i < items.size(); ++i) text += " " + items[i] + "=" + row[i];
            if (text.size() > 2000) break;
        }
        ADD_FAILURE() << cat << " values differ (" << want.size() << " rows -> " << got.size() << ")" << text;
    }
}

/// read -> to_oemol -> from_oemol -> write -> read, one block per record as
/// the handler writes them. With \p altloc every alternate is kept and the
/// atoms are compared too; the default flavor drops alternates B and C by
/// decision, so then only the header and the raw values are compared.
void expect_mmcif_round_trip(const std::string& id, bool altloc = true) {
    const MmcifDocument source(read_text_file(fixture_path(id + ".cif.gz")), id);
    const Structure a = source.read_block(0);
    std::vector<Record> written;
    std::vector<std::vector<int>> charges;
    const unsigned int flavor = altloc ? OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC
                                       : OEChem::OEIFlavor::MMCIF::DEFAULT;
    for (std::size_t m = 0; m < a.models.size(); ++m) {
        OEChem::OEGraphMol mol;
        to_oemol(a, m, mol, flavor);
        charges.emplace_back();
        for (OESystem::OEIter<const OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom)
            charges.back().push_back(atom->GetFormalCharge());
        written.push_back(record_of(mol));
    }
    const MmcifDocument out(write_blocks(std::move(written)), "w");
    ASSERT_EQ(out.num_blocks(), a.models.size());
    const Structure b = out.read_block(0);

    std::string why;
    EXPECT_TRUE(structures_equal(header_of(a), header_of(b), &why)) << why;
    for (std::size_t m = 0; altloc && m < a.models.size(); ++m) {
        SCOPED_TRACE("model index " + std::to_string(m));
        const Structure bm = m == 0 ? b : out.read_block(m);
        ASSERT_EQ(bm.models.size(), 1u);
        EXPECT_EQ(bm.models[0].number, a.models[m].number);
        EXPECT_TRUE(atoms_survive(a.models[m], bm.models[0], charges[m]));
    }
    expect_raw_values_survive(source.raw_categories(0), out.raw_categories(0));
}

TEST(Roundtrip, MmcifToMmcif_Crn) { expect_mmcif_round_trip("1crn"); }
TEST(Roundtrip, MmcifToMmcif_Htb) { expect_mmcif_round_trip("3htb"); }
TEST(Roundtrip, MmcifToMmcif_L2y) { expect_mmcif_round_trip("1l2y"); }
TEST(Roundtrip, MmcifToMmcif_Bna) { expect_mmcif_round_trip("1bna"); }
TEST(Roundtrip, MmcifToMmcif_Aho) { expect_mmcif_round_trip("1aho"); }
TEST(Roundtrip, MmcifToMmcif_Buk) { expect_mmcif_round_trip("2buk"); }

TEST(Roundtrip, MmcifToMmcifDefaultFlavor_Crn) { expect_mmcif_round_trip("1crn", false); }
TEST(Roundtrip, MmcifToMmcifDefaultFlavor_Htb) { expect_mmcif_round_trip("3htb", false); }
TEST(Roundtrip, MmcifToMmcifDefaultFlavor_L2y) { expect_mmcif_round_trip("1l2y", false); }
TEST(Roundtrip, MmcifToMmcifDefaultFlavor_Bna) { expect_mmcif_round_trip("1bna", false); }
TEST(Roundtrip, MmcifToMmcifDefaultFlavor_Aho) { expect_mmcif_round_trip("1aho", false); }
TEST(Roundtrip, MmcifToMmcifDefaultFlavor_Buk) { expect_mmcif_round_trip("2buk", false); }

/// from_oemol rebuilds only non-polymer templates, so the header comparison
/// still sees a polymer residue's template.
TEST(Roundtrip, HeaderComparisonKeepsPolymerTemplates) {
    const Structure a = MmcifDocument(read_text_file(fixture_path("1crn.cif.gz")), "1crn").read_block(0);
    Structure b = a;
    const auto ala = std::find_if(b.components.begin(), b.components.end(),
                                  [](const Component& c) { return c.id == "ALA"; });
    ASSERT_NE(ala, b.components.end());
    ASSERT_TRUE(ala->has_template);
    ala->atoms.pop_back();
    EXPECT_FALSE(structures_equal(header_of(a), header_of(b)));
}

/// 3HTB's raw categories with every item but `id` swapped between the
/// first two `_entity` rows, checked against the unswapped ones.
void check_swapped_entity_rows() {
    const std::vector<RawCategory> source =
        MmcifDocument(read_text_file(fixture_path("3htb.cif.gz")), "3htb").raw_categories(0);
    std::vector<RawCategory> swapped = source;
    for (RawCategory& c : swapped) {
        if (lower(c.name) != "_entity") continue;
        ASSERT_GE(c.rows.size(), 2u);
        for (std::size_t i = 0; i < c.items.size(); ++i) {
            if (lower(c.items[i]) != "id") std::swap(c.rows[0][i], c.rows[1][i]);
        }
    }
    expect_raw_values_survive(source, swapped);
}

/// The raw check compares owned rows by key: unmodelled values that move to
/// another row (another entity here) are lost values, though every value is
/// still in the category.
TEST(Roundtrip, RawCheckKeepsOwnedValuesWithTheirRow) {
    EXPECT_NONFATAL_FAILURE(check_swapped_entity_rows(), "_entity values differ");
}

/// A polymer residue and an EDO ligand whose every atom has alternates A and
/// B, under mixed-case metadata, an unmodelled `_entity` item and an
/// unmapped category.
constexpr const char* ALT_LOC_LIGAND = R"(data_ALTLIG
_entry.id ALTLIG
_struct.entry_id ALTLIG
_struct.title 'Mixed-case title of an alt-loc ligand test'
_struct_keywords.entry_id ALTLIG
_struct_keywords.pdbx_keywords 'Test protein'
_struct_keywords.text 'test, alternate locations'
loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
_entity.formula_weight
1 polymer     man 'Glycine peptide' 75.067
2 non-polymer syn 1,2-ETHANEDIOL    62.068
_entity_poly.entity_id 1
_entity_poly.type polypeptide(L)
_entity_poly.pdbx_strand_id A
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.name
_chem_comp.formula
_chem_comp.formula_weight
EDO non-polymer         1,2-ETHANEDIOL 'C2 H6 O2' 62.068
GLY 'peptide linking'   GLYCINE        'C2 H5 N O2' 75.067
_pdbx_entity_nonpoly.entity_id 2
_pdbx_entity_nonpoly.name 1,2-ETHANEDIOL
_pdbx_entity_nonpoly.comp_id EDO
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1  N N  . GLY A 1 1 ? 0.000  0.000 0.000 1.00 10.00 ? 1   GLY A N  1
ATOM   2  C CA . GLY A 1 1 ? 1.458  0.000 0.000 1.00 10.00 ? 1   GLY A CA 1
ATOM   3  C C  . GLY A 1 1 ? 2.009  1.420 0.000 1.00 10.00 ? 1   GLY A C  1
ATOM   4  O O  . GLY A 1 1 ? 1.251  2.390 0.000 1.00 10.00 ? 1   GLY A O  1
HETATM 5  C C1 A EDO B 2 . ? 10.000 0.000 0.000 0.60 20.00 ? 101 EDO A C1 1
HETATM 6  C C1 B EDO B 2 . ? 10.100 0.300 0.000 0.40 21.00 ? 101 EDO A C1 1
HETATM 7  O O1 A EDO B 2 . ? 10.700 1.200 0.000 0.60 20.00 ? 101 EDO A O1 1
HETATM 8  O O1 B EDO B 2 . ? 10.800 1.500 0.000 0.40 21.00 ? 101 EDO A O1 1
HETATM 9  C C2 A EDO B 2 . ? 11.000 -1.100 0.000 0.60 20.00 ? 101 EDO A C2 1
HETATM 10 C C2 B EDO B 2 . ? 11.100 -0.800 0.000 0.40 21.00 ? 101 EDO A C2 1
HETATM 11 O O2 A EDO B 2 . ? 12.300 -0.700 0.000 0.60 20.00 ? 101 EDO A O2 1
HETATM 12 O O2 B EDO B 2 . ? 12.400 -0.400 0.000 0.40 21.00 ? 101 EDO A O2 1
)";

/// Without ALTLOC, to_oemol keeps alternate A only, so the molecule's PDB
/// pairs (HET counts from every atom) and the pass-1 Structure (atoms of the
/// molecule) disagree. Whatever pass runs, no metadata value may be lost.
TEST(Roundtrip, AltLocLigandKeepsMetadata) {
    const MmcifDocument source(ALT_LOC_LIGAND, "altlig");
    const Structure a = source.read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(a, 0, mol);
    ASSERT_EQ(mol.NumAtoms(), 8u);
    const MmcifDocument out(write_blocks({record_of(mol)}), "w");
    const Structure b = out.read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(header_of(a), header_of(b), &why)) << why;
    EXPECT_EQ(b.meta.title, "Mixed-case title of an alt-loc ligand test");
    expect_raw_values_survive(source.raw_categories(0), out.raw_categories(0));
}

/// Private rows come back from the block once, whether the molecule is
/// unedited (pass 1 only) or its pairs are edited (pass 2 re-reads them).
TEST(Roundtrip, PrivateRowsKeptOnceThroughOEMol) {
    const std::string path = ::testing::TempDir() + "private_rows.pdb";
    {
        std::ofstream out(path);
        out << het_test_pdb(std::string(EDO_HET) + EDO_HET + ORPHAN_HET);
    }
    OEChem::OEGraphMol pdb_mol;
    {
        OEChem::oemolistream ifs(path);
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, pdb_mol));
    }
    std::remove(path.c_str());
    const MmcifDocument first(write_blocks({record_of(pdb_mol)}), "first");
    const Structure a = first.read_block(0);
    // The duplicate EDO HET and the SO4 HET.
    ASSERT_EQ(a.extra_pdb_records.size(), 2u);
    const auto first_cats = first.raw_categories(0);
    const RawCategory* src_rows = find_category(first_cats, "_oeio_pdb_record");
    ASSERT_NE(src_rows, nullptr);

    OEChem::OEGraphMol mol;
    to_oemol(a, 0, mol);
    const MmcifDocument unedited(write_blocks({record_of(mol)}), "unedited");
    EXPECT_EQ(unedited.read_block(0).extra_pdb_records, a.extra_pdb_records);
    const auto unedited_cats = unedited.raw_categories(0);
    const RawCategory* rows = find_category(unedited_cats, "_oeio_pdb_record");
    ASSERT_NE(rows, nullptr);
    EXPECT_EQ(rows->rows, src_rows->rows);

    OEChem::OEAddPDBData(mol, "REMARK", "   3 FORCES PASS 2");
    const Structure edited = MmcifDocument(write_blocks({record_of(mol)}), "edited").read_block(0);
    std::vector<PdbRecord> het_extras;
    for (const PdbRecord& r : edited.extra_pdb_records) {
        if (r.first.substr(0, r.first.find_last_not_of(' ') + 1) == "HET") het_extras.push_back(r);
    }
    EXPECT_EQ(het_extras, a.extra_pdb_records);
}

/// A glycopeptide laid out as wwPDB writes a glycoprotein entry (an N-linked
/// NAG-NAG on ASN): the glycan is a branched entity with a subchain of its
/// own, listed in `_pdbx_branch_scheme` and not in `_pdbx_nonpoly_scheme`;
/// its `_atom_site` rows have no label_seq_id.
constexpr const char* GLYCOPEPTIDE = R"(data_9GLY
#
_entry.id 9GLY
#
loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
_entity.formula_weight
_entity.pdbx_number_of_molecules
1 polymer  man 'Glycopeptide fragment' 323.304 1
2 branched man '2-acetamido-2-deoxy-beta-D-glucopyranose-(1-4)-2-acetamido-2-deoxy-beta-D-glucopyranose' 424.401 1
3 water    nat water 18.015 2
#
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.nstd_linkage no
_entity_poly.nstd_monomer no
_entity_poly.pdbx_seq_one_letter_code GNT
_entity_poly.pdbx_seq_one_letter_code_can GNT
_entity_poly.pdbx_strand_id A
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
_entity_poly_seq.hetero
1 1 GLY n
1 2 ASN n
1 3 THR n
#
_pdbx_entity_branch.entity_id 2
_pdbx_entity_branch.type oligosaccharide
#
loop_
_pdbx_entity_branch_descriptor.ordinal
_pdbx_entity_branch_descriptor.entity_id
_pdbx_entity_branch_descriptor.descriptor
_pdbx_entity_branch_descriptor.type
_pdbx_entity_branch_descriptor.program
_pdbx_entity_branch_descriptor.program_version
1 2 DGlcpNAcb1-4DGlcpNAcb1-ROH 'Glycam Condensed Sequence' GMML 1.0
2 2 'WURCS=2.0/1,2,1/[a2122h-1b_1-5_2*NCC/3=O]/1-1/a4-b1' WURCS PDB2Glycan 1.1.0
#
loop_
_pdbx_entity_branch_list.entity_id
_pdbx_entity_branch_list.comp_id
_pdbx_entity_branch_list.num
_pdbx_entity_branch_list.hetero
2 NAG 1 n
2 NAG 2 n
#
_pdbx_entity_branch_link.link_id 1
_pdbx_entity_branch_link.entity_id 2
_pdbx_entity_branch_link.entity_branch_list_num_1 2
_pdbx_entity_branch_link.comp_id_1 NAG
_pdbx_entity_branch_link.atom_id_1 C1
_pdbx_entity_branch_link.leaving_atom_id_1 O1
_pdbx_entity_branch_link.entity_branch_list_num_2 1
_pdbx_entity_branch_link.comp_id_2 NAG
_pdbx_entity_branch_link.atom_id_2 O4
_pdbx_entity_branch_link.leaving_atom_id_2 HO4
_pdbx_entity_branch_link.value_order sing
_pdbx_entity_branch_link.details ?
#
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.mon_nstd_flag
_chem_comp.name
_chem_comp.pdbx_synonyms
_chem_comp.formula
_chem_comp.formula_weight
ASN 'L-peptide linking'          y ASPARAGINE                               ? 'C4 H8 N2 O3' 132.118
GLY 'peptide linking'            y GLYCINE                                  ? 'C2 H5 N O2'  75.067
HOH non-polymer                  . WATER                                    ? 'H2 O'        18.015
NAG 'D-saccharide, beta linking' . 2-acetamido-2-deoxy-beta-D-glucopyranose
'N-acetyl-beta-D-glucosamine; 2-acetamido-2-deoxy-beta-D-glucose; N-ACETYL-D-GLUCOSAMINE'
'C8 H15 N O6' 221.208
THR 'L-peptide linking'          y THREONINE                                ? 'C4 H9 N O3'  119.119
#
loop_
_struct_asym.id
_struct_asym.pdbx_blank_PDB_chainid_flag
_struct_asym.pdbx_modified
_struct_asym.entity_id
_struct_asym.details
A N N 1 ?
B N N 2 ?
C N N 3 ?
#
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
A 1 1 GLY 1 1 1 GLY GLY A . n
A 1 2 ASN 2 2 2 ASN ASN A . n
A 1 3 THR 3 3 3 THR THR A . n
#
loop_
_pdbx_branch_scheme.asym_id
_pdbx_branch_scheme.entity_id
_pdbx_branch_scheme.mon_id
_pdbx_branch_scheme.num
_pdbx_branch_scheme.pdb_asym_id
_pdbx_branch_scheme.pdb_mon_id
_pdbx_branch_scheme.pdb_seq_num
_pdbx_branch_scheme.auth_asym_id
_pdbx_branch_scheme.auth_mon_id
_pdbx_branch_scheme.auth_seq_num
_pdbx_branch_scheme.hetero
B 2 NAG 1 B NAG 1 A NAG 101 n
B 2 NAG 2 B NAG 2 A NAG 102 n
#
loop_
_pdbx_nonpoly_scheme.asym_id
_pdbx_nonpoly_scheme.entity_id
_pdbx_nonpoly_scheme.mon_id
_pdbx_nonpoly_scheme.ndb_seq_num
_pdbx_nonpoly_scheme.pdb_seq_num
_pdbx_nonpoly_scheme.auth_seq_num
_pdbx_nonpoly_scheme.pdb_mon_id
_pdbx_nonpoly_scheme.auth_mon_id
_pdbx_nonpoly_scheme.pdb_strand_id
_pdbx_nonpoly_scheme.pdb_ins_code
C 3 HOH 1 201 201 HOH HOH A .
C 3 HOH 2 202 202 HOH HOH A .
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.pdbx_leaving_atom_flag
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_symmetry
_struct_conn.pdbx_dist_value
_struct_conn.pdbx_value_order
_struct_conn.pdbx_role
covale1 covale one  A ASN 2 ND2 1_555 B NAG . C1 A 2   A 101 1_555 1.44 ?    N-Glycosylation
covale2 covale both B NAG . O4  1_555 B NAG . C1 A 101 A 102 1_555 1.42 sing ?
#
_struct_conn_type.id covale
_struct_conn_type.criteria ?
_struct_conn_type.reference ?
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1  N  N    . GLY A 1 1 ?  17.850  10.922   4.646 1.00 20.00 ? 1   GLY A N    1
ATOM   2  C  CA   . GLY A 1 1 ?  17.103  11.756   3.680 1.00 20.00 ? 1   GLY A CA   1
ATOM   3  C  C    . GLY A 1 1 ?  15.927  12.452   4.370 1.00 20.00 ? 1   GLY A C    1
ATOM   4  O  O    . GLY A 1 1 ?  15.428  13.490   3.945 1.00 20.00 ? 1   GLY A O    1
ATOM   5  N  N    . ASN A 1 2 ?  15.465  11.774   5.477 1.00 20.00 ? 2   ASN A N    1
ATOM   6  C  CA   . ASN A 1 2 ?  14.394  12.272   6.345 1.00 20.00 ? 2   ASN A CA   1
ATOM   7  C  C    . ASN A 1 2 ?  15.006  12.711   7.695 1.00 20.00 ? 2   ASN A C    1
ATOM   8  O  O    . ASN A 1 2 ?  14.504  12.424   8.779 1.00 20.00 ? 2   ASN A O    1
ATOM   9  C  CB   . ASN A 1 2 ?  13.348  11.181   6.563 1.00 20.00 ? 2   ASN A CB   1
ATOM   10 C  CG   . ASN A 1 2 ?  12.048  11.763   7.072 1.00 20.00 ? 2   ASN A CG   1
ATOM   11 O  OD1  . ASN A 1 2 ?  11.750  12.951   6.991 1.00 20.00 ? 2   ASN A OD1  1
ATOM   12 N  ND2  . ASN A 1 2 ?  11.177  10.822   7.560 1.00 20.00 ? 2   ASN A ND2  1
ATOM   13 N  N    . THR A 1 3 ?  16.112  13.522   7.577 1.00 20.00 ? 3   THR A N    1
ATOM   14 C  CA   . THR A 1 3 ?  16.767  14.131   8.743 1.00 20.00 ? 3   THR A CA   1
ATOM   15 C  C    . THR A 1 3 ?  16.659  15.638   8.547 1.00 20.00 ? 3   THR A C    1
ATOM   16 O  O    . THR A 1 3 ?  16.772  16.225   7.478 1.00 20.00 ? 3   THR A O    1
ATOM   17 C  CB   . THR A 1 3 ?  18.254  13.731   8.832 1.00 20.00 ? 3   THR A CB   1
ATOM   18 O  OG1  . THR A 1 3 ?  18.395  12.312   8.675 1.00 20.00 ? 3   THR A OG1  1
ATOM   19 C  CG2  . THR A 1 3 ?  18.876  14.128  10.170 1.00 20.00 ? 3   THR A CG2  1
ATOM   20 O  OXT  . THR A 1 3 ?  16.463  16.329   9.687 1.00 20.00 ? 3   THR A OXT  1
HETATM 21 C  C1   . NAG B 2 . ?   9.910  11.170   8.155 1.00 20.00 ? 101 NAG A C1   1
HETATM 22 C  C2   . NAG B 2 . ?   8.815  11.483   7.108 1.00 20.00 ? 101 NAG A C2   1
HETATM 23 C  C3   . NAG B 2 . ?   7.430  11.609   7.795 1.00 20.00 ? 101 NAG A C3   1
HETATM 24 C  C4   . NAG B 2 . ?   7.155  10.534   8.886 1.00 20.00 ? 101 NAG A C4   1
HETATM 25 C  C5   . NAG B 2 . ?   8.413  10.290   9.742 1.00 20.00 ? 101 NAG A C5   1
HETATM 26 C  C6   . NAG B 2 . ?   8.259   9.084  10.677 1.00 20.00 ? 101 NAG A C6   1
HETATM 27 C  C7   . NAG B 2 . ?   8.603  12.971   5.105 1.00 20.00 ? 101 NAG A C7   1
HETATM 28 C  C8   . NAG B 2 . ?   9.219  14.155   4.413 1.00 20.00 ? 101 NAG A C8   1
HETATM 29 N  N2   . NAG B 2 . ?   9.140  12.704   6.339 1.00 20.00 ? 101 NAG A N2   1
HETATM 30 O  O3   . NAG B 2 . ?   6.380  11.508   6.806 1.00 20.00 ? 101 NAG A O3   1
HETATM 31 O  O4   . NAG B 2 . ?   6.094  10.873   9.797 1.00 20.00 ? 101 NAG A O4   1
HETATM 32 O  O5   . NAG B 2 . ?   9.556  10.023   8.909 1.00 20.00 ? 101 NAG A O5   1
HETATM 33 O  O6   . NAG B 2 . ?   9.510   8.820  11.327 1.00 20.00 ? 101 NAG A O6   1
HETATM 34 O  O7   . NAG B 2 . ?   7.693  12.303   4.622 1.00 20.00 ? 101 NAG A O7   1
HETATM 35 C  C1   . NAG B 2 . ?   4.843  11.207   9.204 1.00 20.00 ? 102 NAG A C1   1
HETATM 36 C  C2   . NAG B 2 . ?   3.655  10.906  10.167 1.00 20.00 ? 102 NAG A C2   1
HETATM 37 C  C3   . NAG B 2 . ?   2.366  11.427   9.496 1.00 20.00 ? 102 NAG A C3   1
HETATM 38 C  C4   . NAG B 2 . ?   2.482  12.911   9.129 1.00 20.00 ? 102 NAG A C4   1
HETATM 39 C  C5   . NAG B 2 . ?   3.715  13.086   8.240 1.00 20.00 ? 102 NAG A C5   1
HETATM 40 C  C6   . NAG B 2 . ?   3.989  14.555   7.899 1.00 20.00 ? 102 NAG A C6   1
HETATM 41 C  C7   . NAG B 2 . ?   4.207   8.869  11.469 1.00 20.00 ? 102 NAG A C7   1
HETATM 42 C  C8   . NAG B 2 . ?   3.776   7.455  11.745 1.00 20.00 ? 102 NAG A C8   1
HETATM 43 N  N2   . NAG B 2 . ?   3.475   9.476  10.474 1.00 20.00 ? 102 NAG A N2   1
HETATM 44 O  O3   . NAG B 2 . ?   1.233  11.220  10.357 1.00 20.00 ? 102 NAG A O3   1
HETATM 45 O  O4   . NAG B 2 . ?   1.267  13.291   8.476 1.00 20.00 ? 102 NAG A O4   1
HETATM 46 O  O5   . NAG B 2 . ?   4.876  12.613   8.930 1.00 20.00 ? 102 NAG A O5   1
HETATM 47 O  O6   . NAG B 2 . ?   5.137  14.656   7.054 1.00 20.00 ? 102 NAG A O6   1
HETATM 48 O  O7   . NAG B 2 . ?   5.104   9.408  12.105 1.00 20.00 ? 102 NAG A O7   1
HETATM 49 O  O    . HOH C 3 . ?  21.103  14.756   3.680 1.00 30.00 ? 201 HOH A O    1
HETATM 50 O  O    . HOH C 3 . ?  13.103  14.756   3.680 1.00 30.00 ? 202 HOH A O    1
#
)";

/// Every branched category has the same items and rows in \p after as in
/// \p before. The regenerated subchain categories have the same rows over the
/// items the writer gives them (it leaves out wwPDB's constant flags), so the
/// glycan is listed in `_struct_asym` and not in `_pdbx_nonpoly_scheme`.
void expect_branch_categories_equal(const std::vector<RawCategory>& before, const std::vector<RawCategory>& after) {
    for (const char* name : {"_pdbx_entity_branch", "_pdbx_entity_branch_descriptor", "_pdbx_entity_branch_list",
                             "_pdbx_entity_branch_link", "_pdbx_branch_scheme"}) {
        SCOPED_TRACE(name);
        const RawCategory* x = find_category(before, name);
        const RawCategory* y = find_category(after, name);
        ASSERT_NE(x, nullptr);
        ASSERT_NE(y, nullptr);
        EXPECT_EQ(x->items, y->items);
        EXPECT_EQ(x->rows, y->rows);
    }
    for (const char* name : {"_struct_asym", "_pdbx_nonpoly_scheme"}) {
        SCOPED_TRACE(name);
        const RawCategory* x = find_category(before, name);
        const RawCategory* y = find_category(after, name);
        ASSERT_NE(x, nullptr);
        ASSERT_NE(y, nullptr);
        EXPECT_EQ(rows_of(*x, y->items), rows_of(*y, y->items));
    }
}

/// The glycan keeps its subchain, entity and scheme rows, and the categories
/// describing it, through mmCIF -> Structure -> mmCIF.
TEST(Roundtrip, MmcifToMmcif_BranchedDirect) {
    const MmcifDocument source(GLYCOPEPTIDE, "9gly");
    std::ostringstream text;
    write_mmcif_block(source.read_block(0), text);
    const MmcifDocument out(text.str(), "w");
    expect_branch_categories_equal(source.raw_categories(0), out.raw_categories(0));
}

/// The same through mmCIF -> OEMol -> mmCIF, where the molecule's residues
/// carry the label ids and its MMCIF block the categories.
TEST(Roundtrip, MmcifToMmcif_Branched) {
    const MmcifDocument source(GLYCOPEPTIDE, "9gly");
    const Structure a = source.read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(a, 0, mol);
    const MmcifDocument out(write_blocks({record_of(mol)}), "w");
    const Structure b = out.read_block(0);
    expect_branch_categories_equal(source.raw_categories(0), out.raw_categories(0));
    std::string why;
    EXPECT_TRUE(structures_equal(header_of(a), header_of(b), &why)) << why;
    expect_raw_values_survive(source.raw_categories(0), out.raw_categories(0));
    // An edited molecule, whose PDB pairs then win, keeps them too.
    OEChem::OEAddPDBData(mol, "REMARK", "   3 FORCES PASS 2");
    const MmcifDocument edited(write_blocks({record_of(mol)}), "e");
    expect_branch_categories_equal(source.raw_categories(0), edited.raw_categories(0));
    // The glycan keeps its own subchain and entity.
    for (const Chain& c : b.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.name != "NAG") continue;
            EXPECT_EQ(r.label_asym_id, "B");
            EXPECT_EQ(r.entity_id, "2");
            EXPECT_FALSE(r.label_seq_id.has_value());
        }
    }
}

/// GLYCOPEPTIDE through OEMol after \p edit changed the molecule.
template <class Edit>
std::vector<RawCategory> edited_glycopeptide(Edit edit) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(GLYCOPEPTIDE, "9gly").read_block(0), 0, mol);
    edit(mol);
    return MmcifDocument(write_blocks({record_of(mol)}), "w").raw_categories(0);
}

/// Rows of \p category as item -> value maps, in order.
std::vector<std::map<std::string, std::string>> row_maps(const std::vector<RawCategory>& cats,
                                                         const std::string& category) {
    std::vector<std::map<std::string, std::string>> out;
    const RawCategory* c = find_category(cats, category);
    if (c == nullptr) return out;
    for (const std::vector<std::string>& row : c->rows) {
        std::map<std::string, std::string> m;
        for (std::size_t i = 0; i < c->items.size(); ++i) m[lower(c->items[i])] = row[i];
        out.push_back(std::move(m));
    }
    return out;
}

/// The glycan's instance rows follow the atoms: deleting it removes its
/// `_pdbx_branch_scheme` rows and its `_struct_asym` row; the entity and its
/// branch description stay.
TEST(Roundtrip, BranchSchemeFollowsDeletedGlycan) {
    const std::vector<RawCategory> cats = edited_glycopeptide([](OEChem::OEGraphMol& mol) {
        for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
            if (std::string(OEChem::OEAtomGetResidue(a).GetName()) == "NAG") mol.DeleteAtom(a);
        }
    });
    EXPECT_TRUE(row_maps(cats, "_pdbx_branch_scheme").empty());
    for (const auto& row : row_maps(cats, "_struct_asym")) EXPECT_NE(row.at("id"), "B");
    EXPECT_EQ(row_maps(cats, "_pdbx_entity_branch").size(), 1u);
    EXPECT_EQ(row_maps(cats, "_pdbx_entity_branch_list").size(), 2u);
}

/// Renumbered glycan residues find their rows by subchain and component.
/// pdb_* take the residues' new author values, as `_atom_site` holds them;
/// GLYCOPEPTIDE's rows held auth_* apart from pdb_* (pdb B NAG 1, auth A NAG
/// 101), so those stay. Every other value is kept.
TEST(Roundtrip, BranchSchemeFollowsRenumberedGlycan) {
    const std::vector<RawCategory> cats = edited_glycopeptide([](OEChem::OEGraphMol& mol) {
        for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
            if (std::string(r.GetName()) != "NAG") continue;
            r.SetResidueNumber(r.GetResidueNumber() + 100);
            OEChem::OEAtomSetResidue(a, r);
        }
    });
    const auto rows = row_maps(cats, "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 2u);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::string num = std::to_string(i + 1);
        EXPECT_EQ(rows[i].at("asym_id"), "B");
        EXPECT_EQ(rows[i].at("entity_id"), "2");
        EXPECT_EQ(rows[i].at("mon_id"), "NAG");
        EXPECT_EQ(rows[i].at("num"), num);
        EXPECT_EQ(rows[i].at("pdb_asym_id"), "A");
        EXPECT_EQ(rows[i].at("pdb_mon_id"), "NAG");
        EXPECT_EQ(rows[i].at("pdb_seq_num"), std::to_string(201 + i));
        EXPECT_EQ(rows[i].at("auth_asym_id"), "A");
        EXPECT_EQ(rows[i].at("auth_mon_id"), "NAG");
        EXPECT_EQ(rows[i].at("auth_seq_num"), std::to_string(101 + i));
        EXPECT_EQ(rows[i].at("hetero"), "n");
    }
}

/// A glycan residue the source rows do not list gets a row of its own, with
/// wwPDB's values: its author chain, component and number in pdb_* as in
/// auth_*, and the next num.
TEST(Roundtrip, BranchSchemeListsAnAddedGlycanResidue) {
    Structure s = MmcifDocument(GLYCOPEPTIDE, "9gly").read_block(0);
    bool inserted = false;
    for (Chain& chain : s.models[0].chains) {
        const auto last = std::find_if(chain.residues.begin(), chain.residues.end(),
                                       [](const Residue& r) { return r.name == "NAG" && r.seq_num == 102; });
        if (last == chain.residues.end()) continue;
        Residue added = *last;
        added.seq_num = 103;
        for (Atom& a : added.atoms) {
            a.xyz.z += 5.0;
            a.serial += 100;
        }
        chain.residues.insert(last + 1, added);
        inserted = true;
        break;
    }
    ASSERT_TRUE(inserted);
    std::ostringstream text;
    write_mmcif_block(s, text);
    const auto rows = row_maps(MmcifDocument(text.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 3u);
    const std::map<std::string, std::string> expected = {
        {"asym_id", "B"},       {"entity_id", "2"},    {"mon_id", "NAG"},       {"num", "3"},
        {"pdb_asym_id", "A"},   {"pdb_mon_id", "NAG"}, {"pdb_seq_num", "103"},  {"auth_asym_id", "A"},
        {"auth_mon_id", "NAG"}, {"auth_seq_num", "103"}, {"hetero", "n"}};
    EXPECT_EQ(rows[2], expected);
}

/// GLYCOPEPTIDE's branch scheme after NAG 101 is deleted and a copy of NAG
/// 102 named \p name is added as residue 103.
std::vector<std::map<std::string, std::string>> scheme_after_replacing_first_nag(const std::string& name) {
    Structure s = MmcifDocument(GLYCOPEPTIDE, "9gly").read_block(0);
    bool replaced = false;
    for (Chain& chain : s.models[0].chains) {
        const auto first = std::find_if(chain.residues.begin(), chain.residues.end(),
                                        [](const Residue& r) { return r.name == "NAG" && r.seq_num == 101; });
        if (first == chain.residues.end()) continue;
        chain.residues.erase(first);
        const auto last = std::find_if(chain.residues.begin(), chain.residues.end(),
                                       [](const Residue& r) { return r.name == "NAG" && r.seq_num == 102; });
        Residue added = *last;
        added.seq_num = 103;
        added.name = name;
        added.label_comp_id = name;
        for (Atom& a : added.atoms) {
            a.xyz.z += 5.0;
            a.serial += 100;
        }
        chain.residues.insert(last + 1, added);
        replaced = true;
        break;
    }
    EXPECT_TRUE(replaced);
    std::ostringstream text;
    write_mmcif_block(s, text);
    return row_maps(MmcifDocument(text.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
}

/// A row for an added residue takes a num (and pdb_seq_num) no kept row of
/// its subchain holds, whether or not a deleted residue's row is left to
/// take over; the edited subchain counts num 1..n without a gap. NAG 102
/// keeps its row by name, so the subchain was not renumbered as a whole and
/// the added residue, NAG or BMA, gets a new row with its own author values
/// in auth_*, never the deleted NAG 101's depositor auth_seq_num 101.
TEST(Roundtrip, BranchSchemeAddedRowNumbersAvoidKeptRows) {
    for (const char* name : {"NAG", "BMA"}) {
        const auto rows = scheme_after_replacing_first_nag(name);
        ASSERT_EQ(rows.size(), 2u) << name;
        EXPECT_EQ(rows[0].at("auth_seq_num"), "102") << name;
        EXPECT_EQ(rows[0].at("num"), "1") << name;
        EXPECT_EQ(rows[1].at("pdb_seq_num"), "103") << name;
        EXPECT_EQ(rows[1].at("auth_seq_num"), "103") << name;
        EXPECT_EQ(rows[1].at("num"), "2") << name;
        EXPECT_EQ(rows[1].at("mon_id"), name);
        EXPECT_NE(rows[1].at("num"), rows[0].at("num")) << name;
        EXPECT_NE(rows[1].at("pdb_seq_num"), rows[0].at("pdb_seq_num")) << name;
    }
}

/// GLYCOPEPTIDE with its two branch-scheme rows' num replaced by \p n1, \p n2.
std::string glycopeptide_with_nums(const std::string& n1, const std::string& n2) {
    std::string text = GLYCOPEPTIDE;
    const auto swap_row = [&text](const std::string& from, const std::string& to) {
        const std::size_t at = text.find(from);
        EXPECT_NE(at, std::string::npos) << from;
        if (at != std::string::npos) text.replace(at, from.size(), to);
    };
    swap_row("B 2 NAG 1 B NAG 1 A NAG 101 n", "B 2 NAG " + n1 + " B NAG 1 A NAG 101 n");
    swap_row("B 2 NAG 2 B NAG 2 A NAG 102 n", "B 2 NAG " + n2 + " B NAG 2 A NAG 102 n");
    return text;
}

/// spec 10.1: an unedited subchain keeps its source rows exactly, duplicate
/// or gapped num values included.
TEST(Roundtrip, UneditedBranchSchemeKeepsGappedAndDuplicateNum) {
    for (const auto& [n1, n2] : std::vector<std::pair<std::string, std::string>>{{"1", "3"}, {"1", "1"}}) {
        const std::string text = glycopeptide_with_nums(n1, n2);
        const Structure s = MmcifDocument(text, "9gly").read_block(0);
        std::ostringstream out;
        write_mmcif_block(s, out);
        const auto before = row_maps(MmcifDocument(text, "a").raw_categories(0), "_pdbx_branch_scheme");
        const auto after = row_maps(MmcifDocument(out.str(), "b").raw_categories(0), "_pdbx_branch_scheme");
        EXPECT_EQ(after, before) << n1 << "," << n2;
    }
}

/// spec 10.1: a moved residue edits the subchain; num follows atom order 1..n
/// and each matched row keeps its other values.
TEST(Roundtrip, MovedGlycanResidueRenumbersNum) {
    Structure s = MmcifDocument(glycopeptide_with_nums("1", "3"), "9gly").read_block(0);
    bool moved = false;
    for (Chain& chain : s.models[0].chains) {
        const auto first = std::find_if(chain.residues.begin(), chain.residues.end(),
                                        [](const Residue& r) { return r.name == "NAG" && r.seq_num == 101; });
        if (first == chain.residues.end() || first + 1 == chain.residues.end()) continue;
        std::iter_swap(first, first + 1);  // atom order now 102 then 101
        moved = true;
        break;
    }
    ASSERT_TRUE(moved);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 2u);
    EXPECT_EQ(rows[0].at("num"), "1");
    EXPECT_EQ(rows[0].at("auth_seq_num"), "102");
    EXPECT_EQ(rows[0].at("pdb_seq_num"), "2");  // the matched source row's own value
    EXPECT_EQ(rows[1].at("num"), "2");
    EXPECT_EQ(rows[1].at("auth_seq_num"), "101");
    EXPECT_EQ(rows[1].at("pdb_seq_num"), "1");
}

/// A source row whose auth_* equalled its pdb_* holds no separate depositor
/// numbering, so after a renumbering both take the residue's new author
/// values and stay equal.
TEST(Roundtrip, RenumberedGlycanRowKeepsEqualPdbAndAuth) {
    std::string text = GLYCOPEPTIDE;
    for (const char* n : {"1", "2"}) {
        const std::string from = std::string("B 2 NAG ") + n + " B NAG " + n + " A NAG 10" + n + " n";
        const std::size_t at = text.find(from);
        ASSERT_NE(at, std::string::npos) << from;
        text.replace(at, from.size(), std::string("B 2 NAG ") + n + " A NAG 10" + n + " A NAG 10" + n + " n");
    }
    Structure s = MmcifDocument(text, "9gly").read_block(0);
    for (Chain& chain : s.models[0].chains) {
        for (Residue& r : chain.residues) {
            if (r.name == "NAG") r.seq_num += 100;
        }
    }
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 2u);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::string seq = std::to_string(201 + i);
        EXPECT_EQ(rows[i].at("pdb_asym_id"), "A") << i;
        EXPECT_EQ(rows[i].at("pdb_seq_num"), seq) << i;
        EXPECT_EQ(rows[i].at("auth_asym_id"), "A") << i;
        EXPECT_EQ(rows[i].at("auth_seq_num"), seq) << i;
        EXPECT_EQ(rows[i].at("num"), std::to_string(i + 1)) << i;
    }
}

/// Components of the auth_convention_glycan residues, in order.
constexpr const char* AUTH_CONVENTION_COMPONENTS[] = {"NAG", "NAG", "BMA", "MAN", "MAN", "MAN"};

/// An mmCIF block whose only chain is a glycan, label asym B on author chain
/// B, with `_atom_site` author numbers \p author (one per residue, in order)
/// and a branch scheme whose pdb_* hold label values (chain B, the component,
/// num) and whose auth_* hold chain \p scheme_auth_chain, the component and
/// \p scheme_auth. Residues are NAG NAG BMA MAN MAN MAN, one C1 atom each.
std::string branch_scheme_glycan(const std::vector<int>& author, const std::string& scheme_auth_chain,
                                 const std::vector<int>& scheme_auth) {
    std::ostringstream text;
    text << "data_t\n#\n"
            "_entity.id 1\n_entity.type branched\n#\n"
            "_pdbx_entity_branch.entity_id 1\n_pdbx_entity_branch.type oligosaccharide\n#\n"
            "_struct_asym.id B\n_struct_asym.entity_id 1\n#\n"
            "loop_\n";
    for (const char* item : {"asym_id", "entity_id", "mon_id", "num", "pdb_asym_id", "pdb_mon_id", "pdb_seq_num",
                             "auth_asym_id", "auth_mon_id", "auth_seq_num", "hetero"}) {
        text << "_pdbx_branch_scheme." << item << "\n";
    }
    for (std::size_t k = 0; k < author.size(); ++k) {
        const std::string comp = AUTH_CONVENTION_COMPONENTS[k];
        text << "B 1 " << comp << " " << k + 1 << " B " << comp << " " << k + 1 << " " << scheme_auth_chain << " "
             << comp << " " << scheme_auth.at(k) << " n\n";
    }
    text << "#\nloop_\n";
    for (const char* item : {"group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
                             "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x",
                             "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv", "pdbx_formal_charge", "auth_seq_id",
                             "auth_comp_id", "auth_asym_id", "auth_atom_id", "pdbx_PDB_model_num"}) {
        text << "_atom_site." << item << "\n";
    }
    for (std::size_t k = 0; k < author.size(); ++k) {
        const std::string comp = AUTH_CONVENTION_COMPONENTS[k];
        text << "HETATM " << k + 1 << " C C1 . " << comp << " B 1 . ? " << 1.5 * static_cast<double>(k) << " "
             << 2.0 + static_cast<double>(k) << " 3.000 1.00 20.00 ? " << author[k] << " " << comp << " B C1 1\n";
    }
    text << "#\n";
    return text.str();
}

/// branch_scheme_glycan in the convention some non-wwPDB writers use: the
/// scheme's auth_* hold the `_atom_site` author values (chain B, \p author)
/// while pdb_* hold label values.
std::string auth_convention_glycan(const std::vector<int>& author) {
    return branch_scheme_glycan(author, "B", author);
}

/// "chain component number" of \p row's pdb_* (\p prefix "pdb") or auth_*
/// (\p prefix "auth") items.
std::string scheme_triple(const std::map<std::string, std::string>& row, const std::string& prefix) {
    return row.at(prefix + "_asym_id") + " " + row.at(prefix + "_mon_id") + " " + row.at(prefix + "_seq_num");
}

/// Reads auth_convention_glycan(\p author) and checks its premise: each
/// residue's label asym is its author chain B, and the scheme rows read back
/// as written. Returns each residue's "chain component number", in atom order.
std::vector<std::string> auth_convention_premise(const std::string& text, const std::vector<int>& author) {
    const Structure s = MmcifDocument(text, "t").read_block(0);
    std::vector<std::string> residues;
    for (const Chain& c : s.models.at(0).chains) {
        for (const Residue& r : c.residues) {
            EXPECT_EQ(r.label_asym_id, c.auth_id);
            EXPECT_EQ(c.auth_id, "B");
            residues.push_back(c.auth_id + " " + r.name + " " + std::to_string(r.seq_num));
        }
    }
    EXPECT_EQ(residues.size(), author.size());
    const auto rows = row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme");
    EXPECT_EQ(rows.size(), author.size());
    for (std::size_t k = 0; k < rows.size() && k < author.size(); ++k) {
        const std::string comp = AUTH_CONVENTION_COMPONENTS[k];
        const std::string num = std::to_string(k + 1);
        const std::map<std::string, std::string> expected = {
            {"asym_id", "B"},      {"entity_id", "1"},    {"mon_id", comp},
            {"num", num},          {"pdb_asym_id", "B"},  {"pdb_mon_id", comp},
            {"pdb_seq_num", num},  {"auth_asym_id", "B"}, {"auth_mon_id", comp},
            {"auth_seq_num", std::to_string(author[k])},  {"hetero", "n"}};
        EXPECT_EQ(rows[k], expected) << k;
    }
    return residues;
}

/// spec 10.2: a source whose auth_* hold the coordinates' author values and
/// whose pdb_* hold label values, with author numbers one past num, names
/// residue NAG 2 by row 2's pdb_* (B NAG 2) as well as by row 1's auth_*.
/// auth_* name every residue and pdb_* only some, so auth_* match first and
/// the unedited rewrite keeps every row.
TEST(Roundtrip, BranchSchemeAuthConventionOffsetNumbersKeepRows) {
    const std::vector<int> author = {2, 3, 4, 5, 6, 7};
    const std::string text = auth_convention_glycan(author);
    const std::vector<std::string> residues = auth_convention_premise(text, author);
    const auto source = row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(source.size(), 6u);
    ASSERT_EQ(residues.size(), 6u);
    EXPECT_EQ(scheme_triple(source[1], "pdb"), residues[0]);
    std::ostringstream out;
    write_mmcif_block(MmcifDocument(text, "t").read_block(0), out);
    EXPECT_EQ(row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme"), source);
}

/// spec 10.2: MAN 5 and MAN 6 swap author numbers, so pdb_* and auth_* each
/// name all six residues and only the residues matched in source order tell
/// the conventions apart. auth_* keep all six in order and match first, so
/// the unedited rewrite keeps every row.
TEST(Roundtrip, BranchSchemeAuthConventionPermutedNumbersKeepRows) {
    const std::vector<int> author = {1, 2, 3, 4, 6, 5};
    const std::string text = auth_convention_glycan(author);
    const std::vector<std::string> residues = auth_convention_premise(text, author);
    const auto source = row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(source.size(), 6u);
    std::set<std::string> pdb_names;
    std::set<std::string> auth_names;
    for (const auto& row : source) {
        pdb_names.insert(scheme_triple(row, "pdb"));
        auth_names.insert(scheme_triple(row, "auth"));
    }
    for (const std::string& r : residues) {
        EXPECT_EQ(pdb_names.count(r), 1u) << r;
        EXPECT_EQ(auth_names.count(r), 1u) << r;
    }
    std::ostringstream out;
    write_mmcif_block(MmcifDocument(text, "t").read_block(0), out);
    EXPECT_EQ(row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme"), source);
}

/// Known limit (spec 7.2): in a wwPDB-convention glycan, whose pdb_* hold the
/// `_atom_site` author values and whose auth_* hold distinct depositor
/// numbers (N MAN 204, N MAN 205), MAN 4 and MAN 5 trade numbers while the
/// rest keep theirs. Each then matches the other's row by pdb_*, so each row
/// keeps the depositor auth_* of the row it matched, not its own residue's:
/// the residue now numbered 5 gets N MAN 205. Nothing gets a fresh row.
TEST(Roundtrip, BranchSchemeSwappedSameComponentNumbersKeepMatchedRowsAuth) {
    const std::string text = branch_scheme_glycan({1, 2, 3, 4, 5, 6}, "N", {201, 202, 203, 204, 205, 206});
    const auto source = row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(source.size(), 6u);
    Structure s = MmcifDocument(text, "t").read_block(0);
    ASSERT_EQ(s.models.at(0).chains.size(), 1u);
    std::vector<Residue>& residues = s.models[0].chains[0].residues;
    ASSERT_EQ(residues.size(), 6u);
    ASSERT_EQ(residues[3].name, "MAN");
    ASSERT_EQ(residues[4].name, "MAN");
    ASSERT_EQ(residues[3].seq_num, 4);
    ASSERT_EQ(residues[4].seq_num, 5);
    std::swap(residues[3].seq_num, residues[4].seq_num);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 6u);
    // Rows follow the atoms: the residue at atom position 3 (now MAN 5) has
    // source row 4, and the one at position 4 (now MAN 4) has source row 3,
    // each renumbered num as the edited subchain's rows are.
    const std::size_t matched[] = {0, 1, 2, 4, 3, 5};
    for (std::size_t i = 0; i < rows.size(); ++i) {
        std::map<std::string, std::string> expected = source[matched[i]];
        expected["num"] = std::to_string(i + 1);
        EXPECT_EQ(rows[i], expected) << i;
    }
    EXPECT_EQ(scheme_triple(rows[3], "pdb"), "B MAN 5");
    EXPECT_EQ(scheme_triple(rows[3], "auth"), "N MAN 205");
    EXPECT_EQ(scheme_triple(rows[4], "pdb"), "B MAN 4");
    EXPECT_EQ(scheme_triple(rows[4], "auth"), "N MAN 204");
}

/// 1A14's glycan (subchain D, on ASN 200 of chain N) is a remediated entry:
/// its `_atom_site` author values (A NAG 1 .. A MAN 6) sit in pdb_asym_id,
/// pdb_mon_id and pdb_seq_num, while auth_* keep the depositor's original
/// numbering (N NAG 200, N MAN 200 for the BMA). The writer must keep those.
TEST(Roundtrip, GlycoproteinBranchSchemeUnchangedWhenUnedited) {
    const std::string text = read_text_file(fixture_path("1a14.cif.gz"));
    std::ostringstream out;
    write_mmcif_block(MmcifDocument(text, "1a14").read_block(0), out);
    EXPECT_EQ(row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme"),
              row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme"));
}

/// A residue added to 1A14's glycan gets wwPDB's values: the PDB-format
/// (author) chain, component and number in pdb_* and auth_*, and the next
/// num; the kept rows keep the depositor's auth_* values.
TEST(Roundtrip, GlycoproteinBranchSchemeNewResidueFollowsWwpdb) {
    Structure s = MmcifDocument(read_text_file(fixture_path("1a14.cif.gz")), "1a14").read_block(0);
    bool inserted = false;
    for (Chain& chain : s.models[0].chains) {
        const auto last = std::find_if(chain.residues.begin(), chain.residues.end(), [](const Residue& r) {
            return r.label_asym_id == "D" && r.name == "MAN" && r.seq_num == 6;
        });
        if (last == chain.residues.end()) continue;
        Residue added = *last;
        added.seq_num = 7;
        for (Atom& a : added.atoms) {
            a.xyz.z += 5.0;
            a.serial += 1000;
        }
        chain.residues.insert(last + 1, added);
        inserted = true;
        break;
    }
    ASSERT_TRUE(inserted);
    std::ostringstream text;
    write_mmcif_block(s, text);
    const auto rows = row_maps(MmcifDocument(text.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 7u);
    const std::map<std::string, std::string> expected = {
        {"asym_id", "D"},       {"entity_id", "4"},    {"mon_id", "MAN"},     {"num", "7"},
        {"pdb_asym_id", "A"},   {"pdb_mon_id", "MAN"}, {"pdb_seq_num", "7"},  {"auth_asym_id", "A"},
        {"auth_mon_id", "MAN"}, {"auth_seq_num", "7"}, {"hetero", "n"}};
    EXPECT_EQ(rows[6], expected);
    const char* const kept_auth_mon[] = {"NAG", "NAG", "MAN", "MAN", "MAN", "MAN"};
    for (std::size_t i = 0; i < 6; ++i) {
        EXPECT_EQ(rows[i].at("num"), std::to_string(i + 1)) << i;
        EXPECT_EQ(rows[i].at("pdb_asym_id"), "A") << i;
        EXPECT_EQ(rows[i].at("pdb_seq_num"), std::to_string(i + 1)) << i;
        EXPECT_EQ(rows[i].at("auth_asym_id"), "N") << i;
        EXPECT_EQ(rows[i].at("auth_mon_id"), kept_auth_mon[i]) << i;
        EXPECT_EQ(rows[i].at("auth_seq_num"), "200") << i;
    }
}

/// Renumbered 1A14 glycan residues (A 1..6 -> A 101..106) find their rows by
/// subchain and component. pdb_* must follow `_atom_site`'s new author
/// numbers, and auth_*, which differed from pdb_* in the source (the
/// depositor's N 200), are kept.
TEST(Roundtrip, GlycoproteinBranchSchemeFollowsRenumberedGlycan) {
    const std::string text = read_text_file(fixture_path("1a14.cif.gz"));
    Structure s = MmcifDocument(text, "1a14").read_block(0);
    int renumbered = 0;
    for (Chain& chain : s.models[0].chains) {
        for (Residue& r : chain.residues) {
            if (r.label_asym_id != "D") continue;
            r.seq_num += 100;
            ++renumbered;
        }
    }
    ASSERT_EQ(renumbered, 6);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    const auto source = row_maps(MmcifDocument(text, "s").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 6u);
    ASSERT_EQ(source.size(), 6u);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        std::map<std::string, std::string> expected = source[i];
        expected["pdb_seq_num"] = std::to_string(101 + i);
        EXPECT_EQ(rows[i], expected) << i;
    }
}

/// 1A14's branch scheme after MAN 4 of glycan subchain D is deleted and a copy
/// of MAN 6 is added as MAN 7, after MAN 6 or where MAN 4 was (\p in_place).
std::vector<std::map<std::string, std::string>> glycoprotein_scheme_after_replacing_man4(bool in_place) {
    Structure s = MmcifDocument(read_text_file(fixture_path("1a14.cif.gz")), "1a14").read_block(0);
    bool replaced = false;
    for (Chain& chain : s.models[0].chains) {
        const auto in_d = [](const char* name, int seq) {
            return [name, seq](const Residue& r) {
                return r.label_asym_id == "D" && r.name == name && r.seq_num == seq;
            };
        };
        const auto man4 = std::find_if(chain.residues.begin(), chain.residues.end(), in_d("MAN", 4));
        if (man4 == chain.residues.end()) continue;
        const std::ptrdiff_t where = man4 - chain.residues.begin();
        chain.residues.erase(man4);
        const auto man6 = std::find_if(chain.residues.begin(), chain.residues.end(), in_d("MAN", 6));
        if (man6 == chain.residues.end()) break;
        Residue added = *man6;
        added.seq_num = 7;
        for (Atom& a : added.atoms) {
            a.xyz.z += 5.0;
            a.serial += 1000;
        }
        chain.residues.insert(in_place ? chain.residues.begin() + where : man6 + 1, added);
        replaced = true;
        break;
    }
    EXPECT_TRUE(replaced);
    std::ostringstream text;
    write_mmcif_block(s, text);
    return row_maps(MmcifDocument(text.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
}

/// A MAN deleted from 1A14's glycan and a different MAN added must not share
/// a row: the added residue's row carries its own author values in pdb_* and
/// auth_* (wwPDB's new-row values), not the deleted MAN 4's depositor auth_*
/// (N MAN 200), wherever the added residue sits. The kept rows keep theirs.
TEST(Roundtrip, GlycoproteinBranchSchemeDeletePlusAddGetsNewRow_A14) {
    for (const bool in_place : {false, true}) {
        SCOPED_TRACE(in_place ? "in place" : "at end");
        const auto rows = glycoprotein_scheme_after_replacing_man4(in_place);
        ASSERT_EQ(rows.size(), 6u);
        const std::size_t added = in_place ? 3 : 5;
        const std::map<std::string, std::string> expected = {
            {"asym_id", "D"},       {"entity_id", "4"},    {"mon_id", "MAN"},     {"num", std::to_string(added + 1)},
            {"pdb_asym_id", "A"},   {"pdb_mon_id", "MAN"}, {"pdb_seq_num", "7"},  {"auth_asym_id", "A"},
            {"auth_mon_id", "MAN"}, {"auth_seq_num", "7"}, {"hetero", "n"}};
        EXPECT_EQ(rows[added], expected);
        const std::vector<std::string> kept_pdb_seq = {"1", "2", "3", "5", "6"};
        std::size_t k = 0;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i == added) continue;
            EXPECT_EQ(rows[i].at("num"), std::to_string(i + 1)) << i;
            EXPECT_EQ(rows[i].at("pdb_seq_num"), kept_pdb_seq[k++]) << i;
            EXPECT_EQ(rows[i].at("auth_asym_id"), "N") << i;
            EXPECT_EQ(rows[i].at("auth_seq_num"), "200") << i;
        }
    }
}

/// A partial renumber (Decisions: a partially renumbered glycan gets fresh
/// scheme rows): renumbering only MAN 4 of 1A14's glycan subchain D gives it
/// a new row with its new author values in pdb_* and auth_*; the depositor's
/// N MAN 200 is not kept for it. The other residues keep theirs, and the
/// edited subchain numbers num 1..n.
TEST(Roundtrip, GlycoproteinBranchSchemePartialRenumberGetsFreshRow_A14) {
    Structure s = MmcifDocument(read_text_file(fixture_path("1a14.cif.gz")), "1a14").read_block(0);
    int renumbered = 0;
    for (Chain& chain : s.models[0].chains) {
        for (Residue& r : chain.residues) {
            if (r.label_asym_id != "D" || r.name != "MAN" || r.seq_num != 4) continue;
            r.seq_num = 104;
            ++renumbered;
        }
    }
    ASSERT_EQ(renumbered, 1);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto rows = row_maps(MmcifDocument(out.str(), "w").raw_categories(0), "_pdbx_branch_scheme");
    ASSERT_EQ(rows.size(), 6u);
    std::size_t fresh = rows.size();
    for (std::size_t i = 0; i < rows.size(); ++i) {
        EXPECT_EQ(rows[i].at("num"), std::to_string(i + 1)) << i;
        if (rows[i].at("pdb_seq_num") == "104") {
            fresh = i;
            continue;
        }
        EXPECT_EQ(rows[i].at("auth_asym_id"), "N") << i;
        EXPECT_EQ(rows[i].at("auth_seq_num"), "200") << i;
    }
    ASSERT_LT(fresh, rows.size());
    EXPECT_EQ(rows[fresh].at("pdb_asym_id"), "A");
    EXPECT_EQ(rows[fresh].at("pdb_mon_id"), "MAN");
    EXPECT_EQ(rows[fresh].at("auth_asym_id"), "A");
    EXPECT_EQ(rows[fresh].at("auth_mon_id"), "MAN");
    EXPECT_EQ(rows[fresh].at("auth_seq_num"), "104");
}

/// The wwPDB PDB file of 1A14 numbers its glycan as the mmCIF branch scheme's
/// pdb_* items do (A NAG 1 .. A MAN 6, not the depositor's N 200), the
/// convention the writer's new rows follow.
TEST(Roundtrip, GlycoproteinPdbFileMatchesBranchSchemePdbItems) {
    OEChem::oemolistream ifs(fixture_path("1a14.pdb.gz"));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    const Structure pdb = from_oemol(mol);
    std::vector<std::map<std::string, std::string>> glycan;
    for (const Chain& chain : pdb.models[0].chains) {
        for (const Residue& r : chain.residues) {
            if (chain.auth_id != "A" || (r.name != "NAG" && r.name != "BMA" && r.name != "MAN")) continue;
            glycan.push_back({{"pdb_asym_id", chain.auth_id}, {"pdb_mon_id", r.name},
                              {"pdb_seq_num", std::to_string(r.seq_num)}});
        }
    }
    std::vector<std::map<std::string, std::string>> scheme;
    for (const auto& row :
         row_maps(MmcifDocument(read_text_file(fixture_path("1a14.cif.gz")), "s").raw_categories(0),
                  "_pdbx_branch_scheme")) {
        scheme.push_back({{"pdb_asym_id", row.at("pdb_asym_id")}, {"pdb_mon_id", row.at("pdb_mon_id")},
                          {"pdb_seq_num", row.at("pdb_seq_num")}});
    }
    ASSERT_EQ(scheme.size(), 6u);
    EXPECT_EQ(glycan, scheme);
}

TEST(Roundtrip, Lossless_A14) { expect_lossless("1a14.pdb.gz"); }

// --- bridge metadata passes (spec 9.3, last bullet) ---------------------------------------

std::vector<PdbRecord> pairs_of(const OEChem::OEMolBase& mol) {
    std::vector<PdbRecord> out;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out.emplace_back(p->GetTag(), p->GetValue());
    return out;
}

void set_pairs(OEChem::OEMolBase& mol, const std::vector<PdbRecord>& records) {
    OEChem::OEClearPDBData(mol);
    for (const PdbRecord& r : records) OEChem::OEAddPDBData(mol, r.first, r.second);
}

/// 3HTB read from mmCIF.
void read_htb(OEChem::OEGraphMol& mol) {
    to_oemol(MmcifDocument(read_text_file(fixture_path("3htb.cif.gz")), "3htb").read_block(0), 0, mol);
    ASSERT_TRUE(OEChem::OEHasMMCIFData(mol));
}

/// from_oemol -> write -> parse; returns the written categories and the
/// structure read back.
std::vector<RawCategory> write_and_parse(const OEChem::OEMolBase& mol, Structure* back = nullptr) {
    std::ostringstream text;
    write_mmcif_block(from_oemol(mol), text);
    const MmcifDocument doc(text.str(), "w");
    if (back != nullptr) *back = doc.read_block(0);
    return doc.raw_categories(0);
}

std::string value_of(const std::vector<RawCategory>& cats, const std::string& category,
                     const std::string& item, std::size_t row = 0) {
    const RawCategory* c = find_category(cats, category);
    if (c == nullptr) return "<no category>";
    const int col = column(*c, item);
    if (col < 0 || row >= c->rows.size()) return "<no value>";
    return c->rows[row][static_cast<std::size_t>(col)];
}

/// Every item of \p category except \p skip keeps its source value.
void expect_other_items_intact(const std::vector<RawCategory>& before, const std::vector<RawCategory>& after,
                               const std::string& category, const std::string& skip) {
    const RawCategory* src = find_category(before, category);
    ASSERT_NE(src, nullptr) << category;
    for (const std::string& item : src->items) {
        if (lower(item) == lower(skip)) continue;
        EXPECT_EQ(value_of(after, category, item), value_of(before, category, item)) << category << "." << item;
    }
}

TEST(Roundtrip, EditedSeqresReplacesEntityPolySeq) {
    OEChem::OEGraphMol mol;
    read_htb(mol);
    std::vector<PdbRecord> pairs = pairs_of(mol);
    bool edited = false;
    for (PdbRecord& r : pairs) {
        // "  1 A  164  MET ASN ..." -> first residue GLY.
        if (r.first == "SEQRES" && r.second.compare(0, 6, "   1 A") == 0) {
            const std::size_t met = r.second.find("MET");
            ASSERT_NE(met, std::string::npos);
            r.second.replace(met, 3, "GLY");
            edited = true;
            break;
        }
    }
    ASSERT_TRUE(edited);
    set_pairs(mol, pairs);
    const auto cats = write_and_parse(mol);
    const RawCategory* seq = find_category(cats, "_entity_poly_seq");
    ASSERT_NE(seq, nullptr);
    EXPECT_EQ(value_of(cats, "_entity_poly_seq", "num"), "1");
    EXPECT_EQ(value_of(cats, "_entity_poly_seq", "mon_id"), "GLY");
    EXPECT_EQ(value_of(cats, "_entity_poly_seq", "mon_id", 1), "ASN");
    // An owned category's unmodelled item survives pass 2.
    EXPECT_NE(value_of(cats, "_entity", "formula_weight"), "?");
    EXPECT_NE(value_of(cats, "_entity", "formula_weight"), "<no value>");
}

TEST(Roundtrip, RemovedRemark2ClearsEveryResolutionItem) {
    OEChem::OEGraphMol mol;
    read_htb(mol);
    const std::string em = "\n_em_3d_reconstruction.id 1\n_em_3d_reconstruction.entry_id 3HTB\n"
                           "_em_3d_reconstruction.resolution 1.81\n"
                           "_em_3d_reconstruction.resolution_method 'FSC 0.143 CUT-OFF'\n";
    OEChem::OESetMMCIFData(mol, OEChem::OEGetMMCIFData(mol) + em);
    const std::vector<RawCategory> before = write_and_parse(mol);
    ASSERT_EQ(value_of(before, "_refine", "ls_d_res_high"), "1.81");
    ASSERT_EQ(value_of(before, "_em_3d_reconstruction", "resolution"), "1.81");

    std::vector<PdbRecord> pairs;
    for (const PdbRecord& r : pairs_of(mol)) {
        if (remark_number(r) != 2) pairs.push_back(r);
    }
    ASSERT_LT(pairs.size(), pairs_of(mol).size());
    set_pairs(mol, pairs);
    Structure back;
    const auto after = write_and_parse(mol, &back);
    EXPECT_EQ(value_of(after, "_refine", "ls_d_res_high"), "?");
    EXPECT_EQ(value_of(after, "_reflns", "d_resolution_high"), "?");
    EXPECT_EQ(value_of(after, "_em_3d_reconstruction", "resolution"), "?");
    expect_other_items_intact(before, after, "_refine", "ls_d_res_high");
    expect_other_items_intact(before, after, "_reflns", "d_resolution_high");
    expect_other_items_intact(before, after, "_em_3d_reconstruction", "resolution");
    EXPECT_NE(value_of(after, "_entity", "formula_weight"), "?");

    // Not back on re-read either: no resolution, no REMARK 2.
    EXPECT_FALSE(back.meta.resolution.has_value());
    for (const PdbRecord& r : to_pdb_records(back)) EXPECT_NE(remark_number(r), 2) << r.second;
    OEChem::OEGraphMol again;
    to_oemol(back, 0, again);
    for (const PdbRecord& r : pairs_of(again)) EXPECT_NE(remark_number(r), 2) << r.second;
}

TEST(Roundtrip, RemovedHeaderClearsDepositionDate) {
    OEChem::OEGraphMol mol;
    read_htb(mol);
    const std::vector<RawCategory> before = write_and_parse(mol);
    ASSERT_EQ(value_of(before, "_pdbx_database_status", "recvd_initial_deposition_date"), "2009-06-11");
    OEChem::OEDeletePDBData(mol, "HEADER");
    Structure back;
    const auto after = write_and_parse(mol, &back);
    EXPECT_EQ(value_of(after, "_pdbx_database_status", "recvd_initial_deposition_date"), "?");
    expect_other_items_intact(before, after, "_pdbx_database_status", "recvd_initial_deposition_date");
    EXPECT_TRUE(back.meta.deposition_date.empty());
    EXPECT_NE(value_of(after, "_entity", "formula_weight"), "?");
}

TEST(Roundtrip, UneditedMoleculeKeepsEntityFormulaWeight) {
    OEChem::OEGraphMol mol;
    read_htb(mol);
    const std::vector<RawCategory> source =
        MmcifDocument(read_text_file(fixture_path("3htb.cif.gz")), "3htb").raw_categories(0);
    const auto after = write_and_parse(mol);
    const RawCategory* entity = find_category(source, "_entity");
    ASSERT_NE(entity, nullptr);
    for (std::size_t row = 0; row < entity->rows.size(); ++row)
        EXPECT_EQ(value_of(after, "_entity", "formula_weight", row), value_of(source, "_entity", "formula_weight", row));
}

// --- Task 24: records the codec cannot re-render pass through ----------------

/// A glycine and a residue-free header: HEADER_LINES go before the atoms.
std::string glycine_pdb(const std::string& header_lines) {
    return header_lines + R"(ATOM      1  N   GLY A   1       0.000   0.000   0.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       1.458   0.000   0.000  1.00 10.00           C
ATOM      3  C   GLY A   1       2.009   1.420   0.000  1.00 10.00           C
ATOM      4  O   GLY A   1       1.251   2.390   0.000  1.00 10.00           O
TER       5      GLY A   1
END
)";
}

/// A HEADER whose text from column 63 is \p id: wider than the 4-column idCode.
std::string header_with_id(const std::string& classification, const std::string& date, const std::string& id) {
    return "HEADER    " + fixed(classification, 40) + fixed(date, 12) + id + "\n";
}

/// Maestro puts the entry title where the idCode goes; P1PK0 must not become P1PK.
TEST(Roundtrip, Lossless_MaestroHeader) {
    const std::string header = header_with_id("", "", "P1PK0");
    const std::string via = expect_lossless_text("maestro_header.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}

/// MOE writes a free-form name there (IL2-CD25, "NSD2 - MODEL", 1ZMV_-_protein).
TEST(Roundtrip, Lossless_MoeHeader) {
    for (const char* id : {"IL2-CD25", "NSD2 - MODEL", "1ZMV_-_protein"}) {
        const std::string header = header_with_id("SIGNALING PROTEIN", "01-JAN-20", id);
        const std::string via = expect_lossless_text("moe_header.pdb", glycine_pdb(header));
        EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)}))
            << via;
    }
}

/// An ISO date in the date columns cannot be decoded, so the line is kept.
TEST(Roundtrip, Lossless_IsoDateHeader) {
    const std::string header = "HEADER    HYDROLASE                               2007-08-20  9ZZX\n";
    const std::string via = expect_lossless_text("iso_date_header.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}

/// spec 10.1: a 4-character-id non-re-renderable HEADER keeps its line through
/// PDB -> mmCIF -> PDB although mmCIF read-back sets both id_code and entry_id.
TEST(Roundtrip, Lossless_IsoDateHeaderWithPdbId) {
    const std::string header = header_with_id("TRANSFERASE", "2007-08-20", "1ABC");
    const std::string via = expect_lossless_text("iso_date_pdb_id.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}

/// The non-PDB id case: typed into _entry.id and _struct_keywords, and the
/// line still survives.
TEST(Roundtrip, NonWwpdbHeaderIsTypedInMmcif) {
    const std::string header = header_with_id("SIGNALING PROTEIN", "01-JAN-20", "IL2-CD25");
    Structure s;
    from_pdb_records({{"HEADER", header.substr(6, header.size() - 7)}}, s);
    std::ostringstream written;
    write_mmcif_block(s, written);
    const std::string cif = written.str();
    // Parsed values, not a text search: the _oeio_pdb_record row holds the
    // whole line, so a search would pass with _entry.id and
    // _struct_keywords.pdbx_keywords missing.
    Structure back;
    read_metadata_text(cif, back);
    EXPECT_EQ(back.meta.entry_id, "IL2-CD25") << cif;
    EXPECT_EQ(back.meta.classification, "SIGNALING PROTEIN") << cif;
    EXPECT_EQ(back.meta.deposition_date, "2020-01-01") << cif;
    EXPECT_EQ(back.meta.header_verbatim, s.meta.header_verbatim) << cif;
    const std::string via = expect_lossless_text("moe_typed_header.pdb", glycine_pdb(header));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{header.substr(0, header.size() - 1)})) << via;
}

/// HEADER lines of the PDB view of \p s.
std::vector<std::string> pdb_headers(const Structure& s) {
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(s)) if (r.first == "HEADER") headers.push_back(join_line(r));
    return headers;
}

/// spec 10.1: a loose HEADER's 4-character id replaces an entry id the
/// Structure already held (from_oemol pass 2 keeps its MMCIF block's), so
/// _entry.id carries the HEADER's id and the line survives mmCIF. With no id
/// after the date nothing is decoded, and the held entry id stays.
TEST(Roundtrip, LooseHeaderIdReplacesStaleEntryId) {
    const std::string header = header_with_id("TRANSFERASE", "2007-08-20", "1ABC");
    const std::string line = header.substr(0, header.size() - 1);
    Structure s;
    s.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", line.substr(6)}}, s);
    EXPECT_EQ(s.meta.id_code, "1ABC");
    EXPECT_TRUE(s.meta.entry_id.empty());
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_EQ(written.str().find("OLD1"), std::string::npos) << written.str();
    Structure back;
    read_metadata_text(written.str(), back);
    EXPECT_EQ(back.meta.entry_id, "1ABC");
    EXPECT_EQ(back.meta.header_verbatim, s.meta.header_verbatim);
    EXPECT_EQ(pdb_headers(back), (std::vector<std::string>{line}));

    const std::string bare = "HEADER    HYDROLASE                               2007-08-20";
    Structure kept;
    kept.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", bare.substr(6)}}, kept);
    EXPECT_EQ(kept.meta.entry_id, "OLD1");
    EXPECT_TRUE(kept.meta.id_code.empty());
    std::ostringstream kept_written;
    write_mmcif_block(kept, kept_written);
    Structure kept_back;
    read_metadata_text(kept_written.str(), kept_back);
    EXPECT_EQ(kept_back.meta.entry_id, "OLD1");
    EXPECT_EQ(pdb_headers(kept_back), (std::vector<std::string>{bare}));
}

/// A HEADER that re-renders as wwPDB's (the mapped branch) follows the loose
/// branch's id rule: its idCode replaces an entry id held from the MMCIF
/// block, so an edited idCode reaches _entry.id. Without an idCode the held
/// id stays.
TEST(Roundtrip, RenderedHeaderIdReplacesStaleEntryId) {
    Structure s;
    s.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", "    TRANSFERASE                             20-AUG-07   1ABC"}}, s);
    EXPECT_EQ(s.meta.id_code, "1ABC");
    EXPECT_TRUE(s.meta.header_verbatim.empty());
    EXPECT_TRUE(s.meta.entry_id.empty());
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_EQ(written.str().find("OLD1"), std::string::npos) << written.str();
    Structure back;
    read_metadata_text(written.str(), back);
    EXPECT_EQ(back.meta.entry_id, "1ABC");

    Structure kept;
    kept.meta.entry_id = "OLD1";
    from_pdb_records({{"HEADER", "    TRANSFERASE                             20-AUG-07"}}, kept);
    EXPECT_EQ(kept.meta.entry_id, "OLD1");
}

/// An old 80-column HEADER (idCode and line number repeated in columns 73-80,
/// as the 1981 1CRN entry had) writes its idCode alone to _entry.id, and the
/// PDB view keeps the line verbatim through mmCIF.
TEST(Roundtrip, OldFormatHeaderWritesItsIdCode) {
    const std::string line = "HEADER    PLANT SEED PROTEIN                      30-APR-81   1CRN      1CRN   3";
    Structure s;
    from_pdb_records({split_line(line)}, s);
    std::ostringstream written;
    write_mmcif_block(s, written);
    Structure back;
    read_metadata_text(written.str(), back);
    EXPECT_EQ(back.meta.entry_id, "1CRN") << written.str();
    EXPECT_EQ(back.meta.id_code, "1CRN");
    EXPECT_EQ(pdb_headers(back), (std::vector<std::string>{line}));
    const std::string via = expect_lossless_text("old_format_header.pdb", glycine_pdb(line + "\n"));
    EXPECT_EQ(lines_starting(via, "HEADER"), (std::vector<std::string>{line})) << via;
}

/// After an edit, mmCIF carries neither the verbatim line nor the
/// fingerprint, and the PDB view holds only the regenerated HEADER.
TEST(Roundtrip, EditedNonWwpdbHeaderLeavesNoStaleCarrier) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    s.meta.classification = "HYDROLASE";
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_EQ(written.str().find("header_verbatim"), std::string::npos) << written.str();
    EXPECT_EQ(written.str().find("SIGNALING PROTEIN"), std::string::npos) << written.str();
    // The block has no _atom_site, so it is read the way an OEChem MMCIF block is.
    Structure back;
    read_metadata_text(written.str(), back);
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(back)) if (r.first == "HEADER") headers.push_back(join_line(r));
    ASSERT_EQ(headers.size(), 1u);
    EXPECT_NE(headers[0].find("HYDROLASE"), std::string::npos);
}

/// Phenix omits Z; the CRYST1 line must not gain "   1".
TEST(Roundtrip, Lossless_PhenixCryst1NoZ) {
    const std::string cryst1 = "CRYST1   50.000   60.000   70.000  90.00  90.00  90.00 P 21 21 21";
    const std::string via = expect_lossless_text("phenix_cryst1.pdb", het_test_pdb(std::string(EDO_HET) + cryst1 + "\n"));
    EXPECT_EQ(lines_starting(via, "CRYST1"), (std::vector<std::string>{cryst1})) << via;
}

/// Maestro continues HETNAM text from column 16 and splits words at column
/// 70, so "PYRAZOL-4-YL" spans the lines as "PYRAZO" + "L-4-YL".
TEST(Roundtrip, Lossless_MaestroHetnamColumn16) {
    const std::string first = "2-[4-(1-METHYL-1H-PYRAZOL-4-YL)PHENYL]ETHANE-1,2-PYRAZO";
    ASSERT_EQ(first.size(), 55u);
    const std::string hetnam = "HETNAM     EDO " + first + "\nHETNAM   2 EDO L-4-YL-DIOL\n";
    const std::string via = expect_lossless_text("maestro_hetnam.pdb", het_test_pdb(std::string(EDO_HET) + hetnam));
    EXPECT_EQ(lines_starting(via, "HETNAM"),
              (std::vector<std::string>{"HETNAM     EDO " + first, "HETNAM   2 EDO L-4-YL-DIOL"}))
        << via;
}

/// A glycerol with A/B conformers: HET counts both (12) while the molecule
/// keeps one conformer (6 atoms).
TEST(Roundtrip, Lossless_AltLocLigandHetCount) {
    std::string atoms;
    const char* names[] = {"C1", "O1", "C2", "O2", "C3", "O3"};
    int serial = 6;
    for (char alt : {'A', 'B'}) {
        for (int i = 0; i < 6; ++i) {
            char line[96];
            std::snprintf(line, sizeof line, "HETATM%5d  %-3s%cGOL A 301    %8.3f%8.3f%8.3f  0.50 20.00           %c\n",
                          serial++, names[i], alt, 6.0 + i, alt == 'A' ? 0.0 : 0.3, 0.0, names[i][0]);
            atoms += line;
        }
    }
    const std::string text = std::string("HEADER    TEST STRUCTURE                          01-JAN-20   9ZZW\n") +
                             "HET    GOL  A 301      12\n" + glycine_pdb("").substr(0, glycine_pdb("").rfind("END")) +
                             atoms + "END\n";
    const std::string via = expect_lossless_text("altloc_gol.pdb", text);
    EXPECT_EQ(lines_starting(via, "HET   "), (std::vector<std::string>{"HET    GOL  A 301      12"})) << via;
}

/// Maestro IFD lists HET ZN before HET LIG although LIG's atoms come first.
TEST(Roundtrip, Lossless_HetOrderKept) {
    const std::string text = std::string("HEADER    TEST STRUCTURE                          01-JAN-20   9ZZV\n") +
                             "HET     ZN  A 402       1\nHET    LIG  A 401       2\n" +
                             glycine_pdb("").substr(0, glycine_pdb("").rfind("END")) +
                             "HETATM    6  C1  LIG A 401       6.000   0.000   0.000  1.00 20.00           C\n"
                             "HETATM    7  O1  LIG A 401       6.000   1.430   0.000  1.00 20.00           O\n"
                             "HETATM    8 ZN    ZN A 402       9.000   0.000   0.000  1.00 20.00          ZN\n"
                             "END\n";
    const std::string via = expect_lossless_text("het_order.pdb", text);
    EXPECT_EQ(lines_starting(via, "HET   "),
              (std::vector<std::string>{"HET     ZN  A 402       1", "HET    LIG  A 401       2"}))
        << via;
}

/// wwPDB entry 1AON (21 chains in one assembly): the header records of the
/// entry and the atoms of every residue a LINK, SSBOND or SITE record names,
/// so the partners resolve to real atoms. wwPDB wraps the REMARK 350 chain
/// list as 10, 9 and 2 chains.
TEST(Roundtrip, Lossless_AndChainsOver12) {
    const std::string text = read_text_file(fixture_path("1aon_trim.pdb.gz"));
    const std::string via = expect_lossless_text("1aon_trim.pdb", text);
    EXPECT_EQ(lines_starting(via, "LINK"), lines_starting(text, "LINK"));
    EXPECT_EQ(lines_starting(via, "SSBOND"), lines_starting(text, "SSBOND"));
    EXPECT_EQ(lines_starting(via, "SITE"), lines_starting(text, "SITE"));
    std::vector<std::string> chains;
    for (const std::string& line : lines_starting(via, "REMARK 350")) {
        if (line.find("CHAINS:") != std::string::npos) chains.push_back(line);
    }
    EXPECT_EQ(chains, (std::vector<std::string>{
                          "REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B, C, D, E, F, G, H, I, J,",
                          "REMARK 350                    AND CHAINS: K, L, M, N, O, P, Q, R, S,",
                          "REMARK 350                    AND CHAINS: T, U"}))
        << via;
}

/// LINK partners whose atoms the file does not have: mmCIF has no element
/// item for a partner, so a magnesium ion's must follow from its names
/// ("MG  " stays left-aligned, not " MG ").
TEST(Roundtrip, Lossless_LinkToAbsentIon) {
    const std::string links =
        "LINK         O2A ADP A   1                MG    MG A 550     1555   1555  2.17\n"
        "LINK         OD1 ASP A  87                MG    MG A 550     1555   1555  2.38\n";
    const std::string via = expect_lossless_text("link_absent_ion.pdb", glycine_pdb(links));
    EXPECT_EQ(lines_starting(via, "LINK").size(), 2u) << via;
}

/// HEM FE is absent from the atoms: the reader's name rule would guess "F"
/// from " FE " and misalign the atom name; _oeio_conn_element carries FE.
TEST(Roundtrip, Lossless_LinkToAbsentHemIron) {
    const std::string links =
        "LINK         NE2 HIS A  93                FE   HEM A 201     1555   1555  2.10\n";
    const std::string via = expect_lossless_text("link_absent_hem_fe.pdb", glycine_pdb(links));
    EXPECT_EQ(lines_starting(via, "LINK").size(), 1u) << via;
}

/// Two biomolecules whose BIOMT serials both start at 1 with different
/// matrices: typed assembly categories in mmCIF, and the same REMARK 350 back.
TEST(Roundtrip, Lossless_RepeatedBiomtSerials) {
    const std::string r350 = R"(REMARK 350
REMARK 350 COORDINATES FOR A COMPLETE MULTIMER REPRESENTING THE KNOWN
REMARK 350 BIOLOGICALLY SIGNIFICANT OLIGOMERIZATION STATE OF THE
REMARK 350 MOLECULE CAN BE GENERATED BY APPLYING BIOMT TRANSFORMATIONS
REMARK 350 GIVEN BELOW.  BOTH NON-CRYSTALLOGRAPHIC AND
REMARK 350 CRYSTALLOGRAPHIC OPERATIONS ARE GIVEN.
REMARK 350
REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350
REMARK 350 BIOMOLECULE: 2
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A
REMARK 350   BIOMT1   1 -1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000 -1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
)";
    const std::string via = expect_lossless_text("repeated_biomt.pdb", het_test_pdb(std::string(EDO_HET) + r350));
    OEChem::oemolistream ifs;
    const std::string path = ::testing::TempDir() + "repeated_biomt.pdb";
    {
        std::ofstream out(path);
        out << het_test_pdb(std::string(EDO_HET) + r350);
    }
    ASSERT_TRUE(ifs.open(path));
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    std::ostringstream cif;
    write_mmcif_block(from_oemol(mol), cif);
    std::remove(path.c_str());
    EXPECT_NE(cif.str().find("_pdbx_struct_assembly_gen"), std::string::npos);
    EXPECT_EQ(cif.str().find("BIOMOLECULE"), std::string::npos);
    EXPECT_EQ(lines_starting(via, "REMARK 350   BIOMT1").size(), 2u) << via;
}

/// REMARK 350 chains B and C have no atoms, and B is also the label subchain
/// of chain A's EDO: the chains travel in `_oeio_assembly_chains`, since
/// `asym_id_list` names label subchains only.
TEST(Roundtrip, Lossless_AssemblyChainsWithoutAtoms) {
    const std::string r350 = R"(REMARK 350
REMARK 350 COORDINATES FOR A COMPLETE MULTIMER REPRESENTING THE KNOWN
REMARK 350 BIOLOGICALLY SIGNIFICANT OLIGOMERIZATION STATE OF THE
REMARK 350 MOLECULE CAN BE GENERATED BY APPLYING BIOMT TRANSFORMATIONS
REMARK 350 GIVEN BELOW.  BOTH NON-CRYSTALLOGRAPHIC AND
REMARK 350 CRYSTALLOGRAPHIC OPERATIONS ARE GIVEN.
REMARK 350
REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B, C
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
)";
    const std::string text = het_test_pdb(std::string(EDO_HET) + r350);
    const std::string via = expect_lossless_text("assembly_absent_chains.pdb", text);
    EXPECT_EQ(lines_starting(via, "REMARK 350 APPLY"),
              (std::vector<std::string>{"REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B, C"}))
        << via;
    const Structure s = structure_via_mmcif("assembly_absent_chains2.pdb", text);
    ASSERT_EQ(s.assemblies.size(), 1u);
    ASSERT_EQ(s.assemblies[0].gens.size(), 1u);
    EXPECT_EQ(s.assemblies[0].gens[0].chains, (std::vector<std::string>{"A", "B", "C"}));
}

/// A token whose literal value is "." or "?" is a value, not a stand-in for
/// an item's.
TEST(Roundtrip, Lossless_CompndTokenLiteralNullMarkers) {
    const std::string compnd = "COMPND    MOL_ID: 1;\n"
                               "COMPND   2 ENGINEERED: YES;\n"
                               "COMPND   3 MOLECULE: TEST PROTEIN;\n"
                               "COMPND   4 BIOLOGICAL_UNIT: .;\n"
                               "COMPND   5 OTHER_DETAILS: ?\n";
    const std::string via = expect_lossless_text("compnd_literal_null.pdb", het_test_pdb(compnd));
    EXPECT_EQ(lines_starting(via, "COMPND").size(), 5u) << via;
    Structure s = structure_via_mmcif("compnd_literal_null2.pdb", het_test_pdb(compnd));
    const std::vector<SpecToken>& tokens = named_entity(s).compnd;
    EXPECT_NE(std::find(tokens.begin(), tokens.end(), SpecToken{"BIOLOGICAL_UNIT", "."}), tokens.end());
    EXPECT_NE(std::find(tokens.begin(), tokens.end(), SpecToken{"OTHER_DETAILS", "?"}), tokens.end());
}

/// A COMPND CHAIN list written another way than oeio would ("A,B") is kept
/// privately; an edit of the entity's chains must still reach it.
TEST(Roundtrip, CompndChainTokenFollowsStrandEdit) {
    const std::string compnd = "COMPND    MOL_ID: 1;\n"
                               "COMPND   2 MOLECULE: TEST PROTEIN;\n"
                               "COMPND   3 CHAIN: A,B\n";
    Structure s = structure_via_mmcif("compnd_chain_edit.pdb", het_test_pdb(compnd));
    Entity& e = named_entity(s);
    ASSERT_NE(std::find(e.compnd.begin(), e.compnd.end(), SpecToken{"CHAIN", "A,B"}), e.compnd.end());
    e.strand_ids = {"A"};
    Structure t = mmcif_round_trip(s);
    const std::vector<SpecToken>& tokens = named_entity(t).compnd;
    EXPECT_NE(std::find(tokens.begin(), tokens.end(), SpecToken{"CHAIN", "A"}), tokens.end());
}

/// Free text that is a lone "?" or "." is written quoted in mmCIF and must
/// not come back as a null (an empty title, no keywords).
TEST(Roundtrip, Lossless_FreeTextThatIsANullMarker) {
    const std::string via = expect_lossless_text("null_marker_text.pdb", het_test_pdb("TITLE     ?\nKEYWDS    .\n"));
    EXPECT_EQ(lines_starting(via, "TITLE"), std::vector<std::string>{"TITLE     ?"}) << via;
    EXPECT_EQ(lines_starting(via, "KEYWDS"), std::vector<std::string>{"KEYWDS    ."}) << via;
}

/// Block names from repeated and long titles stay unique ignoring case and
/// within CIF's 75 characters; every record still comes back.
TEST(Roundtrip, BlockNamesOfARecordStreamAreValidCif) {
    std::vector<Record> records;
    for (const char* title : {"Mol", "MOL", "mol", "a very long title that goes on and on well past the seventy five "
                                                   "characters a CIF block code may hold"}) {
        Structure s = MmcifDocument(std::string("data_t\n") + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
        records.push_back({std::move(s), title});
    }
    records.push_back(records.back());
    const MmcifDocument doc(write_blocks(std::move(records)), "names");
    ASSERT_EQ(doc.num_blocks(), 5u);
    std::set<std::string> names;
    for (std::size_t b = 0; b < doc.num_blocks(); ++b) {
        EXPECT_LE(doc.block_name(b).size(), 75u);
        names.insert(lower(doc.block_name(b)));
    }
    EXPECT_EQ(names.size(), 5u);
}

/// The `_entity_poly_seq` rows of \p text as (entity_id, num, mon_id).
std::vector<std::vector<std::string>> poly_seq_rows(const std::string& text) {
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "rows");
    gemmi::cif::Block block = doc.blocks.at(0);
    std::vector<std::vector<std::string>> rows;
    for (const auto& row : block.find("_entity_poly_seq.", {"entity_id", "num", "mon_id"})) {
        rows.push_back({row[0], row[1], row[2]});
    }
    return rows;
}

/// Entity id -> sequence, for comparing sequences across a round trip.
std::map<std::string, std::vector<std::string>> sequences_of(const Structure& s) {
    std::map<std::string, std::vector<std::string>> out;
    for (const Entity& e : s.entities) {
        if (!e.sequence.empty()) out[e.id] = e.sequence;
    }
    return out;
}

/// A Schrodinger file's sequences use label variants (ALA1, SER1). An
/// unedited molecule must render the SEQRES its pairs hold, so pass 2 does
/// not run and the block's sequences come back exactly (spec 10.4).
TEST(Roundtrip, SchrodingerUneditedKeepsItsSequences) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const Structure s = MmcifDocument(source, "s").read_block(0);
    ASSERT_FALSE(poly_seq_rows(source).empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    // The exact rows: entity ids, num values and mon_ids, ALA1 and SER1 included.
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// Renames every residue of \p mol called \p from to \p to.
void rename_residues(OEChem::OEMolBase& mol, const std::string& from, const std::string& to) {
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != from) continue;
        r.SetName(to);
        OEChem::OEAtomSetResidue(atom, r);
    }
}

/// A residue the caller renames in the OEMol (GLY to ALA) must not be taken
/// for a label variant: the block's sequence and SEQRES stay as they were,
/// and nothing passes through (the block's recorded SEQRES names keep GLY).
TEST(Roundtrip, RenamedResidueIsNotTakenForAVariant) {
    const Structure s = MmcifDocument(passthrough_compnd_with_seqres("A"), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    rename_residues(mol, "GLY", "ALA");
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    1  GLY"})) << text;
}

/// Removing the SEQRES pairs is an edit: pass 2 runs, so the written
/// sequences are not the block's rows with their variant ids (spec 10.4).
TEST(Roundtrip, SchrodingerSeqresRemovalIsAnEdit) {
    const Structure s = MmcifDocument(
        oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        if (std::string(p->GetTag()) != "SEQRES") pairs.emplace_back(p->GetTag(), p->GetValue());
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_NE(sequences_of(back), sequences_of(s)) << text;
    // Pass 2 renders no SEQRES for the shared chain, so no entity keeps a
    // sequence and the block writes no `_entity_poly_seq` at all.
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_EQ(text.find("_entity_poly_seq"), std::string::npos) << text;
}

/// from_oemol keeps the SEQRES names the block recorded, one per sequence
/// id, unmapped ones included (spec 10.5).
TEST(Roundtrip, FromOemolRecordsSeqresNames) {
    const Structure s = MmcifDocument(
        oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(from_oemol(mol).meta.seqres_names,
              (std::map<std::string, std::string>{{"ALA1", "ALA"}, {"CYS", "CYS"}, {"GLY", "GLY"}, {"SER1", "SER"}}));
}

/// Pass 2 resets the metadata, but the recorded SEQRES names survive it, so
/// SEQRES read there still renders under them (spec 10.5).
TEST(Roundtrip, PairsPassKeepsSeqresNames) {
    const Structure s = MmcifDocument(
        oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const Structure back = from_oemol(mol);
    // Only pass 2 reads the pairs, so the added REMARK in the result shows
    // it ran.
    const std::vector<std::string> remarks = record_lines(back, "REMARK");
    EXPECT_NE(std::find(remarks.begin(), remarks.end(), "REMARK  99 FORCES THE PAIRS PASS"), remarks.end());
    EXPECT_EQ(back.meta.seqres_names,
              (std::map<std::string, std::string>{{"ALA1", "ALA"}, {"CYS", "CYS"}, {"GLY", "GLY"}, {"SER1", "SER"}}));
}

/// The Schrodinger fixture as read.
Structure schrodinger_structure() {
    return MmcifDocument(oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")),
                         "s").read_block(0);
}

/// Replaces \p from with \p to in every SEQRES pair of \p mol.
void edit_seqres(OEChem::OEMolBase& mol, const std::string& from, const std::string& to) {
    std::vector<std::pair<std::string, std::string>> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES") {
            for (std::size_t at = value.find(from); at != std::string::npos; at = value.find(from, at + to.size()))
                value.replace(at, from.size(), to);
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
}

/// \p block without its `_oeio_seqres_names` loop (it ends at the next `#`
/// line the writer prints after every table), as 0.7.3 and earlier wrote it.
std::string without_seqres_names(std::string block) {
    const std::size_t start = block.find("loop_\n_oeio_seqres_names.");
    if (start == std::string::npos) return block;
    const std::size_t end = block.find("\n#\n", start);
    block.erase(start, end == std::string::npos ? std::string::npos : end + 3 - start);
    return block;
}

/// The backlog case: the residue at the ALA1 position renamed in the OEMol
/// (ALA to VAL), pairs untouched. The block's recorded SEQRES names still map
/// ALA1 to ALA, so the block renders the pairs' SEQRES, pass 2 does not run,
/// and the sequences come back as read (spec 10.5).
TEST(Roundtrip, SchrodingerRenamedVariantResidueKeepsSequences) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// The same rename with pass 2 forced: chain R splits and both entities keep
/// their sequences.
TEST(Roundtrip, SchrodingerRenamedVariantResidueKeepsSequencesInPass2) {
    const Structure s = schrodinger_structure();
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    rename_residues(mol, "ALA", "VAL");
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// A SEQRES pair edited at a variant position is still an edit: the shared
/// chain cannot be split, so it passes through as text.
TEST(Roundtrip, SchrodingerEditedVariantSeqresIsAnEdit) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    edit_seqres(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// The residue and its SEQRES pair renamed alike read as a pair edit (0.7.3
/// kept the block's sequence and dropped the edited SEQRES; spec 10.5 makes
/// this change on purpose).
TEST(Roundtrip, SchrodingerResidueAndSeqresRenamedAlikeIsAnEdit) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    edit_seqres(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// A block without `_oeio_seqres_names` (written by 0.7.3 or earlier) keeps
/// the section 10.4 inference, so the rename loses the shared chain's
/// sequences, as in 0.7.3.
TEST(Roundtrip, BlockWithoutSeqresNamesKeepsTheResidueInference) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    const std::string block = without_seqres_names(OEChem::OEGetMMCIFData(mol));
    ASSERT_EQ(block.find("_oeio_seqres_names"), std::string::npos) << block;
    OEChem::OESetMMCIFData(mol, block);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("SEQRES"), std::string::npos) << text;
}

/// Entity 1 (sequence HIS, its residue named HIE, Amber style) and entity 2
/// (GLY) share author chain A, so one SEQRES block holds both.
std::string three_character_variant_sharing_chain_a() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 HIS
2 1 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . HIS A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 HIE A N  1\n"
                          "ATOM   2 C CA . HIS A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 HIE A CA 1\n"
                          "ATOM   3 N N  . GLY B 2 1 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY B 2 1 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n");
}

/// A three-character label variant (HIS labelled, HIE author) on a shared
/// chain, unedited: the recorded SEQRES names map it, pass 2 does not run,
/// and both sequences are kept (section 10.4's known limit, lifted in 10.5).
TEST(Roundtrip, ThreeCharacterVariantOnSharedChainKeepsSequences) {
    const Structure s = MmcifDocument(three_character_variant_sharing_chain_a(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    ASSERT_EQ(before, (std::map<std::string, std::vector<std::string>>{{"1", {"HIS"}}, {"2", {"GLY"}}}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// The same with pass 2 forced: the chain R that two entities share keeps
/// both sequences (spec 10.4).
TEST(Roundtrip, SchrodingerPass2KeepsSharedChainSequences) {
    const Structure s =
        MmcifDocument(oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// Entity 1 (sequence HIS GLY, its HIS residue named HIE, Amber style) alone
/// on author chain A.
std::string three_character_variant_on_own_chain() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 HIS
1 2 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . HIS A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 HIE A N  1\n"
                          "ATOM   2 C CA . HIS A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 HIE A CA 1\n"
                          "ATOM   3 N N  . GLY A 1 2 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY A 1 2 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n");
}

/// A three-character label variant on a chain of its own, unedited: the
/// sequence keeps the label id HIS (0.7.3 ran pass 2 and wrote HIE).
TEST(Roundtrip, ThreeCharacterVariantOnOwnChainKeepsTheLabelId) {
    const Structure s = MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0);
    ASSERT_EQ(sequences_of(s), (std::map<std::string, std::vector<std::string>>{{"1", {"HIS", "GLY"}}}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// The text each of \p hops OEMol round trips of \p text writes: mmCIF read,
/// to_oemol, from_oemol, mmCIF write, the next hop reading what this one wrote.
std::vector<std::string> oemol_hops(std::string text, int hops) {
    std::vector<std::string> out;
    for (int hop = 0; hop < hops; ++hop) {
        OEChem::OEGraphMol mol;
        to_oemol(MmcifDocument(text, "hop").read_block(0), 0, mol);
        text = write_blocks({record_of(mol)});
        out.push_back(text);
    }
    return out;
}

/// After one hop a three-character variant's written label_comp_id is the
/// variant (HIS, spec 10.6; HIE before), so the next molecule's SEQRES pairs
/// say HIS: this guards the sequences on every hop.
TEST(Roundtrip, ThreeCharacterVariantKeepsSequencesOverThreeHops) {
    for (const std::string& source : {three_character_variant_on_own_chain(),
                                      three_character_variant_sharing_chain_a()}) {
        const auto before = sequences_of(MmcifDocument(source, "t").read_block(0));
        ASSERT_FALSE(before.empty()) << source;
        const std::vector<std::string> hops = oemol_hops(source, 3);
        for (std::size_t hop = 0; hop < hops.size(); ++hop) {
            const Structure back = MmcifDocument(hops[hop], "w").read_block(0);
            EXPECT_EQ(sequences_of(back), before) << "hop " << hop + 1 << "\n" << hops[hop];
            EXPECT_EQ(hops[hop].find("SEQRES"), std::string::npos) << "hop " << hop + 1 << "\n" << hops[hop];
        }
    }
}

/// The Schrodinger fixture, unedited, through two hops keeps its sequences
/// on both (0.7.3 lost them on the second).
TEST(Roundtrip, SchrodingerUneditedKeepsSequencesOnASecondHop) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::vector<std::string> hops = oemol_hops(source, 2);
    for (std::size_t hop = 0; hop < hops.size(); ++hop) {
        EXPECT_EQ(poly_seq_rows(hops[hop]), poly_seq_rows(source)) << "hop " << hop + 1 << "\n" << hops[hop];
        EXPECT_EQ(hops[hop].find("SEQRES"), std::string::npos) << "hop " << hop + 1 << "\n" << hops[hop];
    }
}

/// The Schrodinger fixture with a `_pdbx_poly_seq_scheme` whose pdb_mon_id
/// holds the label ids (ALA1, SER1), as some exports write it.
std::string schrodinger_with_label_scheme() {
    std::string text = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::size_t at = text.find("loop_\n_struct_conn.");
    EXPECT_NE(at, std::string::npos);
    text.insert(at, R"(loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
_pdbx_poly_seq_scheme.pdb_seq_num
_pdbx_poly_seq_scheme.pdb_mon_id
_pdbx_poly_seq_scheme.pdb_strand_id
A 1 1 ALA1 45 ALA1 R
A 1 2 GLY  46 GLY  R
A 1 3 CYS  47 CYS  R
B 2 1 CYS  60 CYS  R
B 2 2 GLY  61 GLY  R
B 2 3 SER1 62 SER1 R
)");
    return text;
}

/// A source scheme naming the label ids does not decide the SEQRES names:
/// the unedited molecule keeps its sequences.
TEST(Roundtrip, SourceSchemeHoldingLabelIdsKeepsSequences) {
    const std::string source = schrodinger_with_label_scheme();
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(source, "s").read_block(0), 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// Entity 1 (sequence ALA1 GLY, Schrodinger style) on a chain of its own.
std::string variant_on_own_chain() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA1
1 2 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . ALA1 A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA A N  1\n"
                          "ATOM   2 C CA . ALA1 A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 ALA A CA 1\n"
                          "ATOM   3 N N  . GLY  A 1 2 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY  A 1 2 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n");
}

/// An unrelated pair edit forces pass 2; the chain's SEQRES is unedited, so
/// the three-character variant keeps its label id HIS (0.7.4 wrote HIE).
TEST(Roundtrip, ThreeCharacterVariantOnOwnChainKeepsTheLabelIdInPass2) {
    const Structure s = MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"HIS", "GLY"}}})) << text;
}

/// The same for a variant SEQRES cannot hold (ALA1; 0.7.4 wrote ALA).
TEST(Roundtrip, VariantOnOwnChainKeepsTheLabelIdInPass2) {
    const Structure s = MmcifDocument(variant_on_own_chain(), "t").read_block(0);
    ASSERT_EQ(sequences_of(s), (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1", "GLY"}}}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// Without recorded names (a block written by 0.7.3 or earlier) the 10.4
/// inference maps the hint ALA1 to ALA, so the variant is kept there too.
TEST(Roundtrip, VariantOnOwnChainKeepsTheLabelIdInPass2WithoutRecordedNames) {
    const Structure s = MmcifDocument(variant_on_own_chain(), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = without_seqres_names(OEChem::OEGetMMCIFData(mol));
    ASSERT_EQ(block.find("_oeio_seqres_names"), std::string::npos) << block;
    OEChem::OESetMMCIFData(mol, block);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), sequences_of(s)) << text;
}

/// A SEQRES edit that writes the recorded label id literally (HIS, recorded
/// as HIE) cannot be reproduced under the recorded names; it is read as
/// 0.7.3 read it, with the SEQRES names, instead of passing through.
TEST(Roundtrip, LiteralLabelIdSeqresEditIsReadAsBefore) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0), 0, mol);
    edit_seqres(mol, "HIE GLY", "HIE HIS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"HIE", "HIS"}}})) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// Pins the known limit of spec 10.6: in an old OEMol (no recorded names), a
/// residue at an ALA1 position and its SEQRES pair renamed alike (to VAL)
/// keep ALA1, because the 10.4 inference takes the residue's new name.
TEST(Roundtrip, OldBlockSingleEntityRenameAlikeKeepsTheVariant) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(variant_on_own_chain(), "t").read_block(0), 0, mol);
    const std::string block = without_seqres_names(OEChem::OEGetMMCIFData(mol));
    ASSERT_EQ(block.find("_oeio_seqres_names"), std::string::npos) << block;
    OEChem::OESetMMCIFData(mol, block);
    rename_residues(mol, "ALA", "VAL");
    edit_seqres(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1", "GLY"}}})) << text;
}

/// The label_comp_id of every residue of models[0] named \p name.
std::set<std::string> label_ids_of(const Structure& s, const std::string& name) {
    std::set<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.name == name) out.insert(r.label_comp_id);
        }
    }
    return out;
}

const Component* find_component(const Structure& s, const std::string& id) {
    const auto it = std::find_if(s.components.begin(), s.components.end(),
                                 [&id](const Component& c) { return c.id == id; });
    return it == s.components.end() ? nullptr : &*it;
}

/// A SEQRES edit the recorded names cannot reproduce but the records alone
/// can (HIE GLY to HIS GLY) is read as the SEQRES names say; the recorded
/// names are cleared, so the HIE label id is not restored as HIS.
TEST(Roundtrip, FallbackReadClearsTheRecordedNames) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(three_character_variant_on_own_chain(), "t").read_block(0), 0, mol);
    edit_seqres(mol, "HIE GLY", "HIS GLY");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), (std::map<std::string, std::vector<std::string>>{{"1", {"HIS", "GLY"}}})) << text;
    EXPECT_EQ(label_ids_of(back, "HIE"), (std::set<std::string>{"HIE"})) << text;
}

/// An unedited variant residue gets its label id back after an OEMol hop
/// (0.7.4 wrote ALA and SER), with a component for it (spec 10.6).
TEST(Roundtrip, SchrodingerHopRestoresVariantLabelIds) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::string text = oemol_hops(source, 1).front();
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "ALA"), (std::set<std::string>{"ALA1"})) << text;
    EXPECT_EQ(label_ids_of(back, "SER"), (std::set<std::string>{"SER1"})) << text;
    // A bare component (id only) would have no type or name; these come from the block's _chem_comp rows.
    for (const auto& [id, name] : {std::pair<const char*, const char*>{"ALA1", "ALANINE"}, {"SER1", "SERINE"}}) {
        const Component* c = find_component(back, id);
        ASSERT_NE(c, nullptr) << id << "\n" << text;
        EXPECT_EQ(c->type, "L-peptide linking") << id;
        EXPECT_EQ(c->name, name) << id;
    }
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
}

/// The molecule built from that file carries chain R's SEQRES pair again
/// (0.7.4 had none from the second hop on).
TEST(Roundtrip, SchrodingerSecondHopMoleculeCarriesChainRSeqres) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    const std::string text = oemol_hops(source, 1).front();
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(text, "w").read_block(0), 0, mol);
    bool found = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        if (std::string(p->GetTag()) == "SEQRES" &&
            std::string(p->GetValue()).find("ALA GLY CYS CYS GLY SER") != std::string::npos)
            found = true;
    }
    EXPECT_TRUE(found) << text;
}

/// A three-character variant gets its label id back too (0.7.4 wrote HIE;
/// section 10.5's known limit, lifted in 10.6).
TEST(Roundtrip, ThreeCharacterVariantHopRestoresTheLabelId) {
    const std::string text = oemol_hops(three_character_variant_on_own_chain(), 1).front();
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "HIE"), (std::set<std::string>{"HIS"})) << text;
}

/// A residue renamed in the OEMol keeps its new name as its label id, and
/// the sequences are kept (round 5).
TEST(Roundtrip, RenamedVariantResidueKeepsItsNameAsLabelId) {
    const std::string source = oeio::structure::read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger_structure(), 0, mol);
    rename_residues(mol, "ALA", "VAL");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(label_ids_of(back, "VAL"), (std::set<std::string>{"VAL"})) << text;
    EXPECT_EQ(poly_seq_rows(text), poly_seq_rows(source)) << text;
}

/// Two tokenless entities without atoms that share chain A, each with its own
/// sequence.
std::string two_atomless_entities_sharing_a() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
3 water WATER
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
1 2 SER
2 1 ALA
)") + PASSTHROUGH_COMPND +
           atom_site_with("HETATM 1 O O  . HOH B 3 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
}

/// An entity with a variant sequence (ALA1) that owns a chain of its own (C,
/// listed first because it holds the atoms) and also shares chain A with
/// another entity: the single-owner block C stores author names first, and the
/// unedited shared block A must still be accepted (order-independent check).
std::string variant_entity_on_own_and_shared_chain() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' C,A
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA1
2 1 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . ALA1 C 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA C N  1\n"
                          "ATOM   2 C CA . ALA1 C 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 ALA C CA 1\n");
}

TEST(Roundtrip, SharedChainSplitDoesNotDependOnChainOrder) {
    const Structure s = MmcifDocument(variant_entity_on_own_and_shared_chain(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    ASSERT_EQ(before, (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1"}}, {"2", {"GLY"}}}));
    ASSERT_EQ(record_lines(s, "SEQRES"),
              (std::vector<std::string>{"SEQRES   1 C    1  ALA", "SEQRES   1 A    2  ALA GLY"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
}

/// Entity 1 (variant sequence ALA1) lives on chains A and C, entity 2 on A
/// alone, and the shared chain A is listed before entity 2's own chain: the
/// relaxed single-owner branch of assign_sequences decides the shared block.
std::string variant_entity_sharing_chain_a_listed_first() {
    return std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'FIRST'
2 polymer 'SECOND'
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A,C
2 'polypeptide(L)' A
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA1
2 1 GLY
)") + PASSTHROUGH_COMPND +
           atom_site_with("ATOM   1 N N  . ALA1 A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 ALA A N  1\n"
                          "ATOM   2 C CA . ALA1 A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 ALA A CA 1\n"
                          "ATOM   3 N N  . GLY  B 2 1 ? 5.000 0.000 0.000 1.00 10.00 ? 2 GLY A N  1\n"
                          "ATOM   4 C CA . GLY  B 2 1 ? 6.458 0.000 0.000 1.00 10.00 ? 2 GLY A CA 1\n"
                          "ATOM   5 N N  . ALA1 C 1 1 ? 9.000 0.000 0.000 1.00 10.00 ? 1 ALA C N  1\n"
                          "ATOM   6 C CA . ALA1 C 1 1 ? 9.458 0.000 0.000 1.00 10.00 ? 1 ALA C CA 1\n");
}

/// Unedited, the molecule round-trips without pass 2: the block's rows come
/// back and no SEQRES passes through as text.
TEST(Roundtrip, SharedChainListedFirstKeepsSequencesUnedited) {
    const Structure s = MmcifDocument(variant_entity_sharing_chain_a_listed_first(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    ASSERT_EQ(before, (std::map<std::string, std::vector<std::string>>{{"1", {"ALA1"}}, {"2", {"GLY"}}}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
    EXPECT_EQ(text.find("SEQRES"), std::string::npos) << text;
}

/// With pass 2 forced, the relaxed single-owner branch accepts the shared
/// chain listed first and both entities keep their sequences.
TEST(Roundtrip, SharedChainListedFirstKeepsSequencesInPass2) {
    const Structure s = MmcifDocument(variant_entity_sharing_chain_a_listed_first(), "t").read_block(0);
    const std::map<std::string, std::vector<std::string>> before = sequences_of(s);
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back), before) << text;
}

TEST(Roundtrip, AtomlessEntitiesSharingAChainKeepBothSequences) {
    const Structure s = MmcifDocument(two_atomless_entities_sharing_a(), "t").read_block(0);
    ASSERT_EQ(record_lines(s, "SEQRES"), (std::vector<std::string>{"SEQRES   1 A    3  GLY SER ALA"}));
    const std::string text = written_after_pairs_pass(s);
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_EQ(sequences_of(back),
              (std::map<std::string, std::vector<std::string>>{{"1", {"GLY", "SER"}}, {"2", {"ALA"}}}))
        << text;
}

/// An edited shared SEQRES cannot be split without guessing, so it passes
/// through as before.
TEST(Roundtrip, EditedSharedSeqresPassesThrough) {
    const Structure s = MmcifDocument(two_atomless_entities_sharing_a(), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::pair<std::string, std::string>> pairs;
    bool edited = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        std::string value = p->GetValue();
        if (std::string(p->GetTag()) == "SEQRES" && value.find("GLY SER ALA") != std::string::npos) {
            value.replace(value.find("GLY SER ALA"), 11, "GLY THR ALA");
            edited = true;
        }
        pairs.emplace_back(p->GetTag(), value);
    }
    ASSERT_TRUE(edited);
    OEChem::OEClearPDBData(mol);
    for (const auto& [tag, value] : pairs) OEChem::OEAddPDBData(mol, tag, value);
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    EXPECT_TRUE(sequences_of(back).empty()) << text;
    EXPECT_NE(text.find("GLY THR ALA"), std::string::npos) << text;
}

/// Adds a HETATM ligand atom without label ids (no EntityID, no SubChainID),
/// as a docking program would.
void add_unlabelled_ligand(OEChem::OEGraphMol& mol) {
    OEChem::OEAtomBase* atom = mol.NewAtom(8);
    const float xyz[3] = {9.0f, 9.0f, 9.0f};
    mol.SetCoords(atom, xyz);
    OEChem::OEResidue r;
    r.SetName("LIG");
    r.SetChainID('L');
    r.SetResidueNumber(1);
    r.SetHetAtom(true);
    OEChem::OEAtomSetResidue(atom, r);
}

/// An unlabelled ligand does not hide which polymer entity a residue belongs
/// to, so the moved-entity rule still applies (spec 10.4).
TEST(Roundtrip, MovedEntityRuleIgnoresAnUnlabelledLigand) {
    const Structure s = MmcifDocument(passthrough_compnd_unsequenced("A,C"), "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    for (OESystem::OEIter<OEChem::OEAtomBase> atom = mol.GetAtoms(); atom; ++atom) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
        if (std::string(r.GetName()) != "GLY") continue;
        r.SetChainID('C');
        OEChem::OEAtomSetResidue(atom, r);
    }
    add_unlabelled_ligand(mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"C"})) << text;
}

/// The same holds for the pass-2 seed: an atomless entity keeps its sequence.
TEST(Roundtrip, SeqresSeedIgnoresAnUnlabelledLigand) {
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
2 water WATER
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id A
_entity_poly_seq.entity_id 1
_entity_poly_seq.num 1
_entity_poly_seq.mon_id GLY
)") + PASSTHROUGH_COMPND +
                            atom_site_with("HETATM 1 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    add_unlabelled_ligand(mol);
    OEChem::OEAddPDBData(mol, "REMARK", "  99 FORCES THE PAIRS PASS");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"A"})) << text;
}

/// A SEQRES the caller adds names the entity's strand: an entity listed on A
/// with its atoms on unlisted chain B, given a SEQRES for B, is written on B
/// with that SEQRES (spec 10.4).
TEST(Roundtrip, AddedSeqresNamesTheStrandOfARecordedEntity) {
    std::string cif = passthrough_compnd_unsequenced("A");
    // Atoms on author chain B, as in TokenlessUnsequencedUnlistedAtomChainKeepsTheListedChains.
    for (const char* row : {"? 5 GLY A N ", "? 5 GLY A CA"}) {
        const std::string from = row;
        std::string to = from;
        to[8] = 'B';
        const std::size_t at = cif.find(from);
        ASSERT_NE(at, std::string::npos);
        cif.replace(at, from.size(), to);
    }
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAddPDBData(mol, "SEQRES", "   1 B    1  GLY");
    const std::string text = write_blocks({record_of(mol)});
    const Structure back = MmcifDocument(text, "w").read_block(0);
    ASSERT_FALSE(back.entities.empty()) << text;
    EXPECT_EQ(back.entities[0].strand_ids, (Strands{"B"})) << text;
    EXPECT_EQ(back.entities[0].sequence, (std::vector<std::string>{"GLY"})) << text;
    EXPECT_EQ(record_lines(back, "SEQRES"), (std::vector<std::string>{"SEQRES   1 B    1  GLY"})) << text;
}

}  // namespace
