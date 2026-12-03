/// \file test_reader_parity.cpp
/// \brief Reader parity (spec 9.4.1): oeio reading a wwPDB `.cif` must give
/// the molecules OEChem's PDB reader gives for the matching `.pdb`.

#include <gtest/gtest.h>

#include <oechem.h>
#include <oesystem.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include "../../../src/structure/pdb_format.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/oemol_bridge.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {

using namespace oeio::structure;

using oeio::test::atoms_match;
using oeio::test::atoms_of;
using oeio::test::bonds_match;
using oeio::test::charges_match;

/// Mapped records only: wwPDB mmCIF has no carrier for REVDAT, JRNL or most
/// REMARKs, so spec 9.4.1 compares the mapped families.
std::string mapped_pairs(const OEChem::OEMolBase& mol, bool repair_compnd) {
    std::vector<PdbRecord> records;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        records.push_back({p->GetTag(), p->GetValue()});
    // OEChem's PDB reader drops the ';' after the first COMPND MOLECULE line.
    if (repair_compnd) records = repair_oechem_compnd(std::move(records));
    std::string text;
    for (const PdbRecord& r : records) {
        if (is_mapped_record(r)) text += join_line(r) + "\n";
    }
    return text;
}

/// Atoms, bonds and formal charges; no header.
void expect_same_molecule_atoms(const OEChem::OEMolBase& ours, const OEChem::OEMolBase& theirs) {
    ASSERT_EQ(ours.NumAtoms(), theirs.NumAtoms());
    const auto our_atoms = atoms_of(ours);
    const auto their_atoms = atoms_of(theirs);
    EXPECT_TRUE(atoms_match(our_atoms, their_atoms, ours, theirs));
    EXPECT_TRUE(bonds_match(ours, our_atoms, theirs, their_atoms));
    EXPECT_TRUE(charges_match(our_atoms, their_atoms));
}

void expect_same_molecule(const OEChem::OEMolBase& ours, const OEChem::OEMolBase& theirs) {
    expect_same_molecule_atoms(ours, theirs);
    EXPECT_EQ(std::string(ours.GetTitle()), std::string(theirs.GetTitle()));
    EXPECT_TRUE(oeio::test::pdb_logically_equal(mapped_pairs(theirs, true), mapped_pairs(ours, false)));
}

void expect_parity(const std::string& id) {
    const MmcifDocument doc(read_text_file(oeio::test::fixture_path(id + ".cif.gz")), id);
    const Structure s = doc.read_block(0);
    OEChem::oemolistream ifs(oeio::test::fixture_path(id + ".pdb.gz"));
    ASSERT_FALSE(s.models.empty());
    for (std::size_t m = 0; m < s.models.size(); ++m) {
        SCOPED_TRACE(id + " model index " + std::to_string(m));
        OEChem::OEGraphMol ours, theirs;
        to_oemol(s, m, ours);
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, theirs));
        expect_same_molecule(ours, theirs);
    }
    OEChem::OEGraphMol extra;
    EXPECT_FALSE(OEChem::OEReadMolecule(ifs, extra)) << id << ": OEChem read more records than models";
}

TEST(ReaderParity, Crn) { expect_parity("1crn"); }
TEST(ReaderParity, Htb) { expect_parity("3htb"); }
TEST(ReaderParity, L2y) { expect_parity("1l2y"); }
TEST(ReaderParity, Bna) { expect_parity("1bna"); }
TEST(ReaderParity, Aho) { expect_parity("1aho"); }
// 2BUK's nine metalc connections to three Ca ions stay data only, as
// OEChem's PDB reader leaves the Ca unbonded despite LINK and CONECT records.
TEST(ReaderParity, Buk) { expect_parity("2buk"); }

// Alternates chosen so that "first in file order", "highest occupancy" and
// "first alt loc of each atom" all disagree with OEChem, which keeps only
// alt loc ' ', 'A' or '1': N is B then A, CA is A (0.30) then B (0.70), CB
// is C, B, A, OG has only B and C, and ILE CB is '2' then '1'.
constexpr const char* ALT_LOC_PDB = R"(ATOM      1  N  BSER A   6       8.975   6.686  14.796  0.40  4.10           N
ATOM      2  N  ASER A   6       8.875   6.686  14.796  0.60  4.20           N
ATOM      3  CA ASER A   6       8.673   5.314  15.279  0.30  4.30           C
ATOM      4  CA BSER A   6       8.773   5.314  15.279  0.70  4.40           C
ATOM      5  C   SER A   6       8.753   4.376  14.083  1.00  4.99           C
ATOM      6  O   SER A   6       8.726   4.858  12.923  1.00  4.61           O
ATOM      7  CB CSER A   6       7.540   5.121  15.996  0.20  5.10           C
ATOM      8  CB BSER A   6       7.440   5.121  15.996  0.50  5.20           C
ATOM      9  CB ASER A   6       7.340   5.121  15.996  0.30  5.30           C
ATOM     10  OG BSER A   6       6.274   5.220  15.031  0.60  6.10           O
ATOM     11  OG CSER A   6       6.374   5.220  15.031  0.40  6.20           O
ATOM     12  N   ILE A   7       8.881   3.075  14.358  1.00  4.94           N
ATOM     13  CA  ILE A   7       8.912   2.083  13.258  1.00  6.33           C
ATOM     14  C   ILE A   7       7.581   2.090  12.506  1.00  5.32           C
ATOM     15  O   ILE A   7       7.670   2.031  11.245  1.00  6.85           O
ATOM     16  CB 2ILE A   7       9.307   0.677  13.924  0.60  8.10           C
ATOM     17  CB 1ILE A   7       9.207   0.677  13.924  0.40  8.20           C
TER      18      ILE A   7
END
)";

constexpr const char* ALT_LOC_CIF = R"(data_alt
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
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM  1 N N  B SER A 1 1 ? 8.975 6.686 14.796 0.40 4.10 6 SER A N  1
ATOM  2 N N  A SER A 1 1 ? 8.875 6.686 14.796 0.60 4.20 6 SER A N  1
ATOM  3 C CA A SER A 1 1 ? 8.673 5.314 15.279 0.30 4.30 6 SER A CA 1
ATOM  4 C CA B SER A 1 1 ? 8.773 5.314 15.279 0.70 4.40 6 SER A CA 1
ATOM  5 C C  . SER A 1 1 ? 8.753 4.376 14.083 1.00 4.99 6 SER A C  1
ATOM  6 O O  . SER A 1 1 ? 8.726 4.858 12.923 1.00 4.61 6 SER A O  1
ATOM  7 C CB C SER A 1 1 ? 7.540 5.121 15.996 0.20 5.10 6 SER A CB 1
ATOM  8 C CB B SER A 1 1 ? 7.440 5.121 15.996 0.50 5.20 6 SER A CB 1
ATOM  9 C CB A SER A 1 1 ? 7.340 5.121 15.996 0.30 5.30 6 SER A CB 1
ATOM 10 O OG B SER A 1 1 ? 6.274 5.220 15.031 0.60 6.10 6 SER A OG 1
ATOM 11 O OG C SER A 1 1 ? 6.374 5.220 15.031 0.40 6.20 6 SER A OG 1
ATOM 12 N N  . ILE A 1 2 ? 8.881 3.075 14.358 1.00 4.94 7 ILE A N  1
ATOM 13 C CA . ILE A 1 2 ? 8.912 2.083 13.258 1.00 6.33 7 ILE A CA 1
ATOM 14 C C  . ILE A 1 2 ? 7.581 2.090 12.506 1.00 5.32 7 ILE A C  1
ATOM 15 O O  . ILE A 1 2 ? 7.670 2.031 11.245 1.00 6.85 7 ILE A O  1
ATOM 16 C CB 2 ILE A 1 2 ? 9.307 0.677 13.924 0.60 8.10 7 ILE A CB 1
ATOM 17 C CB 1 ILE A 1 2 ? 9.207 0.677 13.924 0.40 8.20 7 ILE A CB 1
)";

/// Reads ALT_LOC_PDB with OEChem and ALT_LOC_CIF with to_oemol and compares
/// atoms, bonds and charges. The texts carry no header, so title and pairs
/// are left to the fixture tests.
void expect_alt_loc_parity(unsigned int pdb_flavor, unsigned int mmcif_flavor,
                           const std::string& expected_alt_locs) {
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ifs.SetFlavor(OEChem::OEFormat::PDB, pdb_flavor);
    ASSERT_TRUE(ifs.openstring(std::string(ALT_LOC_PDB)));
    OEChem::OEGraphMol theirs, ours;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, theirs));
    to_oemol(MmcifDocument(ALT_LOC_CIF, "alt").read_block(0), 0, ours, mmcif_flavor);

    std::string their_alt_locs;
    for (const OEChem::OEAtomBase* a : atoms_of(theirs))
        their_alt_locs += OEChem::OEAtomGetResidue(a).GetAlternateLocation();
    // Pins the observed OEChem rule itself, so a toolkit change shows up here
    // rather than only as an oeio parity failure.
    EXPECT_EQ(their_alt_locs, expected_alt_locs);
    expect_same_molecule_atoms(ours, theirs);
}

TEST(ReaderParity, AltLocRule) {
    // Default flavor: N(A) CA(A) C O CB(A), then ILE N CA C O CB(1).
    expect_alt_loc_parity(OEChem::OEIFlavor::PDB::Default, OEChem::OEIFlavor::MMCIF::DEFAULT,
                          "AA  A    1");
}

TEST(ReaderParity, AltLocFlagKeepsEveryAlternateInFileOrder) {
    expect_alt_loc_parity(OEChem::OEIFlavor::PDB::Default | OEChem::OEIFlavor::PDB::ALTLOC,
                          OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC,
                          "BAAB  CBABC    21");
}

}  // namespace
