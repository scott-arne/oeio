#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"

namespace {
using namespace oeio::structure;

std::vector<PdbRecord> roundtrip(const std::vector<PdbRecord>& in) {
    Structure s; from_pdb_records(in, s); return to_pdb_records(s);
}

void expect_roundtrip(const std::vector<PdbRecord>& in) {
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbAnnot, HelixSheet) {
    expect_roundtrip({
        {"HELIX ", "   1   1 ASN A    2  GLY A   12  1                                  11"},
        {"SHEET ", "   1   A 3 ARG A  14  LYS A  19  0"},
        {"SHEET ", "   2   A 3 TYR A  25  ILE A  29 -1  O  TYR A  25   N  ARG A  14"},
    });
}

TEST(PdbAnnot, SsbondLinkCispep) {
    expect_roundtrip({
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
        {"CISPEP", "   1 LYS A  162    ASN A  163          0       -10.12"},
    });
}

TEST(PdbAnnot, SsbondListsAlternateLocationBridgeOnce) {
    // mmCIF repeats a disulfide per alternate location (1AHO); SSBOND does not.
    Structure s;
    for (char alt : {'A', 'B'}) {
        Connection c;
        c.type = "disulf";
        c.serial = 1;
        c.p1.res = {"A", 12, ' ', "CYS"};
        c.p2.res = {"A", 63, ' ', "CYS"};
        c.p1.atom = c.p2.atom = "SG";
        c.p1.alt_loc = c.p2.alt_loc = alt;
        c.p1.symmetry = c.p2.symmetry = "1555";
        c.distance = alt == 'A' ? 2.014 : 2.003;
        s.connections.push_back(c);
    }
    const std::vector<PdbRecord> expected = {
        {"SSBOND", "   1 CYS A   12    CYS A   63                          1555   1555  2.01"}};
    EXPECT_EQ(to_pdb_records(s), expected);
}

TEST(PdbAnnot, SiteWithContinuation) {
    expect_roundtrip({
        {"SITE  ", "   1 AC1  5 ARG A  14  LYS A  19  ARG A 125  TRP A 126"},
        {"SITE  ", "   2 AC1  5 HOH A 213"},
    });
}

TEST(PdbAnnot, ParsesModel) {
    Structure s;
    from_pdb_records({
        {"HELIX ", "   1   1 ASN A    2  GLY A   12  1                                  11"},
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
        {"LINK  ", "       O   HOH A 300                 CA  ASP A   5A    1555   2655  2.40"},
        {"CISPEP", "   1 LYS A  162    ASN A  163          0       -10.12"},
        {"SITE  ", "   1 AC1  5 ARG A  14  LYS A  19  ARG A 125  TRP A 126"},
        {"SITE  ", "   2 AC1  5 HOH A 213"},
    }, s);
    ASSERT_EQ(s.helices.size(), 1u);
    EXPECT_EQ(s.helices[0].begin.name, "ASN");
    EXPECT_EQ(s.helices[0].end.seq_num, 12);
    EXPECT_EQ(s.helices[0].length, 11);
    ASSERT_EQ(s.connections.size(), 3u);
    EXPECT_EQ(s.connections[0].type, "disulf");
    EXPECT_EQ(s.connections[0].serial, 1);
    EXPECT_EQ(s.connections[0].p1.atom, "SG");
    EXPECT_EQ(s.connections[0].p1.element, "S");
    EXPECT_EQ(s.connections[0].p1.symmetry, "1555");
    ASSERT_TRUE(s.connections[0].distance.has_value());
    EXPECT_DOUBLE_EQ(*s.connections[0].distance, 2.0);
    EXPECT_EQ(s.connections[1].type, "metalc");
    EXPECT_EQ(s.connections[1].p1.atom, "ZN");
    EXPECT_EQ(s.connections[1].p1.element, "ZN");
    EXPECT_EQ(s.connections[1].p2.atom, "SG");
    EXPECT_EQ(s.connections[1].p2.element, "S");
    EXPECT_EQ(s.connections[2].type, "covale");
    EXPECT_EQ(s.connections[2].p2.res.icode, 'A');
    EXPECT_EQ(s.connections[2].p2.symmetry, "2655");
    ASSERT_EQ(s.cispeps.size(), 1u);
    EXPECT_DOUBLE_EQ(s.cispeps[0].angle, -10.12);
    ASSERT_EQ(s.sites.size(), 1u);
    EXPECT_EQ(s.sites[0].id, "AC1");
    EXPECT_EQ(s.sites[0].residues.size(), 5u);
    EXPECT_TRUE(s.extra_pdb_records.empty());
}

TEST(PdbAnnot, LinkVariantsRoundTrip) {
    expect_roundtrip({
        {"LINK  ", "       O   HOH A 300                 CA  ASP A   5A    1555   2655  2.40"},
        {"LINK  ", "      MG    MG B   1                HD11 LEU B   7     1555   1555"},
    });
}

TEST(PdbAnnot, SsbondWithoutDistanceRoundTrips) {
    expect_roundtrip({
        {"SSBOND", "   2 CYS A    5    CYS B    9A                         1555   1555"},
    });
}

TEST(PdbAnnot, AtomNameHelpers) {
    EXPECT_EQ(pdb_atom_name("SG", "S"), " SG ");
    EXPECT_EQ(pdb_atom_name("ZN", "ZN"), "ZN  ");
    EXPECT_EQ(pdb_atom_name("HD11", "H"), "HD11");
    EXPECT_EQ(pdb_atom_name("CA", "CA"), "CA  ");
    EXPECT_EQ(element_from_pdb_field(" SG "), "S");
    EXPECT_EQ(element_from_pdb_field("ZN  "), "ZN");
    EXPECT_EQ(element_from_pdb_field("HD11"), "H");
    EXPECT_EQ(element_from_pdb_field("1HG1"), "H");
    EXPECT_EQ(pdb_atom_name("1HG1", "H"), "1HG1");
}

TEST(PdbAnnot, SsbondAndLinkOnSameSgPairBothRoundTrip) {
    const std::vector<PdbRecord> in = {
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"LINK  ", "       SG  CYS A   3                 SG  CYS A  40     1555   1555  2.03"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());  // the LINK was mapped, not passed through
    EXPECT_EQ(s.connections.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, MissingMetalsClassifyAsMetalc) {
    for (const char* el : {"RA", "PU", "TH"}) {
        const std::string name = std::string(el) + "  ";
        const std::string rest = "      " + std::string(el) + std::string(4 - std::string(el).size(), ' ') +
                                 "  " + std::string(el) + " A 201                 SG  CYS A  97     1555   1555  2.31";
        Structure s; from_pdb_records({{"LINK  ", rest}}, s);
        ASSERT_EQ(s.connections.size(), 1u) << el;
        EXPECT_EQ(s.connections[0].type, "metalc") << el;
    }
}

TEST(PdbAnnot, ReversedExistingConnectionIsReplaced) {
    const PdbRecord link = {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"};
    Structure s;
    from_pdb_records({link}, s);
    std::swap(s.connections[0].p1, s.connections[0].p2);
    from_pdb_records({link}, s);
    ASSERT_EQ(s.connections.size(), 1u);
    EXPECT_EQ(s.connections[0].p1.atom, "ZN");
    EXPECT_EQ(to_pdb_records(s), std::vector<PdbRecord>{link});
}

// A record the writer cannot reproduce passes through, with its whole tag group.

TEST(PdbAnnot, MisalignedLinkPassesThrough) {
    // Two extra leading spaces put the atom name in the wrong columns.
    const std::vector<PdbRecord> in = {
        {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
        {"LINK  ", "        ZN    ZN A 202                 SG  CYS A 120     1555   1555  2.30"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.connections.empty());
    EXPECT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, OddSheetRegistrationPassesThroughWholeTag) {
    // Registration atoms in non-standard columns are not reproduced.
    const std::vector<PdbRecord> in = {
        {"SHEET ", "   1   A 2 ARG A  14  LYS A  19  0"},
        {"SHEET ", "   2   A 2 TYR A  25  ILE A  29 -1 O   TYR A  25  N   ARG A  14"},
        {"SHEET ", "   1   B 2 ARG A  44  LYS A  49  0"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.sheets.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, SiteWithBadContinuationPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"SITE  ", "   1 AC1  5 ARG A  14  LYS A  19  ARG A 125  TRP A 126"},
        {"SITE  ", "   3 AC1  5 HOH A 213"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.sites.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, SiteResidueCountMismatchPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"SITE  ", "   1 AC1  6 ARG A  14  LYS A  19  ARG A 125  TRP A 126"},
        {"SITE  ", "   2 AC1  6 HOH A 213"},
    };
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbAnnot, UnreproducibleHelixPassesThroughOnlyHelices) {
    // Blank length column: the writer would emit "    0".
    const std::vector<PdbRecord> in = {
        {"HELIX ", "   1   1 ASN A    2  GLY A   12  1"},
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.helices.empty());
    EXPECT_EQ(s.connections.size(), 1u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, SerialsAndOrderAreKeptAsRead) {
    expect_roundtrip({
        {"HELIX ", "   5   B ASN A    2  GLY A   12  1                                  11"},
        {"HELIX ", "   2   A ASN A   22  GLY A   32  5 comment                            11"},
        {"SSBOND", "   9 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"SSBOND", "   4 CYS A   50    CYS A   60                          1555   1555  2.05"},
        {"CISPEP", "   7 LYS A  162    ASN A  163          2       -10.12"},
        {"CISPEP", "   3 LYS A  172    ASN A  173          1         5.00"},
    });
}

TEST(PdbAnnot, DuplicateLinkRecordsAreBothKept) {
    const PdbRecord link = {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"};
    expect_roundtrip({link, link});
}

TEST(PdbAnnot, RereadReplacesInsteadOfDuplicating) {
    const std::vector<PdbRecord> in = {
        {"HELIX ", "   1   1 ASN A    2  GLY A   12  1                                  11"},
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"},
        {"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
    };
    Structure s; from_pdb_records(in, s); from_pdb_records(in, s);
    EXPECT_EQ(s.helices.size(), 1u);
    EXPECT_EQ(s.connections.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbAnnot, RereadKeepsUnrelatedConnections) {
    Structure s;
    Connection hydrog; hydrog.type = "hydrog"; hydrog.p1.atom = "N"; hydrog.p2.atom = "O";
    s.connections.push_back(hydrog);
    from_pdb_records({{"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"}}, s);
    ASSERT_EQ(s.connections.size(), 2u);
    EXPECT_EQ(s.connections[0].type, "hydrog");
    EXPECT_EQ(to_pdb_records(s).size(), 1u);  // hydrog has no PDB record
}

/// A second read whose LINK group does not reproduce keeps it verbatim; the
/// connection the first read decoded must not be written next to it.
TEST(PdbAnnot, UnreproducibleRereadReplacesEarlierConnections) {
    Structure s;
    from_pdb_records({{"LINK  ", "      ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
                      {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00"}},
                     s);
    ASSERT_EQ(s.connections.size(), 2u);
    const std::vector<PdbRecord> again = {
        {"SSBOND", "   1 CYS A    3    CYS A   40                          1555   1555  2.00 EXTRA"},
        {"LINK  ", "        ZN    ZN A 201                 SG  CYS A  97     1555   1555  2.31"},
    };
    from_pdb_records(again, s);
    EXPECT_TRUE(s.connections.empty());
    EXPECT_EQ(to_pdb_records(s), again);
}

/// Residues that share a number but not a name (microheterogeneity) are
/// different partners, so one's LINK does not replace the other's connection.
TEST(PdbAnnot, MergeTellsPartnersApartByResidueName) {
    Structure s;
    Connection c;
    c.type = "covale";
    c.p1.res = {"A", 10, ' ', "THR"}; c.p1.atom = "OG1"; c.p1.element = "O"; c.p1.symmetry = "1555";
    c.p2.res = {"A", 201, ' ', "NAG"}; c.p2.atom = "C1"; c.p2.element = "C"; c.p2.symmetry = "1555";
    s.connections.push_back(c);
    from_pdb_records({{"LINK  ", "       OG1 SER A  10                 C1  NAG A 201     1555   1555"}}, s);
    ASSERT_EQ(s.connections.size(), 2u);
    EXPECT_EQ(s.connections[0].p1.res.name, "THR");
    EXPECT_EQ(s.connections[1].p1.res.name, "SER");
}

}  // namespace
