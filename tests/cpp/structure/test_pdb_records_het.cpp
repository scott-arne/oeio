#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"

namespace {
using namespace oeio::structure;

Residue het_residue(const std::string& name, int seq, int atoms) {
    Residue r; r.name = name; r.seq_num = seq; r.het = true;
    for (int i = 0; i < atoms; ++i) { Atom a; a.name = "X" + std::to_string(i); r.atoms.push_back(a); }
    return r;
}

Structure with_hets() {
    Structure s; Model m; Chain c; c.auth_id = "A";
    c.residues.push_back(het_residue("PO4", 165, 5));
    c.residues.push_back(het_residue("PO4", 166, 5));
    c.residues.push_back(het_residue("HOH", 200, 1));
    m.chains.push_back(c); s.models.push_back(m);
    return s;
}

const std::vector<PdbRecord> CANONICAL = {
    {"HET   ", " PO4  A 165       5"},
    {"HET   ", " PO4  A 166       5"},
    {"HETNAM", "     PO4 PHOSPHATE ION"},
    {"FORMUL", "   2  PO4    2(O4 P 3-)"},
    {"FORMUL", "   3  HOH   *1(H2 O)"},
};

TEST(PdbHet, HetRecordsFromAtomsAndText) {
    Structure s = with_hets();
    from_pdb_records(CANONICAL, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), CANONICAL);
}

TEST(PdbHet, HetnamRightJustifiesShortIds) {
    // 2buk: wwPDB right-justifies a 2-character het id in HETNAM, as in HET and FORMUL.
    Structure s; Model m; Chain c; c.auth_id = "A";
    for (int seq : {1196, 1197, 1198}) c.residues.push_back(het_residue("CA", seq, 1));
    m.chains.push_back(c); s.models.push_back(m);
    const std::vector<PdbRecord> in = {
        {"HET   ", "  CA  A1196       1"},
        {"HET   ", "  CA  A1197       1"},
        {"HET   ", "  CA  A1198       1"},
        {"HETNAM", "      CA CALCIUM ION"},
        {"FORMUL", "   2   CA    3(CA 2+)"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, HetFreeTextColumnRoundTrips) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5     PHOSPHATE SITE"},
        {"HET   ", " PO4  A 166       5"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.het_text.at("A 165 PO4"), "PHOSPHATE SITE");
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A count other than the atoms' (alternate conformers counted twice) is the
/// file's to keep while the residue's atoms are unchanged.
TEST(PdbHet, FileCountKeptWhileAtomsUnchanged) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {{"HET   ", " PO4  A 165       9"}, {"HET   ", " PO4  A 166       5"}};
    from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(s.het_atom_counts.at("A 165 PO4"), std::make_pair(9, 5));
    EXPECT_EQ(s.het_atom_counts.count("A 166 PO4"), 0u);
    EXPECT_EQ(to_pdb_records(s), in);
}

/// An atom edit makes the atoms' count win over the file's.
TEST(PdbHet, AtomEditWinsOverFileCount) {
    Structure s = with_hets();
    from_pdb_records({{"HET   ", " PO4  A 165       9"}, {"HET   ", " PO4  A 166       5"}}, s);
    s.models[0].chains[0].residues[0].atoms.pop_back();
    EXPECT_EQ(to_pdb_records(s).front(), (PdbRecord{"HET   ", " PO4  A 165       4"}));
}

TEST(PdbHet, HetsynContinuation) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HETNAM", "     PO4 PHOSPHATE ION"},
        {"HETSYN", "     PO4 ORTHOPHOSPHATE; PHOSPHATE TRIANION WITH A LONG SYNONYM"},
        {"HETSYN", "   2 PO4  LIST THAT CONTINUES"},
        {"FORMUL", "   2  PO4    2(O4 P 3-)"},
        {"FORMUL", "   3  HOH   *1(H2 O)"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.components.front().synonyms,
              "ORTHOPHOSPHATE; PHOSPHATE TRIANION WITH A LONG SYNONYM LIST THAT CONTINUES");
    EXPECT_TRUE(s.extra_pdb_records.empty());
}

TEST(PdbHet, ComponentFieldsAndWrapping) {
    Structure s = with_hets();
    from_pdb_records(CANONICAL, s);
    ASSERT_EQ(s.components.size(), 2u);
    EXPECT_EQ(s.components[0].id, "PO4");
    EXPECT_EQ(s.components[0].name, "PHOSPHATE ION");
    EXPECT_EQ(s.components[0].formula, "O4 P 3-");
    EXPECT_EQ(s.components[0].formul_number, 2);
    s.components[0].name = "A VERY LONG NAME THAT NEEDS TO WRAP ONTO A SECOND LINE OF THE RECORD";
    const std::vector<PdbRecord> out = to_pdb_records(s);
    EXPECT_EQ(out[2], (PdbRecord{"HETNAM", "     PO4 A VERY LONG NAME THAT NEEDS TO WRAP ONTO A SECOND LINE"}));
    EXPECT_EQ(out[3], (PdbRecord{"HETNAM", "   2 PO4  OF THE RECORD"}));
}

TEST(PdbHet, FormulNumberDerivedFromEntity) {
    Structure s = with_hets();
    Entity polymer; polymer.id = "1"; polymer.type = "polymer";
    Entity ligand; ligand.id = "2"; ligand.type = "non-polymer";
    s.entities = {polymer, ligand};
    s.models[0].chains[0].residues[0].entity_id = "2";
    s.models[0].chains[0].residues[1].entity_id = "2";
    Component po4; po4.id = "PO4"; po4.formula = "O4 P 3-";
    s.components.push_back(po4);
    const std::vector<PdbRecord> out = to_pdb_records(s);
    ASSERT_EQ(out.size(), 3u);
    EXPECT_EQ(out[2], (PdbRecord{"FORMUL", "   2  PO4    2(O4 P 3-)"}));
}

TEST(PdbHet, FormulNumberFallsBackPastLargestUsed) {
    Structure s = with_hets();
    Entity polymer; polymer.id = "1"; polymer.type = "polymer";
    s.entities = {polymer};
    Component po4; po4.id = "PO4"; po4.formula = "O4 P 3-";
    s.components.push_back(po4);
    EXPECT_EQ(to_pdb_records(s).back(), (PdbRecord{"FORMUL", "   2  PO4    2(O4 P 3-)"}));
}

TEST(PdbHet, NoAtomsEverythingPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5     SITE"},
        {"HETNAM", "     PO4 PHOSPHATE ION"},
        {"HETSYN", "     PO4 ORTHOPHOSPHATE"},
        {"FORMUL", "   2  PO4    2(O4 P 3-)"},
        {"FORMUL", "   3  HOH   *1(H2 O)"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records, in);
    EXPECT_TRUE(s.components.empty());
    EXPECT_TRUE(s.het_text.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, HetRecordForResidueAbsentFromAtomsPassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HET   ", " GOL  B   7       6"},
    };
    from_pdb_records(in, s);
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);
    EXPECT_EQ(s.extra_pdb_records[0], in[2]);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, HetnamForComponentWithoutHetatmResiduesPassesThrough) {
    Structure s = with_hets();
    std::vector<PdbRecord> in = CANONICAL;
    in.insert(in.begin() + 3, PdbRecord{"HETNAM", "     GOL GLYCEROL"});
    from_pdb_records(in, s);
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);
    EXPECT_EQ(s.extra_pdb_records[0], (PdbRecord{"HETNAM", "     GOL GLYCEROL"}));
    EXPECT_EQ(s.components.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

}  // namespace

namespace {

TEST(PdbHet, FormulGroupWithWrongContinuationNumberPassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"FORMUL", "   2  PO4    2(O4 P 3-"},
        {"FORMUL", "   2  PO4  3 )"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_TRUE(s.components.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, HetsynGroupWithNonNumericContinuationPassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HETSYN", "     PO4 ORTHOPHOSPHATE"},
        {"HETSYN", "   X PO4  MORE"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbHet, MultiLineFormulRoundTrips) {
    Structure s = with_hets();
    Component po4; po4.id = "PO4";
    po4.formula = "C10 H12 N5 O7 P1 C10 H12 N5 O7 P1 C10 H12 N5 O7 P1 C10 H12 N5 O7 P1";
    s.components.push_back(po4);
    const std::vector<PdbRecord> out = to_pdb_records(s);
    std::size_t formul_lines = 0;
    for (const PdbRecord& r : out) formul_lines += r.first == "FORMUL" ? 1 : 0;
    ASSERT_GE(formul_lines, 2u);

    Structure t = with_hets();
    from_pdb_records(out, t);
    EXPECT_TRUE(t.extra_pdb_records.empty());
    EXPECT_EQ(t.components.at(0).formula, po4.formula);
    EXPECT_EQ(to_pdb_records(t), out);
}

TEST(PdbHet, FormulFallbackDoesNotCollideWithLaterEntityNumber) {
    Structure s; Model m; Chain c; c.auth_id = "A";
    c.residues.push_back(het_residue("ZZZ", 1, 2));
    Residue gol = het_residue("GOL", 2, 2);
    gol.entity_id = "2";
    c.residues.push_back(gol);
    m.chains.push_back(c); s.models.push_back(m);
    Entity polymer; polymer.id = "1"; polymer.type = "polymer";
    Entity np; np.id = "2"; np.type = "non-polymer";
    s.entities = {polymer, np};
    Component zzz; zzz.id = "ZZZ"; zzz.formula = "C";
    Component g; g.id = "GOL"; g.formula = "C3";
    s.components = {zzz, g};
    std::vector<PdbRecord> formul;
    for (const PdbRecord& r : to_pdb_records(s)) if (r.first == "FORMUL") formul.push_back(r);
    ASSERT_EQ(formul.size(), 2u);
    // Groups follow first appearance, as wwPDB lists them.
    EXPECT_EQ(formul[0], (PdbRecord{"FORMUL", "   3  ZZZ    C"}));
    EXPECT_EQ(formul[1], (PdbRecord{"FORMUL", "   2  GOL    C3"}));
}

/// HETNAM and FORMUL groups in another order than the writer's keep it: the
/// tag's decoded groups pass through together.
TEST(PdbHet, NamedGroupsInOtherOrderPassThrough) {
    Structure s; Model m; Chain c; c.auth_id = "A";
    c.residues.push_back(het_residue("MG", 1, 1));
    c.residues.push_back(het_residue("CL", 2, 1));
    m.chains.push_back(c); s.models.push_back(m);
    const std::vector<PdbRecord> in = {
        {"HET   ", "  MG  A   1       1"},
        {"HET   ", "  CL  A   2       1"},
        {"HETNAM", "      CL CHLORIDE ION"},
        {"HETNAM", "      MG MAGNESIUM ION"},
        {"FORMUL", "   3   CL    CL 1-"},
        {"FORMUL", "   2   MG    MG 2+"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records.size(), 4u);
    EXPECT_EQ(to_pdb_records(s), in);
}

}  // namespace

namespace {

/// The components from_oemol gives every HETATM residue name.
void add_components(Structure& s) {
    for (const char* id : {"PO4", "HOH"}) {
        Component c;
        c.id = id;
        s.components.push_back(c);
    }
}

std::vector<PdbRecord> with_tag(const std::vector<PdbRecord>& records, const std::string& tag) {
    std::vector<PdbRecord> out;
    for (const PdbRecord& r : records) {
        if (r.first.substr(0, r.first.find_last_not_of(' ') + 1) == tag) out.push_back(r);
    }
    return out;
}

TEST(PdbHet, NoHetOrFormulRecordsGainNone) {
    // Docking output: HETATM residues, no HET or FORMUL records.
    Structure s = with_hets();
    from_pdb_records({}, s);
    EXPECT_FALSE(s.meta.het_absent.empty());
    EXPECT_FALSE(s.meta.water_formul_absent.empty());
    add_components(s);
    EXPECT_TRUE(to_pdb_records(s).empty());

    // The fingerprints are the model's say; clearing them brings the records back.
    s.meta.het_absent.clear();
    EXPECT_EQ(with_tag(to_pdb_records(s), "HET").size(), 2u);
    s.meta.water_formul_absent.clear();
    EXPECT_EQ(with_tag(to_pdb_records(s), "FORMUL"), (std::vector<PdbRecord>{{"FORMUL", "   2  HOH   *1(H2 O)"}}));
}

TEST(PdbHet, HetAbsentOnlyWhenNoHetIsDecoded) {
    // A HET for a residue absent from the atoms passes through; it decodes nothing.
    Structure orphan = with_hets();
    from_pdb_records({{"HET   ", " GOL  B   7       6"}}, orphan);
    EXPECT_FALSE(orphan.meta.het_absent.empty());
    EXPECT_EQ(to_pdb_records(orphan), (std::vector<PdbRecord>{{"HET   ", " GOL  B   7       6"}}));

    Structure decoded = with_hets();
    from_pdb_records(CANONICAL, decoded);
    EXPECT_TRUE(decoded.meta.het_absent.empty());
    EXPECT_TRUE(decoded.meta.water_formul_absent.empty());

    // Without HETATM residues there is nothing to suppress, so no fingerprint.
    Structure bare;
    from_pdb_records({}, bare);
    EXPECT_TRUE(bare.meta.het_absent.empty());
    EXPECT_TRUE(bare.meta.water_formul_absent.empty());
}

TEST(PdbHet, PassthroughFormulSuppressesItsRegeneratedTwin) {
    // The '*' in the continuation column makes the water FORMUL undecodable.
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"FORMUL", "   3  HOH  *1(H2 O)"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.meta.water_formul_absent.empty());
    add_components(s);
    EXPECT_EQ(to_pdb_records(s), in);
}

/// Docking output decoded, then edited: the records the source lacked stay
/// absent only while the HET family is unedited.
Structure docked() {
    Structure s = with_hets();
    from_pdb_records({}, s);
    add_components(s);
    return s;
}

TEST(PdbHet, HetTextBringsHetRecordsBack) {
    Structure s = docked();
    s.het_text["A 165 PO4"] = "DOCKED POSE";
    EXPECT_EQ(with_tag(to_pdb_records(s), "HET"),
              (std::vector<PdbRecord>{{"HET   ", " PO4  A 165       5     DOCKED POSE"},
                                      {"HET   ", " PO4  A 166       5"}}));
}

TEST(PdbHet, AddedLigandBringsHetRecordsBack) {
    Structure s = docked();
    s.models[0].chains[0].residues.push_back(het_residue("PO4", 167, 5));
    EXPECT_EQ(with_tag(to_pdb_records(s), "HET").size(), 3u);
    // The water FORMUL is a family of its own and stays absent.
    EXPECT_TRUE(with_tag(to_pdb_records(s), "FORMUL").empty());
}

TEST(PdbHet, AddedWaterBringsWaterFormulBack) {
    Structure s = docked();
    s.models[0].chains[0].residues.push_back(het_residue("HOH", 201, 1));
    EXPECT_EQ(with_tag(to_pdb_records(s), "FORMUL"), (std::vector<PdbRecord>{{"FORMUL", "   2  HOH   *2(H2 O)"}}));
    EXPECT_TRUE(with_tag(to_pdb_records(s), "HET").empty());
}

/// Maestro continues HETNAM text from column 16; decoding would drop that
/// column, so the group passes through and no decoded HETNAM joins it.
TEST(PdbHet, HetnamTextInColumn16PassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HETNAM", "     PO4 PHOSPHATE-ION-WITH-A-NAME-LONG-ENOUGH-TO-SPLIT-AT-COLUMN-SEV"},
        {"HETNAM", "   2 PO4 ENTY"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.components.empty() || s.components.front().name.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// FORMUL text in column 19 of a non-water group is not a column the writer
/// regenerates, so the group passes through.
TEST(PdbHet, FormulTextInColumn19PassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"FORMUL", "   2  PO4   2(O4 P 3-)"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.components.empty() || s.components.front().formula.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// HET lines in another order than the atoms keep it: the group passes
/// through whole and the writer derives none next to it.
TEST(PdbHet, HetOrderOtherThanAtomsPassesThroughWhole) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {{"HET   ", " PO4  A 166       5"}, {"HET   ", " PO4  A 165       5"}};
    from_pdb_records(in, s);
    EXPECT_TRUE(s.het_text.empty());
    EXPECT_FALSE(s.meta.het_absent.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A HET group kept verbatim stands for the family, as a family passed
/// through does elsewhere: after an atom edit the writer derives no HET lines
/// next to it, which would list its residues twice.
TEST(PdbHet, HetGroupKeptVerbatimIsNotDerivedAfterAnEdit) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {{"HET   ", " PO4  A 166       5"}, {"HET   ", " PO4  A 165       5"}};
    from_pdb_records(in, s);
    s.models[0].chains[0].residues.erase(s.models[0].chains[0].residues.begin());
    EXPECT_EQ(with_tag(to_pdb_records(s), "HET"), in);
}

/// A malformed HET naming a real residue passes through and is not also
/// regenerated.
TEST(PdbHet, MalformedHetForRealResidueNotRegenerated) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {{"HET   ", " PO4  A 165      5"}, {"HET   ", " PO4  A 166       5"}};
    from_pdb_records(in, s);
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A FORMUL number derived from an entity id must not repeat one another
/// component already has (entity data that covers only some components).
TEST(PdbHet, DerivedFormulNumberAvoidsExplicitOne) {
    Structure s; Model m; Chain c; c.auth_id = "A";
    c.residues.push_back(het_residue("PO4", 1, 5));
    Residue so4 = het_residue("SO4", 2, 5);
    so4.entity_id = "3";
    c.residues.push_back(so4);
    m.chains.push_back(c); s.models.push_back(m);
    Component po4; po4.id = "PO4"; po4.formula = "O4 P 3-"; po4.formul_number = 3;
    Component so4c; so4c.id = "SO4"; so4c.formula = "O4 S 2-";
    s.components = {po4, so4c};
    Entity e; e.id = "3"; e.type = "non-polymer";
    s.entities = {e};
    std::vector<std::string> numbers;
    for (const PdbRecord& r : to_pdb_records(s)) {
        if (r.first == "FORMUL") numbers.push_back(r.second.substr(1, 3));
    }
    ASSERT_EQ(numbers.size(), 2u);
    EXPECT_NE(numbers[0], numbers[1]);
}

/// A continuation numbered other than 2, 3, ... is not what the writer
/// gives, so the group passes through.
TEST(PdbHet, MisnumberedContinuationPassesThrough) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HETNAM", "     PO4 PHOSPHATE ION WITH A NAME THAT IS LONG ENOUGH TO NEED"},
        {"HETNAM", "   3 PO4  A SECOND LINE"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.components.empty() || s.components.front().name.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// An undecoded group of a mapped family keeps its place before the
/// regenerated ones (a HETNAM for a component without atoms first).
TEST(PdbHet, UndecodedGroupKeepsItsPlaceBeforeRegeneratedOnes) {
    Structure s = with_hets();
    const std::vector<PdbRecord> in = {
        {"HET   ", " PO4  A 165       5"},
        {"HET   ", " PO4  A 166       5"},
        {"HETNAM", "     SO4 SULFATE ION"},
        {"HETNAM", "     PO4 PHOSPHATE ION"},
        {"FORMUL", "   2  SO4    O4 S 2-"},
        {"FORMUL", "   3  PO4    2(O4 P 3-)"},
        {"FORMUL", "   4  HOH   *1(H2 O)"},
    };
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records.size(), 2u);
    EXPECT_EQ(to_pdb_records(s), in);
}

}  // namespace
