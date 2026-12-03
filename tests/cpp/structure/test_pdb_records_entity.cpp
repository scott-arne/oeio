#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;
using oeio::test::pdb_logically_equal;

const std::vector<PdbRecord> COMPND_3HTB = {
    {"COMPND", "    MOL_ID: 1;"},
    {"COMPND", "   2 MOLECULE: LYSOZYME;"},
    {"COMPND", "   3 CHAIN: A;"},
    {"COMPND", "   4 EC: 3.2.1.17;"},
    {"COMPND", "   5 ENGINEERED: YES;"},
    {"COMPND", "   6 MUTATION: YES"},
};

std::string as_text(const std::vector<PdbRecord>& records) {
    std::string text;
    for (const auto& r : records) text += join_line(r) + "\n";
    return text;
}

std::vector<PdbRecord> roundtrip(const std::vector<PdbRecord>& in) {
    Structure s; from_pdb_records(in, s); return to_pdb_records(s);
}

TEST(PdbEntity, CompndParsesTokens) {
    Structure s; from_pdb_records(COMPND_3HTB, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].id, "1");
    EXPECT_EQ(s.entities[0].compnd.front(), (SpecToken{"MOLECULE", "LYSOZYME"}));
    EXPECT_EQ(s.entities[0].compnd.back(), (SpecToken{"MUTATION", "YES"}));
}

TEST(PdbEntity, CompndAndSourceRoundTripLogically) {
    std::vector<PdbRecord> in = COMPND_3HTB;
    in.push_back({"SOURCE", "    MOL_ID: 1;"});
    in.push_back({"SOURCE", "   2 ORGANISM_SCIENTIFIC: ENTEROBACTERIA PHAGE T4;"});
    in.push_back({"SOURCE", "   3 ORGANISM_TAXID: 10665;"});
    in.push_back({"SOURCE", "   4 GENE: E;"});
    in.push_back({"SOURCE", "   5 EXPRESSION_SYSTEM: ESCHERICHIA COLI;"});
    in.push_back({"SOURCE", "   6 EXPRESSION_SYSTEM_TAXID: 562"});
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_TRUE(pdb_logically_equal(as_text(in), as_text(to_pdb_records(s))));
}

TEST(PdbEntity, TwoMoleculesAndWrappedValue) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: HEMOGLOBIN ALPHA CHAIN WITH A VERY LONG NAME THAT WRAPS"},
        {"COMPND", "   3 ONTO THE NEXT LINE;"},
        {"COMPND", "   4 CHAIN: A, C;"},
        {"COMPND", "   5 MOL_ID: 2;"},
        {"COMPND", "   6 MOLECULE: HEMOGLOBIN BETA CHAIN;"},
        {"COMPND", "   7 CHAIN: B, D"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_EQ(s.entities[0].compnd[0].second,
              "HEMOGLOBIN ALPHA CHAIN WITH A VERY LONG NAME THAT WRAPS ONTO THE NEXT LINE");
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "C"}));
    EXPECT_EQ(s.entities[1].strand_ids, (std::vector<std::string>{"B", "D"}));
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbEntity, WrittenLinesAreContinuedAndWithinColumns) {
    Structure s; from_pdb_records(COMPND_3HTB, s);
    EXPECT_EQ(to_pdb_records(s), COMPND_3HTB);
}

TEST(PdbEntity, UnstructuredCompndPassesThroughUnchanged) {
    // Pre-v3 free text has no MOL_ID structure, so mapping it would invent or drop text.
    const std::vector<PdbRecord> in = {
        {"COMPND", "    HEN EGG WHITE LYSOZYME"},
        {"COMPND", "  2 (E.C.3.2.1.17)"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities.empty());
    EXPECT_EQ(s.extra_pdb_records, in);
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbEntity, NonPairTextPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 SOME TEXT WITHOUT A TOKEN"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbEntity, TrailingSemicolonAndEmptyBlockPassThrough) {
    const std::vector<PdbRecord> trailing = {{"COMPND", "    MOL_ID: 1;"},
                                             {"COMPND", "   2 MOLECULE: X;"}};
    const std::vector<PdbRecord> empty_block = {{"COMPND", "    MOL_ID: 1;"},
                                                {"COMPND", "   2 MOL_ID: 2;"},
                                                {"COMPND", "   3 MOLECULE: X"}};
    EXPECT_EQ(roundtrip(trailing), trailing);
    EXPECT_EQ(roundtrip(empty_block), empty_block);
}

TEST(PdbEntity, DuplicateMolIdPassesThrough) {
    const std::vector<PdbRecord> in = {{"COMPND", "    MOL_ID: 1;"},
                                       {"COMPND", "   2 MOLECULE: X;"},
                                       {"COMPND", "   3 MOL_ID: 1;"},
                                       {"COMPND", "   4 MOLECULE: Y"}};
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbEntity, UnstructuredCompndStillMapsSource) {
    const std::vector<PdbRecord> compnd = {{"COMPND", "    LYSOZYME"}};
    std::vector<PdbRecord> in = compnd;
    in.push_back({"SOURCE", "    MOL_ID: 1;"});
    in.push_back({"SOURCE", "   2 ORGANISM_TAXID: 10665"});
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].source.front(), (SpecToken{"ORGANISM_TAXID", "10665"}));
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbEntity, SourceMolIdWithoutCompndCreatesEntity) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: X"},
        {"SOURCE", "    MOL_ID: 1;"},
        {"SOURCE", "   2 GENE: A;"},
        {"SOURCE", "   3 MOL_ID: 2;"},
        {"SOURCE", "   4 GENE: B"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_EQ(s.entities[1].id, "2");
    EXPECT_TRUE(s.entities[1].compnd.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbEntity, SourceOutOfEntityOrderPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: X;"},
        {"COMPND", "   3 MOL_ID: 2;"},
        {"COMPND", "   4 MOLECULE: Y"},
        {"SOURCE", "    MOL_ID: 2;"},
        {"SOURCE", "   2 GENE: B;"},
        {"SOURCE", "   3 MOL_ID: 1;"},
        {"SOURCE", "   4 GENE: A"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities[0].source.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbEntity, LongTokenWrapsWithinEightyColumns) {
    Structure s;
    Entity e; e.id = "1";
    e.compnd = {{"MOLECULE", std::string(5, 'X') + " " + std::string(60, 'Y') + " " +
                                 std::string(60, 'Z')}};
    s.entities.push_back(e);
    const auto out = to_pdb_records(s);
    ASSERT_EQ(out.size(), 4u);
    for (const auto& r : out) EXPECT_LE(join_line(r).size(), 80u);
    Structure back; from_pdb_records(out, back);
    EXPECT_EQ(back.entities[0].compnd, e.compnd);
}

TEST(PdbEntity, CompndOutOfExistingEntityOrderPassesThrough) {
    // The writer emits blocks in entity order, so blocks 1, 2 cannot be mapped
    // onto entities ordered 2, 1 without reordering them.
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: X;"},
        {"COMPND", "   3 MOL_ID: 2;"},
        {"COMPND", "   4 MOLECULE: Y"},
    };
    Structure s;
    s.entities.emplace_back(); s.entities.back().id = "2";
    s.entities.emplace_back(); s.entities.back().id = "1";
    from_pdb_records(in, s);
    EXPECT_EQ(s.extra_pdb_records, in);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbEntity, CompndMapsOntoExistingEntitiesInOrder) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: X;"},
        {"COMPND", "   3 MOL_ID: 2;"},
        {"COMPND", "   4 MOLECULE: Y"},
    };
    Structure s;
    s.entities.emplace_back(); s.entities.back().id = "1";
    s.entities.emplace_back(); s.entities.back().id = "2";
    from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbEntity, TokenNamesAreUppercaseAndUnderscoreOnly) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 OTHER_DETAILS: ALPHA; 3D: MODEL"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 1u);
    ASSERT_EQ(s.entities[0].compnd.size(), 1u);
    EXPECT_EQ(s.entities[0].compnd[0], (SpecToken{"OTHER_DETAILS", "ALPHA; 3D: MODEL"}));
    EXPECT_EQ(to_pdb_records(s), in);
}

// --- DBREF, SEQADV, SEQRES, MODRES -------------------------------------------

TEST(PdbSeq, FixedColumnRecordsByteExact) {
    const std::vector<PdbRecord> in = {
        {"DBREF ", " 3HTB A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"SEQADV", " 3HTB ASP A   38  UNP  P00720    SER    38 ENGINEERED MUTATION"},
        {"SEQRES", "   1 A   14  MET ASN ILE PHE GLU MET LEU ARG ILE ASP GLU GLY LEU"},
        {"SEQRES", "   2 A   14  ARG"},
        {"MODRES", " 1ABC MSE A   12  MET  SELENOMETHIONINE"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, StalePassthroughSeqRecordsAreReplaced) {
    Structure s;
    s.extra_pdb_records = {
        {"DBREF ", " 9ZZZ A    1    10  UNP    Q00000   OLD_HUMAN        1     10"},
        {"SEQRES", "   1 A    1  GLY"},
    };
    const std::vector<PdbRecord> in = {
        {"DBREF ", " 3HTB A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"SEQRES", "   1 A   14  MET ASN ILE PHE GLU MET LEU ARG ILE ASP GLU GLY LEU"},
        {"SEQRES", "   2 A   14  ARG"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, StaleUnmappedRecordIsReplaced) {
    Structure s;
    s.extra_pdb_records = {{"REMARK", "   3 OLD REFINEMENT"}};
    from_pdb_records({{"REMARK", "   3 NEW REFINEMENT"}}, s);
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);
    EXPECT_EQ(s.extra_pdb_records[0].second, "   3 NEW REFINEMENT");
}

TEST(PdbSeq, Dbref1Dbref2) {
    const std::vector<PdbRecord> in = {
        {"DBREF1", " 1ABC A    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF2", " 1ABC A     A0A0B4J2F0                         10         309"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.dbrefs.size(), 1u);
    EXPECT_TRUE(s.dbrefs[0].long_form);
    EXPECT_EQ(s.dbrefs[0].db_accession, "A0A0B4J2F0");
    EXPECT_EQ(s.dbrefs[0].db_id_code, "A0A0B4J2F0_HUMAN");
    EXPECT_EQ(s.dbrefs[0].db_seq_begin, 10);
    EXPECT_EQ(s.dbrefs[0].db_seq_end, 309);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresBuildsSharedEntityForIdenticalChains) {
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 A    2  ALA GLY"},
        {"SEQRES", "   1 B    2  ALA GLY"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].strand_ids, (std::vector<std::string>{"A", "B"}));
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresRightJustifiesShortResidueNames) {
    // 1bna: wwPDB right-justifies 1- and 2-character residue names in SEQRES.
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 A   12   DC  DG  DC  DG  DA  DA  DT  DT  DC  DG  DC  DG"},
        {"SEQRES", "   1 B   12   DC  DG  DC  DG  DA  DA  DT  DT  DC  DG  DC  DG"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].sequence.front(), "DC");
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, MixedShortAndLongDbrefsKeepInputOrder) {
    const std::vector<PdbRecord> in = {
        {"DBREF ", " 1ABC A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"DBREF1", " 1ABC B    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF2", " 1ABC B     A0A0B4J2F0                         10         309"},
        {"DBREF ", " 1ABC C    1    50  PDB    1XYZ     1XYZ             1     50"},
        {"DBREF1", " 1ABC D    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF2", " 1ABC D     A0A0B4J2F0                         10         309"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.dbrefs.size(), 4u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, OrphanDbref1PassesThroughWholeFamily) {
    const std::vector<PdbRecord> in = {
        {"DBREF ", " 1ABC A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"DBREF1", " 1ABC B    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF ", " 1ABC C    1    50  PDB    1XYZ     1XYZ             1     50"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.dbrefs.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, Dbref2ForDifferentChainPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"DBREF1", " 1ABC A    1   300  UNIPROT              A0A0B4J2F0_HUMAN"},
        {"DBREF2", " 1ABC B     A0A0B4J2F0                         10         309"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.dbrefs.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, OffColumnRecordPassesThrough) {
    // The DBREF is shifted one column, so regenerating it would move its fields.
    const std::vector<PdbRecord> in = {
        {"DBREF ", "  3HTB A    1   164  UNP    P00720   LYS_BPT4         1    164"},
        {"SEQADV", " 3HTB ASP A   38  UNP  P00720    SER    38 ENGINEERED MUTATION"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.dbrefs.empty());
    EXPECT_EQ(s.seqadvs.size(), 1u);
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, SeqadvWithoutDbSequenceNumber) {
    const std::vector<PdbRecord> in = {
        {"SEQADV", " 1ABC GLY A   10  UNP  P12345    ALA       CONFLICT"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.seqadvs.size(), 1u);
    EXPECT_FALSE(s.seqadvs[0].db_seq.has_value());
    EXPECT_EQ(s.seqadvs[0].conflict, "CONFLICT");
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresChainsFollowCompndChainLists) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: ALPHA;"},
        {"COMPND", "   3 CHAIN: A, B;"},
        {"COMPND", "   4 MOL_ID: 2;"},
        {"COMPND", "   5 MOLECULE: BETA;"},
        {"COMPND", "   6 CHAIN: C"},
        {"SEQRES", "   1 A    2  ALA GLY"},
        {"SEQRES", "   1 B    2  ALA GLY"},
        {"SEQRES", "   1 C    1  TRP"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 2u);
    EXPECT_EQ(s.entities[0].sequence, (std::vector<std::string>{"ALA", "GLY"}));
    EXPECT_EQ(s.entities[1].sequence, (std::vector<std::string>{"TRP"}));
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresConflictingWithCompndChainsPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: ALPHA;"},
        {"COMPND", "   3 CHAIN: A, B"},
        {"SEQRES", "   1 A    2  ALA GLY"},
        {"SEQRES", "   1 B    2  ALA ALA"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities[0].sequence.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, SeqresChainMissingFromCompndPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 CHAIN: A"},
        {"SEQRES", "   1 A    2  ALA GLY"},
        {"SEQRES", "   1 Z    2  ALA GLY"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, CompndChainWithoutSeqresPassesThrough) {
    // Mapping SEQRES for chain A alone would make the writer invent a block for B.
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 CHAIN: A, B"},
        {"SEQRES", "   1 A    2  ALA GLY"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities[0].sequence.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, SeqresChainOrderDifferentFromEntityOrderPassesThrough) {
    // A and C share an entity, so entity order would write A, C, B.
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 A    1  ALA"},
        {"SEQRES", "   1 B    1  GLY"},
        {"SEQRES", "   1 C    1  ALA"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, SeqresOrderFollowsModelChainsWhenAtomsExist) {
    Structure s;
    Chain b; b.auth_id = "B"; b.residues.emplace_back(); b.residues[0].atoms.emplace_back();
    Chain a; a.auth_id = "A"; a.residues.emplace_back(); a.residues[0].atoms.emplace_back();
    Model m; m.chains = {b, a};
    s.models.push_back(m);
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 B    1  GLY"},
        {"SEQRES", "   1 A    1  ALA"},
    };
    from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresInconsistentBlocksPassThrough) {
    const std::vector<std::vector<PdbRecord>> cases = {
        // residue count disagrees with the names given
        {{"SEQRES", "   1 A    3  ALA GLY"}},
        // serials start at 2
        {{"SEQRES", "   2 A    1  ALA"}},
        // first line is short while a second follows
        {{"SEQRES", "   1 A   14  ALA GLY"}, {"SEQRES", "   2 A   14  ARG"}},
        // same chain in two separate blocks
        {{"SEQRES", "   1 A    1  ALA"}, {"SEQRES", "   1 B    1  GLY"},
         {"SEQRES", "   1 A    1  ALA"}},
    };
    for (const auto& in : cases) {
        Structure s; from_pdb_records(in, s);
        EXPECT_TRUE(s.entities.empty());
        EXPECT_EQ(roundtrip(in), in);
    }
}

TEST(PdbSeq, SeqresEntityIdsContinueAfterExistingOnes) {
    Structure s;
    s.entities.emplace_back(); s.entities.back().id = "3";
    const std::vector<PdbRecord> in = {
        {"SEQRES", "   1 A    1  ALA"},
        {"SEQRES", "   1 B    1  GLY"},
    };
    from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 3u);
    EXPECT_EQ(s.entities[1].id, "4");
    EXPECT_EQ(s.entities[2].id, "5");
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbSeq, SeqresReplacesStaleSequencesOfExistingEntities) {
    Structure s;
    s.entities.emplace_back(); s.entities.back().id = "1";
    s.entities.back().strand_ids = {"A"};
    s.entities.back().sequence = {"MET", "MET"};
    from_pdb_records({{"SEQRES", "   1 A    1  ALA"}}, s);
    EXPECT_EQ(s.entities[0].sequence, (std::vector<std::string>{"ALA"}));
    Structure t;
    t.entities.emplace_back(); t.entities.back().id = "1";
    t.entities.back().strand_ids = {"A"};
    t.entities.back().sequence = {"MET"};
    from_pdb_records({}, t);
    EXPECT_TRUE(to_pdb_records(t).empty());
}

TEST(PdbSeq, ModresPassThroughOnOffColumn) {
    const std::vector<PdbRecord> in = {
        {"MODRES", " 1ABC MSE A   12  MET SELENOMETHIONINE"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.modres.empty());
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbSeq, SeqresJoinsEntitiesSharingAuthorChain) {
    // Two label segments on one author chain (Schrodinger exports) are one
    // SEQRES chain, concatenated in entity order when no residue names the
    // entities (see the next test); a label component variant
    // (ALA1) is written under the author name its residues carry.
    Structure s;
    Chain r; r.auth_id = "R";
    r.residues.emplace_back(); r.residues[0].name = "ALA"; r.residues[0].label_comp_id = "ALA1";
    r.residues[0].atoms.emplace_back();
    Model m; m.chains = {r};
    s.models.push_back(m);
    s.entities.resize(3);
    s.entities[0].id = "1"; s.entities[0].sequence = {"ALA1", "GLY"}; s.entities[0].strand_ids = {"R"};
    s.entities[1].id = "2"; s.entities[1].sequence = {"CYS"}; s.entities[1].strand_ids = {"R"};
    s.entities[2].id = "3"; s.entities[2].sequence = {"SER"}; s.entities[2].strand_ids = {"S"};
    const std::vector<PdbRecord> expected = {
        {"SEQRES", "   1 R    3  ALA GLY CYS"},
        {"SEQRES", "   1 S    1  SER"},
    };
    EXPECT_EQ(to_pdb_records(s), expected);
}

TEST(PdbSeq, SeqresJoinsSegmentsInOrderOfFirstAppearance) {
    // Entity 2's segment comes first on author chain R, so its sequence leads.
    Structure s;
    Chain r; r.auth_id = "R";
    r.residues.resize(2);
    r.residues[0].name = "CYS"; r.residues[0].entity_id = "2"; r.residues[0].atoms.emplace_back();
    r.residues[1].name = "ALA"; r.residues[1].entity_id = "1"; r.residues[1].atoms.emplace_back();
    Model m; m.chains = {r};
    s.models.push_back(m);
    s.entities.resize(2);
    s.entities[0].id = "1"; s.entities[0].sequence = {"ALA", "GLY"}; s.entities[0].strand_ids = {"R"};
    s.entities[1].id = "2"; s.entities[1].sequence = {"CYS"}; s.entities[1].strand_ids = {"R"};
    EXPECT_EQ(to_pdb_records(s),
              (std::vector<PdbRecord>{{"SEQRES", "   1 R    3  CYS ALA GLY"}}));
}

TEST(PdbSeq, SeqresOrderFollowsAnInterruptedAuthorChain) {
    // Author chain R is interrupted by S and resumes in a second Chain object;
    // the segments there (entity 3, then entity 2) still follow the residues.
    Structure s;
    const auto chain = [](const std::string& id, const std::vector<std::pair<std::string, std::string>>& residues) {
        Chain c; c.auth_id = id;
        for (const auto& r : residues) {
            c.residues.emplace_back();
            c.residues.back().name = r.first;
            c.residues.back().entity_id = r.second;
            c.residues.back().atoms.emplace_back();
        }
        return c;
    };
    Model m;
    m.chains = {chain("R", {{"ALA", "1"}}), chain("S", {{"GLY", "4"}}),
                chain("R", {{"TRP", "3"}, {"CYS", "2"}})};
    s.models.push_back(m);
    s.entities.resize(4);
    s.entities[0].id = "1"; s.entities[0].sequence = {"ALA"}; s.entities[0].strand_ids = {"R"};
    s.entities[1].id = "2"; s.entities[1].sequence = {"CYS"}; s.entities[1].strand_ids = {"R"};
    s.entities[2].id = "3"; s.entities[2].sequence = {"TRP"}; s.entities[2].strand_ids = {"R"};
    s.entities[3].id = "4"; s.entities[3].sequence = {"GLY"}; s.entities[3].strand_ids = {"S"};
    EXPECT_EQ(to_pdb_records(s), (std::vector<PdbRecord>{{"SEQRES", "   1 R    3  ALA TRP CYS"},
                                                         {"SEQRES", "   1 S    1  GLY"}}));
}

TEST(PdbEntity, RepairOechemCompndRestoresMoleculeSemicolon) {
    // OEChem rewrites the first MOLECULE line from the title and drops its ';'.
    const std::vector<PdbRecord> oechem = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: CRAMBIN"},
        {"COMPND", "   3 CHAIN: A;"},
        {"COMPND", "   4 ENGINEERED: YES"},
        {"SOURCE", "    MOL_ID: 1;"},
    };
    std::vector<PdbRecord> expected = oechem;
    expected[1].second += ";";
    EXPECT_EQ(repair_oechem_compnd(oechem), expected);
    // Already terminated, or the last token of the record: left alone.
    EXPECT_EQ(repair_oechem_compnd(expected), expected);
    const std::vector<PdbRecord> last = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: CRAMBIN"},
    };
    EXPECT_EQ(repair_oechem_compnd(last), last);
    // A wrapped value: the next line continues the value, not a new token.
    const std::vector<PdbRecord> wrapped = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: HEMOGLOBIN"},
        {"COMPND", "   3 ALPHA;"},
        {"COMPND", "   4 CHAIN: A"},
    };
    EXPECT_EQ(repair_oechem_compnd(wrapped), wrapped);
    // Only the first MOLECULE line is rewritten by OEChem.
    const std::vector<PdbRecord> second = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: A;"},
        {"COMPND", "   3 MOL_ID: 2;"},
        {"COMPND", "   4 MOLECULE: B"},
        {"COMPND", "   5 CHAIN: B"},
    };
    EXPECT_EQ(repair_oechem_compnd(second), second);
}

// --- Task 24: values the writer cannot re-render pass through ----------------

/// A double space inside a value would collapse on re-wrapping, so the family
/// passes through.
TEST(PdbEntity, MultiSpaceValuePassesThrough) {
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: LYSOZYME  C;"},
        {"COMPND", "   3 CHAIN: A"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.entities.empty() || s.entities[0].compnd.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A word split at column 80 is mapped and its PDB text round-trips, but the
/// model value gains a space at the join (the adjudicated Task 4 limitation).
TEST(PdbEntity, HardSplitWordIsMappedWithASpaceAtTheJoin) {
    const std::string word(75, 'X');
    const std::vector<PdbRecord> in = {
        {"COMPND", "    MOL_ID: 1;"},
        {"COMPND", "   2 MOLECULE: " + word.substr(0, 59)},
        {"COMPND", "   3 " + word.substr(59) + ";"},
        {"COMPND", "   4 CHAIN: A"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    ASSERT_EQ(s.entities.size(), 1u);
    ASSERT_FALSE(s.entities[0].compnd.empty());
    EXPECT_EQ(s.entities[0].compnd[0], (SpecToken{"MOLECULE", word.substr(0, 59) + " " + word.substr(59)}));
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A raw `_entity_name_com` category holding entity 1's names \p names.
RawCategory name_rows(const std::vector<std::string>& names) {
    RawCategory raw{"_entity_name_com", {"entity_id", "name"}, {}};
    for (const std::string& name : names) raw.rows.push_back({raw_from_text("1"), raw_from_text(name)});
    return raw;
}

/// Entity 1, first named FIRST NAME, with its other names in \p categories.
Structure named_entity(std::vector<RawCategory> categories) {
    Structure s;
    Entity e;
    e.id = "1";
    e.type = "polymer";
    e.compnd = {{"MOLECULE", "TEST PROTEIN"}, {"SYNONYM", "FIRST NAME"}};
    s.entities = {e};
    s.extra_rows = std::move(categories);
    return s;
}

/// The name column of each `_entity_name_com` category of \p s, as text.
std::vector<std::vector<std::string>> name_columns(const Structure& s) {
    std::vector<std::vector<std::string>> columns;
    for (const RawCategory& raw : s.extra_rows) {
        if (raw.name != "_entity_name_com") continue;
        columns.emplace_back();
        for (const auto& row : raw.rows) columns.back().push_back(text_from_raw(row[1]));
    }
    return columns;
}

/// Names spread over two raw categories are numbered within each, so a
/// SYNONYM edited in letter case (the only edit that keeps the rows) renames
/// the rows of both in order.
TEST(PdbEntity, ExtraNamesIndexPerCategory) {
    const Structure s = named_entity({name_rows({"A one", "A two"}), name_rows({"B one", "B two"})});
    std::vector<PdbRecord> records = to_pdb_records(s);
    bool replaced = false;
    for (PdbRecord& r : records) {
        const std::string from = "FIRST NAME, A one, A two, B one, B two";
        const std::size_t at = r.second.find(from);
        if (at == std::string::npos) continue;
        r.second.replace(at, from.size(), "FIRST NAME, A ONE, A TWO, B ONE, B TWO");
        replaced = true;
    }
    ASSERT_TRUE(replaced) << as_text(records);
    Structure changed = s;
    from_pdb_records(records, changed);
    EXPECT_TRUE(changed.extra_pdb_records.empty()) << as_text(changed.extra_pdb_records);
    ASSERT_FALSE(changed.entities[0].compnd.empty());
    EXPECT_EQ(changed.entities[0].compnd.back(), (SpecToken{"SYNONYM", "FIRST NAME"}));
    EXPECT_EQ(name_columns(changed), (std::vector<std::vector<std::string>>{{"A ONE", "A TWO"}, {"B ONE", "B TWO"}}));
}

/// COMPND does not split a word at a tab, so a name holding one decodes back
/// onto its row with the tab in place.
TEST(PdbEntity, ExtraNameKeepsItsTab) {
    const Structure s = named_entity({name_rows({"SECOND\tNAME"})});
    Structure back;
    back.extra_rows = s.extra_rows;
    from_pdb_records(to_pdb_records(s), back);
    EXPECT_TRUE(back.extra_pdb_records.empty()) << as_text(back.extra_pdb_records);
    ASSERT_EQ(back.entities.size(), 1u);
    ASSERT_FALSE(back.entities[0].compnd.empty());
    EXPECT_EQ(back.entities[0].compnd.back(), (SpecToken{"SYNONYM", "FIRST NAME"}));
    EXPECT_EQ(name_columns(back), (std::vector<std::vector<std::string>>{{"SECOND\tNAME"}}));
}

/// SEQRES blocks of three and more lines are mapped and written back.
TEST(PdbSeq, SeqresBlockOfThreeLines) {
    std::vector<PdbRecord> in;
    for (int serial = 1; serial <= 3; ++serial) {
        std::string line = "SEQRES " + std::string(serial < 10 ? "  " : " ") + std::to_string(serial) + " A   30  ";
        for (int k = 0; k < (serial < 3 ? 13 : 4); ++k) line += "ALA ";
        in.push_back(split_line(line));
    }
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.entities.size(), 1u);
    EXPECT_EQ(s.entities[0].sequence.size(), 30u);
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// An mmCIF sequence whose ids do not fit SEQRES columns gets no block
/// instead of a cut one.
TEST(PdbSeq, SeqresSkipsIdsThatDoNotFit) {
    Structure s;
    Entity e; e.id = "1"; e.type = "polymer";
    e.sequence = {"ALA", "LONGID", "GLY"}; e.strand_ids = {"A"};
    Entity f; f.id = "2"; f.type = "polymer";
    f.sequence = {"ALA"}; f.strand_ids = {"AB"};
    Entity g; g.id = "3"; g.type = "polymer";
    g.sequence = {"GLY"}; g.strand_ids = {"C"};
    s.entities = {e, f, g};
    const std::vector<PdbRecord> out = to_pdb_records(s);
    ASSERT_EQ(out.size(), 1u);
    EXPECT_EQ(out[0], split_line("SEQRES   1 C    1  GLY"));
}

}  // namespace
