/// \file test_pdb_records_core.cpp
/// \brief Tests for the PDB-record codec core, free-text families and the
/// logical comparator.

#include <gtest/gtest.h>

#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"
#include "../../../src/structure/pdb_records_internal.h"
#include "../support/fixtures.h"

namespace {
using namespace oeio::structure;
using oeio::test::pdb_logically_equal;

TEST(PdbFormat, DateConversionBothCenturies) {
    EXPECT_EQ(pdb_date_to_iso("30-APR-81"), "1981-04-30");
    EXPECT_EQ(pdb_date_to_iso("11-JUN-09"), "2009-06-11");
    EXPECT_EQ(iso_to_pdb_date("1981-04-30"), "30-APR-81");
    EXPECT_EQ(iso_to_pdb_date("2009-06-11"), "11-JUN-09");
    EXPECT_EQ(pdb_date_to_iso(""), "");
}

TEST(PdbFormat, AuthorConversion) {
    EXPECT_EQ(author_to_pdb("Hendrickson, W.A."), "W.A.HENDRICKSON");
    EXPECT_EQ(author_from_pdb("W.A.HENDRICKSON"), "HENDRICKSON, W.A.");
    EXPECT_EQ(author_to_pdb(author_from_pdb("M.M.TEETER")), "M.M.TEETER");
    EXPECT_EQ(author_from_pdb("SMITH"), "SMITH");
    EXPECT_EQ(author_to_pdb("SMITH"), "SMITH");
}

TEST(PdbRecords, CanonicalRankOrdersRemarksByNumber) {
    EXPECT_LT(pdb_record_rank({"HEADER", ""}), pdb_record_rank({"TITLE ", ""}));
    EXPECT_LT(pdb_record_rank({"REMARK", "   2"}), pdb_record_rank({"REMARK", " 350"}));
    EXPECT_LT(pdb_record_rank({"JRNL  ", ""}), pdb_record_rank({"REMARK", "   1"}));
    EXPECT_LT(pdb_record_rank({"MTRIX3", ""}), pdb_record_rank({"USER  ", ""}));
    EXPECT_EQ(remark_number({"REMARK", " 465 MISSING"}), 465);
}

TEST(PdbRecords, FreeTextFamiliesRoundTrip) {
    const std::vector<PdbRecord> in = {
        {"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"},
        {"TITLE ", "    WATER STRUCTURE OF A HYDROPHOBIC PROTEIN AT ATOMIC RESOLUTION."},
        {"TITLE ", "   2 PENTAGON RINGS OF WATER MOLECULES IN CRYSTALS OF CRAMBIN"},
        {"KEYWDS", "    PLANT SEED PROTEIN, PLANT PROTEIN"},
        {"EXPDTA", "    X-RAY DIFFRACTION"},
        {"AUTHOR", "    W.A.HENDRICKSON,M.M.TEETER"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_EQ(s.meta.classification, "PLANT PROTEIN");
    EXPECT_EQ(s.meta.deposition_date, "1981-04-30");
    EXPECT_EQ(s.meta.id_code, "1CRN");
    EXPECT_EQ(s.meta.authors, (std::vector<std::string>{"HENDRICKSON, W.A.", "TEETER, M.M."}));
    std::string a, b;
    for (const auto& r : in) a += join_line(r) + "\n";
    for (const auto& r : to_pdb_records(s)) b += join_line(r) + "\n";
    EXPECT_TRUE(pdb_logically_equal(a, b));
}

TEST(PdbRecords, PassthroughKeptVerbatimAndMergedCanonically) {
    const std::vector<PdbRecord> in = {
        {"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"},
        {"REVDAT", "   1   16-JUL-81 1CRN    0"},
        {"REMARK", "   3 REFINEMENT."},
        {"USER  ", " SCHRODINGER NOTE  "},
    };
    Structure s;
    from_pdb_records(in, s);
    ASSERT_EQ(s.extra_pdb_records.size(), 3u);
    const auto out = to_pdb_records(s);
    ASSERT_EQ(out.size(), 4u);
    EXPECT_EQ(out[1], in[1]);
    EXPECT_EQ(out[2], in[2]);
    EXPECT_EQ(out[3], in[3]);  // non-standard tag last, value untouched
}

TEST(PdbRecords, ExtraHeaderPassesThrough) {
    // Only the first HEADER is decoded; a later one must not be lost.
    const std::vector<PdbRecord> in = {
        {"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"},
        {"HEADER", "    SECOND HEADER                           02-FEB-21   8YYY"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_EQ(s.meta.id_code, "1CRN");
    EXPECT_EQ(s.extra_pdb_records, (std::vector<PdbRecord>{in[1]}));
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbRecords, PassthroughKeepsItsPlaceAmongDecodedRecordsOfItsRank) {
    // MTRIX serial 1 lacks rows 2 and 3, so it passes through; serial 2 is
    // decoded. All MTRIX rows share one rank, and serial 1 came first.
    const std::vector<PdbRecord> in = {
        split_line("MTRIX1   1  1.000000  0.000000  0.000000        0.00000    1"),
        split_line("MTRIX1   2  0.500000  0.000000  0.000000        1.00000    1"),
        split_line("MTRIX2   2  0.000000  0.500000  0.000000        2.00000    1"),
        split_line("MTRIX3   2  0.000000  0.000000  0.500000        3.00000    1"),
    };
    Structure s;
    from_pdb_records(in, s);
    ASSERT_EQ(s.crystal.ncs.size(), 1u);
    EXPECT_EQ(s.extra_pdb_records, (std::vector<PdbRecord>{in[0]}));
    EXPECT_EQ(s.extra_pdb_positions, (std::vector<int>{0}));
    EXPECT_EQ(to_pdb_records(s), in);

    // Without a known position a passthrough record follows its rank's
    // regenerated records, as before.
    s.extra_pdb_positions.clear();
    const std::vector<PdbRecord> appended = {in[1], in[2], in[3], in[0]};
    EXPECT_EQ(to_pdb_records(s), appended);
}

TEST(PdbRecords, FromPdbRecordsLeavesMmcifPassthroughAlone) {
    // The records carry only PDB families; mmCIF-only passthrough survives.
    Structure s;
    s.extra_categories.push_back({"_software", {"name"}, {{"REFMAC"}}});
    s.extra_rows.push_back({"_struct_conf", {"conf_type_id", "id"}, {{"TURN_P", "TURN_P1"}}});
    const std::vector<RawCategory> rows = s.extra_rows;
    from_pdb_records({{"HEADER", "    PLANT PROTEIN                           30-APR-81   1CRN"}}, s);
    ASSERT_EQ(s.extra_rows.size(), 1u);
    EXPECT_EQ(s.extra_rows[0].name, rows[0].name);
    EXPECT_EQ(s.extra_rows[0].items, rows[0].items);
    EXPECT_EQ(s.extra_rows[0].rows, rows[0].rows);
    EXPECT_EQ(s.extra_categories.size(), 1u);
}

TEST(PdbRecords, LowerCaseFreeTextRoundTripsVerbatim) {
    // The given records are authoritative, so their case is not touched.
    const std::vector<PdbRecord> in = {
        {"HEADER", "    plant protein                           30-APR-81   1CRN"},
        {"TITLE ", "    Water structure of a hydrophobic protein"},
        {"KEYWDS", "    plant seed protein"},
        {"EXPDTA", "    x-ray diffraction"},
    };
    Structure s;
    s.meta.pdb_text_upper = true;
    from_pdb_records(in, s);
    EXPECT_FALSE(s.meta.pdb_text_upper);
    EXPECT_EQ(s.meta.title, "Water structure of a hydrophobic protein");
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbRecords, PdbTextUpperFlagUpperCasesFreeTextOnly) {
    Structure s;
    s.meta.pdb_text_upper = true;
    s.meta.classification = "Hydrolase";
    s.meta.id_code = "1abc";
    s.meta.title = "Lysozyme in complex";
    s.meta.methods = {"x-ray diffraction"};
    s.meta.authors = {"Doe, J."};
    Entity e;
    e.id = "1";
    e.compnd = {{"MOLECULE", "Lysozyme"}, {"CHAIN", "a, b"}};
    e.source = {{"ORGANISM_SCIENTIFIC", "Escherichia coli"}};
    s.entities.push_back(e);
    Helix h;
    h.serial = 1; h.id = "h1"; h.begin = {"a", 1, ' ', "ALA"}; h.end = {"a", 5, ' ', "GLY"};
    h.comment = "kinked"; h.length = 5;
    s.helices.push_back(h);
    std::string text;
    for (const PdbRecord& r : to_pdb_records(s)) text += join_line(r) + "\n";
    EXPECT_NE(text.find("HEADER    HYDROLASE"), std::string::npos) << text;
    // Ids and chain ids are never changed.
    EXPECT_NE(text.find("   1abc"), std::string::npos) << text;
    EXPECT_NE(text.find("TITLE     LYSOZYME IN COMPLEX"), std::string::npos) << text;
    EXPECT_NE(text.find("EXPDTA    X-RAY DIFFRACTION"), std::string::npos) << text;
    EXPECT_NE(text.find("AUTHOR    J.DOE"), std::string::npos) << text;
    EXPECT_NE(text.find("MOLECULE: LYSOZYME;"), std::string::npos) << text;
    EXPECT_NE(text.find("CHAIN: a, b"), std::string::npos) << text;
    EXPECT_NE(text.find("ORGANISM_SCIENTIFIC: ESCHERICHIA COLI"), std::string::npos) << text;
    EXPECT_NE(text.find("HELIX    1  h1 ALA a    1  GLY a    5  1KINKED"), std::string::npos) << text;
    // The model itself keeps the original case.
    EXPECT_EQ(s.meta.title, "Lysozyme in complex");
}

TEST(PdbRecords, LongFreeTextWrapsAndReadsBack) {
    Structure s;
    s.meta.title = "A VERY LONG TITLE ABOUT STRUCTURE DETERMINATION OF A PROTEIN COMPLEX "
                   "WITH SEVERAL BOUND LIGANDS AND ORDERED WATER MOLECULES";
    s.meta.keywords = "ALPHA BETA PROTEIN, HYDROLASE, GLYCOSIDASE, PROTEIN-LIGAND COMPLEX, "
                      "STRUCTURAL GENOMICS, ENZYME";
    s.meta.methods = {"X-RAY DIFFRACTION", "NEUTRON DIFFRACTION"};
    for (int i = 0; i < 8; ++i) s.meta.authors.push_back("LONGSURNAME, A.B.");
    const auto records = to_pdb_records(s);
    for (const auto& r : records) EXPECT_LE(join_line(r).size(), 80u);
    Structure back;
    from_pdb_records(records, back);
    EXPECT_EQ(back.meta.title, s.meta.title);
    EXPECT_EQ(back.meta.keywords, s.meta.keywords);
    EXPECT_EQ(back.meta.methods, s.meta.methods);
    EXPECT_EQ(back.meta.authors, s.meta.authors);
}

TEST(FixtureSupport, LogicalEqualityIgnoresWrapAndTrailingSpace) {
    const std::string a = "TITLE     ONE TWO\nTITLE    2 THREE\nCRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2\n";
    const std::string b = "TITLE     ONE\nTITLE    2 TWO THREE\nCRYST1   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2   \n";
    EXPECT_TRUE(pdb_logically_equal(a, b));
    EXPECT_FALSE(pdb_logically_equal(a, "TITLE     ONE TWO THREE FOUR\n"));
}

TEST(FixtureSupport, LogicalEqualityExcludesMasterAndEnd) {
    EXPECT_TRUE(pdb_logically_equal("HEADER    X\nMASTER    1\nEND\n", "HEADER    X\n"));
}

/// wwPDB wraps AUTHOR after a comma with no space, so the space is noise
/// there; KEYWDS lines join with a space, so a comma space is text.
TEST(FixtureSupport, LogicalEqualityDropsCommaSpacesInAuthorOnly) {
    EXPECT_TRUE(pdb_logically_equal("AUTHOR    A.SMITH, B.JONES\n", "AUTHOR    A.SMITH,B.JONES\n"));
    EXPECT_FALSE(pdb_logically_equal("KEYWDS    PLANT PROTEIN, TOXIN\n", "KEYWDS    PLANT PROTEIN,TOXIN\n"));
}

/// A HEADER the writer cannot re-render (text from column 63 wider than the
/// idCode) passes through, and no decoded HEADER is written next to it.
TEST(PdbRecords, UnrenderableHeaderPassesThroughWithoutTwin) {
    const std::vector<PdbRecord> in = {{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}};
    Structure s;
    from_pdb_records(in, s);
    EXPECT_TRUE(s.meta.id_code.empty());
    EXPECT_EQ(s.meta.classification, "SIGNALING PROTEIN");   // typed as well (NonWwpdbHeaderIsTyped)
    EXPECT_EQ(s.extra_pdb_records, in);
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A HEADER the codec cannot re-render is typed field by field and kept verbatim.
TEST(PdbRecords, NonWwpdbHeaderIsTyped) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    EXPECT_EQ(s.meta.classification, "SIGNALING PROTEIN");
    EXPECT_EQ(s.meta.deposition_date, "2020-01-01");
    EXPECT_EQ(s.meta.entry_id, "IL2-CD25");
    EXPECT_TRUE(s.meta.id_code.empty());
    EXPECT_FALSE(s.meta.header_verbatim.empty());
    ASSERT_EQ(s.extra_pdb_records.size(), 1u);   // the verbatim line
    EXPECT_EQ(to_pdb_records(s), (std::vector<PdbRecord>{s.extra_pdb_records[0]}));
}

/// ISO date with a 4-character id: the id goes to id_code.
TEST(PdbRecords, IsoDateHeaderWithFourCharacterId) {
    Structure s;
    from_pdb_records({{"HEADER", "    HYDROLASE                               2007-08-20  9ZZX"}}, s);
    EXPECT_EQ(s.meta.classification, "HYDROLASE");
    EXPECT_EQ(s.meta.deposition_date, "2007-08-20");
    EXPECT_EQ(s.meta.id_code, "9ZZX");
}

/// spec 10.1: the id is the first token after the date. A pre-1990s HEADER
/// repeats the idCode and a line number in columns 73-80, which belong to
/// no field, so they must not reach the id.
TEST(PdbRecords, OldFormatHeaderIdIgnoresColumns73To80) {
    const std::string line = "HEADER    PLANT SEED PROTEIN                      30-APR-81   1CRN      1CRN   3";
    ASSERT_EQ(line.size(), 80u);
    Structure s;
    from_pdb_records({split_line(line)}, s);
    EXPECT_EQ(s.meta.classification, "PLANT SEED PROTEIN");
    EXPECT_EQ(s.meta.deposition_date, "1981-04-30");
    EXPECT_EQ(s.meta.id_code, "1CRN");
    EXPECT_TRUE(s.meta.entry_id.empty()) << s.meta.entry_id;
    EXPECT_FALSE(s.meta.header_verbatim.empty());  // the re-render drops 73-80, so the line passes through
    EXPECT_EQ(to_pdb_records(s), (std::vector<PdbRecord>{split_line(line)}));
}

/// spec 10.1: an impossible date is left empty; the first valid ISO token wins.
TEST(PdbRecords, LooseHeaderDateBoundaries) {
    Structure bad;
    from_pdb_records({{"HEADER", "    HYDROLASE                               2007-02-30  MYID5"}}, bad);
    EXPECT_EQ(bad.meta.deposition_date, "");
    EXPECT_EQ(bad.meta.classification, "HYDROLASE");
    Structure later;
    from_pdb_records({{"HEADER", "    HYDROLASE                               X 2007-08-20 MYID5"}}, later);
    EXPECT_EQ(later.meta.deposition_date, "2007-08-20");
    EXPECT_EQ(later.meta.entry_id, "MYID5");
    Structure embedded;   // a date-shaped substring inside a word is not a token
    from_pdb_records({{"HEADER", "    HYDROLASE                               X2007-08-20Y 2008-01-02 MYID5"}}, embedded);
    EXPECT_EQ(embedded.meta.deposition_date, "2008-01-02");
    EXPECT_EQ(embedded.meta.entry_id, "MYID5");
}

/// Moving a character between classification and id is an edit.
TEST(PdbRecords, HeaderFingerprintHasNoFieldCollisions) {
    Metadata a, b;
    a.classification = "A";  a.entry_id = "|B";
    b.classification = "A|"; b.entry_id = "B";
    EXPECT_NE(header_fingerprint(a), header_fingerprint(b));
    a.header_verbatim = header_fingerprint(a);
    a.classification = "A|"; a.entry_id = "B";
    EXPECT_TRUE(header_verbatim_stale(a));
}

/// Editing a typed field drops the verbatim line and regenerates HEADER; a
/// non-PDB entry_id has no HEADER column.
TEST(PdbRecords, EditedNonWwpdbHeaderIsRegenerated) {
    Structure s;
    from_pdb_records({{"HEADER", "    SIGNALING PROTEIN                       01-JAN-20   IL2-CD25"}}, s);
    s.meta.classification = "HYDROLASE";
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(s)) if (r.first == "HEADER") headers.push_back(join_line(r));
    ASSERT_EQ(headers.size(), 1u);
    EXPECT_NE(headers[0].find("HYDROLASE"), std::string::npos);
    EXPECT_NE(headers[0].find("01-JAN-20"), std::string::npos);
    EXPECT_EQ(headers[0].find("IL2-CD25"), std::string::npos);
}

/// Free text the writer would wrap otherwise (a line broken early) passes
/// through whole.
TEST(PdbRecords, TitleWrappedOtherwisePassesThrough) {
    const std::vector<PdbRecord> in = {{"TITLE ", "    SHORT FIRST LINE"}, {"TITLE ", "   2 AND THE REST"}};
    Structure s;
    from_pdb_records(in, s);
    EXPECT_TRUE(s.meta.title.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A day the month does not have is not a date.
TEST(PdbFormat, DateConversionRejectsImpossibleDays) {
    EXPECT_EQ(pdb_date_to_iso("31-FEB-20"), "");
    EXPECT_EQ(pdb_date_to_iso("00-JAN-20"), "");
    EXPECT_EQ(pdb_date_to_iso("31-APR-20"), "");
    EXPECT_EQ(pdb_date_to_iso("29-FEB-20"), "2020-02-29");
    EXPECT_EQ(pdb_date_to_iso("29-FEB-21"), "");
    EXPECT_EQ(iso_to_pdb_date("2020-02-31"), "");
    EXPECT_EQ(iso_to_pdb_date("2020-01-00"), "");
    EXPECT_EQ(iso_to_pdb_date("2000-02-29"), "29-FEB-00");
    EXPECT_EQ(iso_to_pdb_date("1900-02-29"), "");
}

/// A single author wider than a line is split so no line passes column 80,
/// and the reader rejoins the split exactly: an unspaced name, a name with a
/// space, and a name that fills a line so only its comma wraps.
TEST(PdbRecords, LongAuthorStaysWithinEightyColumns) {
    Structure s;
    s.meta.authors = {"SMITH, J.", std::string(75, 'X') + ", A.",
                      std::string(40, 'Y') + " " + std::string(40, 'Z') + ", C.",
                      std::string(68, 'W') + ", D.", "JONES, B."};
    const std::vector<PdbRecord> records = to_pdb_records(s);
    for (const PdbRecord& r : records) EXPECT_LE(join_line(r).size(), 80u) << join_line(r);
    Structure back;
    from_pdb_records(records, back);
    EXPECT_EQ(back.meta.authors, s.meta.authors);
    EXPECT_TRUE(back.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(back), records);
}

/// AUTHOR text of \p records with spaces and commas removed, so a character
/// the writer duplicated or dropped at a split shows up.
std::string written_author_characters(const std::vector<PdbRecord>& records) {
    std::string out;
    bool first = true;
    for (const PdbRecord& r : records) {
        if (r.first != "AUTHOR") continue;
        const std::string line = join_line(r);
        for (std::size_t i = first ? 10 : 11; i < line.size(); ++i) {
            if (line[i] != ' ' && line[i] != ',') out += line[i];
        }
        first = false;
    }
    return out;
}

/// Every author shape the writer can be given reads back exactly from its own
/// AUTHOR text: names wider than a line on the first line or a continuation,
/// with no space, a space right after the split point, or a run of spaces
/// where the name breaks.
TEST(PdbRecords, AuthorShapesRoundTripExactly) {
    const std::string unspaced_77 = std::string(35, 'A') + std::string(35, 'B') + "CDEFG, F.";
    const std::vector<std::pair<std::string, std::vector<std::string>>> cases = {
        {"long unspaced name as the only author", {unspaced_77}},
        {"150-character unspaced name as the only author", {std::string(150, 'U') + ", G."}},
        {"long unspaced name first of several", {unspaced_77, "SMITH, J.", "JONES, B."}},
        {"long unspaced name filling two whole lines then a comma",
         {std::string(137, 'N') + ", A.", "SMITH, J."}},
        {"spaced name whose first space is past column 69, first",
         {std::string(72, 'Q') + " R, E.", "SMITH, J."}},
        {"spaced name whose first space is past column 69, continuation",
         {"SMITH, J.", std::string(72, 'Q') + " R, E."}},
        {"space right after the split point, continuation (case a)",
         {"SMITH, J.", std::string(67, 'V') + " R, E."}},
        {"space right after the split point, first line (case a)", {std::string(68, 'V') + " R, E."}},
        {"run of spaces where the name breaks (case b)",
         {std::string(40, 'Y') + "  " + std::string(40, 'Z') + ", C."}},
        {"run of spaces straddling the full width",
         {std::string(67, 'U') + "  " + std::string(10, 'T') + ", E."}},
        {"run of spaces after a full line, then another overlong part",
         {std::string(68, 'K') + "   " + std::string(80, 'L') + ", E.", "SMITH, J."}},
        {"spaced name over three lines",
         {"WORDS " + std::string(60, 'W') + " " + std::string(70, 'X') + " END, H.", "JONES, B."}},
        {"long name on a continuation line", {"SMITH, J.", std::string(75, 'X') + ", A."}},
        {"name filling a line so only its comma wraps", {std::string(68, 'W') + ", D.", "JONES, B."}},
    };
    for (const auto& c : cases) {
        SCOPED_TRACE(c.first);
        Structure s;
        s.meta.authors = c.second;
        const std::vector<PdbRecord> records = to_pdb_records(s);
        std::string expected_characters;
        for (const std::string& a : c.second) {
            for (char ch : author_to_pdb(a)) {
                if (ch != ' ') expected_characters += ch;
            }
        }
        EXPECT_EQ(written_author_characters(records), expected_characters);
        for (const PdbRecord& r : records) {
            EXPECT_LE(join_line(r).size(), 80u) << join_line(r);
            EXPECT_EQ(join_line(r), join_line(r).substr(0, join_line(r).find_last_not_of(' ') + 1))
                << "trailing space: " << join_line(r);
        }
        Structure back;
        from_pdb_records(records, back);
        EXPECT_EQ(back.meta.authors, s.meta.authors);
        EXPECT_TRUE(back.extra_pdb_records.empty());
        EXPECT_EQ(to_pdb_records(back), records);
    }
}

/// A run of spaces wider than a line never produces an all-space AUTHOR line.
TEST(PdbRecords, AuthorSpaceRunNeverWritesAnEmptyLine) {
    Structure s;
    s.meta.authors = {"A" + std::string(75, ' ') + "B, C.", "SMITH, J."};
    const std::vector<PdbRecord> records = to_pdb_records(s);
    for (const PdbRecord& r : records) {
        if (r.first != "AUTHOR") continue;
        const std::string line = join_line(r);
        EXPECT_LE(line.size(), 80u) << line;
        EXPECT_NE(line.find_first_not_of(" ", 10), std::string::npos) << "all-space AUTHOR line";
    }
    Structure back;
    from_pdb_records(records, back);
    // 69 spaces is the longest run AUTHOR columns can carry between two
    // characters: a line cannot end in a space (the reader trims it) and a
    // break between a short line and the next consumes exactly one space,
    // so at most 1 + 68 leading spaces of a 69-column continuation survive.
    // Longer runs are shortened to 69; logical PDB equality collapses
    // whitespace runs anyway (spec section 9).
    EXPECT_EQ(back.meta.authors, (std::vector<std::string>{"A" + std::string(69, ' ') + "B, C.", "SMITH, J."}));
}

/// A run that fits still reads back exactly.
TEST(PdbRecords, AuthorSpaceRunThatFitsReadsBackExactly) {
    Structure s;
    s.meta.authors = {"A" + std::string(69, ' ') + "B, C.", "SMITH, J."};
    Structure back;
    from_pdb_records(to_pdb_records(s), back);
    EXPECT_EQ(back.meta.authors, s.meta.authors);
}

/// spec Decisions: a comma inside one mmCIF author name has one fixed PDB form.
TEST(PdbFormat, AuthorCommaInsideNameHasOneFixedForm) {
    EXPECT_EQ(author_to_pdb("Smith, J., Jr."), "J.JR.SMITH");
    EXPECT_EQ(author_from_pdb("J.JR.SMITH"), "SMITH, J.JR.");
    EXPECT_EQ(author_to_pdb("Hendrickson, W.A."), "W.A.HENDRICKSON");   // unchanged
}

}  // namespace
