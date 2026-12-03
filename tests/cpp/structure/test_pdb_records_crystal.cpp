#include <gtest/gtest.h>
#include "oeio/structure/pdb_records.h"
#include "../../../src/structure/pdb_format.h"

namespace {
using namespace oeio::structure;

std::vector<PdbRecord> roundtrip(const std::vector<PdbRecord>& in) {
    Structure s; from_pdb_records(in, s); return to_pdb_records(s);
}

TEST(PdbCrystal, Cryst1OrigxScaleByteExact) {
    const std::vector<PdbRecord> in = {
        {"CRYST1", "   40.960   18.650   22.520  90.00  90.77  90.00 P 1 21 1      2"},
        {"ORIGX1", "      1.000000  0.000000  0.000000        0.00000"},
        {"ORIGX2", "      0.000000  1.000000  0.000000        0.00000"},
        {"ORIGX3", "      0.000000  0.000000  1.000000        0.00000"},
        {"SCALE1", "      0.024414  0.000000  0.000328        0.00000"},
        {"SCALE2", "      0.000000  0.053619  0.000000        0.00000"},
        {"SCALE3", "      0.000000  0.000000  0.044409        0.00000"},
    };
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbCrystal, MtrixWithGivenFlag) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  0.309017 -0.809017  0.500000        0.00000    1"},
        {"MTRIX2", "   1  0.809017  0.500000  0.309017        0.00000    1"},
        {"MTRIX3", "   1 -0.500000  0.309017  0.809017        0.00000    1"},
    };
    Structure s; from_pdb_records(in, s);
    ASSERT_EQ(s.crystal.ncs.size(), 1u);
    EXPECT_TRUE(s.crystal.ncs[0].given);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbCrystal, MtrixSerialsStayInterleaved) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  1.000000  0.000000  0.000000        0.00000"},
        {"MTRIX2", "   1  0.000000  1.000000  0.000000        0.00000"},
        {"MTRIX3", "   1  0.000000  0.000000  1.000000        0.00000"},
        {"MTRIX1", "   2 -1.000000  0.000000  0.000000       10.00000"},
        {"MTRIX2", "   2  0.000000 -1.000000  0.000000        0.00000"},
        {"MTRIX3", "   2  0.000000  0.000000  1.000000        0.00000"},
    };
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbCrystal, Remark2ResolutionAndNotApplicable) {
    const std::vector<PdbRecord> res = {{"REMARK", "   2"}, {"REMARK", "   2 RESOLUTION.    1.50 ANGSTROMS."}};
    Structure s; from_pdb_records(res, s);
    ASSERT_TRUE(s.meta.resolution);
    EXPECT_DOUBLE_EQ(*s.meta.resolution, 1.5);
    EXPECT_EQ(to_pdb_records(s), res);
    const std::vector<PdbRecord> na = {{"REMARK", "   2"}, {"REMARK", "   2 RESOLUTION. NOT APPLICABLE."}};
    EXPECT_EQ(roundtrip(na), na);
}

TEST(PdbCrystal, Remark2ExtraTextLinePassesThrough) {
    const std::vector<PdbRecord> in = {
        {"REMARK", "   2"},
        {"REMARK", "   2 RESOLUTION.    1.50 ANGSTROMS."},
        {"REMARK", "   2 EXTRA NOTE."},
    };
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbCrystal, Remark2LoneBlankLinePassesThrough) {
    const std::vector<PdbRecord> in = {{"REMARK", "   2"}};
    EXPECT_EQ(roundtrip(in), in);
}

TEST(PdbCrystal, PartialOrigxPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"ORIGX1", "      1.000000  0.000000  0.000000        0.00000"},
        {"ORIGX2", "      0.000000  1.000000  0.000000        0.00000"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_FALSE(s.crystal.has_origx);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbCrystal, PartialScalePassesThrough) {
    const std::vector<PdbRecord> in = {
        {"SCALE1", "      0.024414  0.000000  0.000328        0.00000"},
        {"SCALE3", "      0.000000  0.000000  0.044409        0.00000"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_FALSE(s.crystal.has_scale);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbCrystal, IncompleteMtrixOperatorPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  1.000000  0.000000  0.000000        0.00000"},
        {"MTRIX2", "   1  0.000000  1.000000  0.000000        0.00000"},
        {"MTRIX3", "   1  0.000000  0.000000  1.000000        0.00000"},
        {"MTRIX1", "   2 -1.000000  0.000000  0.000000       10.00000"},
        {"MTRIX2", "   2  0.000000 -1.000000  0.000000        0.00000"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_EQ(s.crystal.ncs.size(), 1u);
    EXPECT_EQ(to_pdb_records(s), in);
}

TEST(PdbCrystal, InterleavedIncompleteMtrixSetsKeepSourceOrder) {
    // The codec keeps each incomplete set by serial; the rows interleave.
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  1.000000  0.000000  0.000000        0.00000"},
        {"MTRIX1", "   2 -1.000000  0.000000  0.000000       10.00000"},
        {"MTRIX2", "   1  0.000000  1.000000  0.000000        0.00000"},
        {"MTRIX2", "   2  0.000000 -1.000000  0.000000        0.00000"},
    };
    Structure s; from_pdb_records(in, s);
    EXPECT_TRUE(s.crystal.ncs.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// Phenix writes CRYST1 without Z; the cell is mapped and the line must not
/// gain "   1".
TEST(PdbCrystal, Cryst1WithoutZIsMapped) {
    const std::vector<PdbRecord> in = {{"CRYST1", "   50.000   60.000   70.000  90.00  90.00  90.00 P 21 21 21"}};
    Structure s;
    from_pdb_records(in, s);
    EXPECT_TRUE(s.crystal.has_cell);
    EXPECT_EQ(s.crystal.space_group, "P 21 21 21");
    EXPECT_FALSE(s.crystal.z.has_value());
    EXPECT_TRUE(s.extra_pdb_records.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A field that is not a number does not parse as 0; the line is kept.
TEST(PdbCrystal, MalformedCryst1FieldPassesThrough) {
    const std::vector<PdbRecord> in = {{"CRYST1", "   50.000   abcdef   70.000  90.00  90.00  90.00 P 1           1"}};
    Structure s;
    from_pdb_records(in, s);
    EXPECT_FALSE(s.crystal.has_cell);
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A given flag on only some rows of an MTRIX operator cannot be written from
/// the model's one flag, so the operator passes through.
TEST(PdbCrystal, MtrixGivenOnSomeRowsPassesThrough) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   1  0.309017 -0.809017  0.500000        0.00000    1"},
        {"MTRIX2", "   1  0.809017  0.500000  0.309017        0.00000"},
        {"MTRIX3", "   1 -0.500000  0.309017  0.809017        0.00000"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_TRUE(s.crystal.ncs.empty());
    EXPECT_EQ(to_pdb_records(s), in);
}

/// A partial MTRIX serial before a complete one, and a REMARK 2 line before
/// the canonical pair, keep their place among the records of their rank.
TEST(PdbCrystal, PassthroughBeforeMappedRowsOfItsRankStaysFirst) {
    const std::vector<PdbRecord> in = {
        {"MTRIX1", "   2  1.000000  0.000000  0.000000        0.00000"},
        {"MTRIX1", "   1  0.309017 -0.809017  0.500000        0.00000    1"},
        {"MTRIX2", "   1  0.809017  0.500000  0.309017        0.00000    1"},
        {"MTRIX3", "   1 -0.500000  0.309017  0.809017        0.00000    1"},
    };
    Structure s;
    from_pdb_records(in, s);
    EXPECT_EQ(s.crystal.ncs.size(), 1u);
    EXPECT_EQ(to_pdb_records(s), in);
    const std::vector<PdbRecord> r2 = {
        {"REMARK", "   2 DATA COLLECTED AT 100 K."},
        {"REMARK", "   2"},
        {"REMARK", "   2 RESOLUTION.    2.00 ANGSTROMS."},
    };
    Structure t;
    from_pdb_records(r2, t);
    ASSERT_TRUE(t.meta.resolution.has_value());
    EXPECT_EQ(to_pdb_records(t), r2);
}

}  // namespace
