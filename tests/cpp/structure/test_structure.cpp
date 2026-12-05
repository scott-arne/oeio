/// \file test_structure.cpp
/// \brief Tests for the Structure model's equality helper.

#include <gtest/gtest.h>

#include <limits>

#include "oeio/structure/structure.h"

namespace {
using namespace oeio::structure;

Structure one_atom() {
    Structure s;
    Model m; Chain c; c.auth_id = "A";
    Residue r; r.name = "ALA"; r.seq_num = 1;
    Atom a; a.name = "CA"; a.element = "C"; a.xyz = {1.0, 2.0, 3.0};
    r.atoms.push_back(a); c.residues.push_back(r); m.chains.push_back(c);
    s.models.push_back(m);
    return s;
}

TEST(StructureEqual, IdenticalStructuresAreEqual) {
    EXPECT_TRUE(structures_equal(one_atom(), one_atom()));
}

TEST(StructureEqual, CoordinatesWithinWrittenPrecisionAreEqual) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].xyz.x += 0.0004;
    EXPECT_TRUE(structures_equal(one_atom(), b));
}

/// Only from_oemol sets the recorded SEQRES names and no file carries them,
/// so comparing them would make a Structure differ from its own round trip
/// (spec 10.5).
TEST(StructureEqual, SeqresNamesAreNotCompared) {
    Structure b = one_atom();
    b.meta.seqres_names["ALA1"] = "ALA";
    EXPECT_TRUE(structures_equal(one_atom(), b));
}

TEST(StructureEqual, CoordinatesBeyondPrecisionDifferAndReportPath) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].xyz.x += 0.002;
    std::string why;
    EXPECT_FALSE(structures_equal(one_atom(), b, &why));
    EXPECT_EQ(why, "models[0].chains[0].residues[0].atoms[0].xyz");
}

TEST(StructureEqual, NonFiniteCoordinatesDiffer) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (double bad : {nan, inf, -inf}) {
        Structure b = one_atom();
        b.models[0].chains[0].residues[0].atoms[0].xyz.x = bad;
        EXPECT_FALSE(structures_equal(one_atom(), b));
        // Non-finite positions are corrupt and never equal, even to themselves.
        EXPECT_FALSE(structures_equal(b, b));
    }
}

TEST(StructureEqual, ChargeUnknownDiffersFromZero) {
    Structure b = one_atom();
    b.models[0].chains[0].residues[0].atoms[0].charge = 0;
    EXPECT_FALSE(structures_equal(one_atom(), b));
}

TEST(StructureEqual, ExtraCategoriesCompareByRawValues) {
    Structure a = one_atom(), b = one_atom();
    a.extra_categories.push_back({"_refine", {"ls_R_factor_obs"}, {{"0.19"}}});
    b.extra_categories.push_back({"_refine", {"ls_R_factor_obs"}, {{"0.190"}}});
    EXPECT_FALSE(structures_equal(a, b));
}

TEST(StructureEqual, ExtraRowsCompareByRawValues) {
    Structure a = one_atom(), b = one_atom();
    a.extra_rows.push_back({"_struct_conf", {"conf_type_id", "id"}, {{"TURN_P", "TURN_P1"}}});
    b.extra_rows.push_back({"_struct_conf", {"conf_type_id", "id"}, {{"TURN_P", "TURN_P2"}}});
    std::string why;
    EXPECT_FALSE(structures_equal(a, b, &why));
    EXPECT_EQ(why.rfind("extra_rows", 0), 0u);
}

TEST(StructureEqual, EntitySourceRowCompared) {
    Structure a = one_atom();
    a.entities.emplace_back();
    a.entities[0].source_category = "_entity_src_gen";
    a.entities[0].source_id = "1";
    Structure b = a;
    b.entities[0].source_id = "2";
    std::string why;
    EXPECT_FALSE(structures_equal(a, b, &why));
    EXPECT_EQ(why, "entities[0].source_id");
    b = a;
    b.entities[0].source_category = "_entity_src_nat";
    EXPECT_FALSE(structures_equal(a, b, &why));
    EXPECT_EQ(why, "entities[0].source_category");
}

TEST(StructureEqual, PdbTextUpperFlagCompared) {
    Structure b = one_atom();
    b.meta.pdb_text_upper = true;
    std::string why;
    EXPECT_FALSE(structures_equal(one_atom(), b, &why));
    EXPECT_EQ(why, "meta.pdb_text_upper");
}

TEST(StructureEqual, HeaderlessFlagCompared) {
    Structure b = one_atom();
    b.meta.headerless = true;
    std::string why;
    EXPECT_FALSE(structures_equal(one_atom(), b, &why));
    EXPECT_EQ(why, "meta.headerless");
}

TEST(StructureEqual, HetKeyFormat) {
    EXPECT_EQ(het_key({"A", 165, ' ', "PO4"}), "A 165 PO4");
    EXPECT_EQ(het_key({"B", 7, 'A', "HOH"}), "B 7A HOH");
}

}  // namespace
