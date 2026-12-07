/// \file test_cif_table.cpp
/// \brief Table and find_table: category lookup and typed cell access.

#include <gtest/gtest.h>

#include <string>

#include "../../../src/structure/cif_table.h"
#include "gemmi/cif.hpp"

using namespace oeio::structure;

namespace {

gemmi::cif::Document parse(const std::string& text) {
    return gemmi::cif::read_memory(text.data(), text.size(), "t");
}

}  // namespace

TEST(CifTable, FindTableMatchesTagsWhateverTheirCase) {
    const gemmi::cif::Document doc = parse("data_t\n_Struct.Title 'A'\n_STRUCT.pdbx_Descriptor B\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.category, "_struct");
    EXPECT_EQ(t.rows(), 1u);
    EXPECT_EQ(t.columns.size(), 2u);
    EXPECT_EQ(t.columns.count("title"), 1u);
    EXPECT_EQ(t.columns.count("pdbx_descriptor"), 1u);
    EXPECT_EQ(t.str(0, "title", ""), "A");
    EXPECT_EQ(t.str(0, "pdbx_descriptor", ""), "B");
    // An upper-case category name finds the same columns.
    EXPECT_EQ(find_table(doc.blocks.at(0), "_STRUCT").columns.size(), 2u);
}

TEST(CifTable, FindTableLeavesALongerCategoryAlone) {
    const gemmi::cif::Document doc = parse(
        "data_t\n_struct.title A\nloop_\n_struct_conn.id\n_struct_conn.conn_type_id\n"
        "covale1 covale\ndisulf1 disulf\n");
    const Table s = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(s.columns.size(), 1u);
    EXPECT_EQ(s.rows(), 1u);
    const Table c = find_table(doc.blocks.at(0), "_struct_conn");
    EXPECT_EQ(c.columns.size(), 2u);
    EXPECT_EQ(c.rows(), 2u);
    EXPECT_EQ(c.str(1, "conn_type_id", ""), "disulf");
}

TEST(CifTable, FindTableKeepsATagWithNoItem) {
    // `_struct.` is the prefix itself: kept, as before, as an empty item name.
    // `_struct` without the dot is shorter than the prefix and is not taken.
    const gemmi::cif::Document doc = parse("data_t\n_struct. A\n_struct B\n_struct.title C\n");
    const Table t = find_table(doc.blocks.at(0), "_struct");
    EXPECT_EQ(t.columns.size(), 2u);
    ASSERT_EQ(t.columns.count(""), 1u);
    EXPECT_EQ(t.str(0, "", "none"), "A");
    EXPECT_EQ(t.str(0, "title", ""), "C");
}

TEST(CifTable, FindTableOfAnAbsentCategoryIsEmpty) {
    const gemmi::cif::Document doc = parse("data_t\n_struct.title A\n");
    const Table t = find_table(doc.blocks.at(0), "_entity");
    EXPECT_TRUE(t.columns.empty());
    EXPECT_EQ(t.rows(), 0u);
}
