/// \file test_mmcif_write.cpp
/// \brief mmCIF writer: CIF quoting, block names, Structure -> text round trips
/// and the value-level guarantee of spec sections 6.1 and 9.4 item 3.

#include <gtest/gtest.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "../../../src/structure/cif_table.h"
#include "../../../src/structure/mmcif_carriers.h"
#include "../../../src/structure/mmcif_write_internal.h"
#include "../../../src/structure/pdb_format.h"
#include "gemmi/cif.hpp"
#include "oeio/exceptions.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {
using namespace oeio::structure;
using oeio::test::MINIMAL_ATOMS;

Structure read_fixture(const std::string& name) {
    return MmcifDocument(read_text_file(oeio::test::fixture_path(name)), name).read_block(0);
}

TEST(CifQuote, Table) {
    EXPECT_EQ(cif_quote("ABC", "x"), "ABC");
    EXPECT_EQ(cif_quote("", "x"), "''");
    EXPECT_EQ(cif_quote("two words", "x"), "'two words'");
    EXPECT_EQ(cif_quote("_lead", "x"), "'_lead'");
    EXPECT_EQ(cif_quote("data_x", "x"), "'data_x'");
    EXPECT_EQ(cif_quote("loop_", "x"), "'loop_'");
    EXPECT_EQ(cif_quote("?", "x"), "'?'");
    EXPECT_EQ(cif_quote("it's here", "x"), "\"it's here\"");
    // Bare values are printable ASCII only; gemmi takes any other byte only
    // inside quotes.
    EXPECT_EQ(cif_quote("CAF\xc9", "x"), "'CAF\xc9'");
    EXPECT_EQ(cif_quote("a\x01" "b", "x"), "'a\x01" "b'");
    EXPECT_EQ(cif_quote("a\nb", "x"), "\n;a\nb\n;");
    EXPECT_EQ(cif_quote(";first\nsecond", "x"), "\n;;first\nsecond\n;");
    EXPECT_THROW(cif_quote("first\n;second", "_refine.details"), oeio::FormatError);
}

TEST(CifQuote, ErrorNamesTheItem) {
    try {
        cif_quote("first\n;second", "_refine.details");
        FAIL() << "no FormatError";
    } catch (const oeio::FormatError& e) {
        EXPECT_NE(std::string(e.what()).find("_refine.details"), std::string::npos);
    }
}

TEST(CifQuote, EveryCaseReparsesToSameValue) {
    for (const std::string v : {"ABC", "", "two words", "_lead", "data_x", "it's here", "a\nb",
                                ";first\nsecond", "both ' and \"", "ends'", "a b'", "#hash",
                                "$x", "[x", ".", "?", "STOP_", "tab\there", "CAF\xc9",
                                "\xc3\xa9t\xc3\xa9", "a\x01" "b", "del\x7f"}) {
        std::string text = "data_t\n_t.v " + cif_quote(v, "_t.v") + "\n" + std::string(MINIMAL_ATOMS);
        Structure s = MmcifDocument(text, "q").read_block(0);
        ASSERT_EQ(s.extra_categories.size(), 1u) << v;
        // Raw values hold a quoted "?" or "." apart from the null markers.
        EXPECT_EQ(s.extra_categories[0].rows[0][0], literal_raw(v));
    }
}

/// The value gemmi reads back from `_t.v <token>`.
std::string gemmi_reparse(const std::string& token) {
    const std::string text = "data_t\n_t.v " + token + "\n_t.w end\n";
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "t");
    return gemmi::cif::as_string(doc.blocks.at(0).items.at(0).pair[1]);
}

TEST(CifQuote, CarriageReturnIsALineBreak) {
    // gemmi 0.7.5 drops a text field's trailing "\r" (it strips "\r\n;" as
    // the terminator), so a trailing CR cannot be written.
    EXPECT_THROW(cif_quote("a\r", "_t.v"), oeio::FormatError);
    EXPECT_THROW(cif_quote("a\nb\r", "_t.v"), oeio::FormatError);
    // A lone CR ends a line for CIF readers that accept CR line ends, so the
    // ';' after it would close the text field.
    EXPECT_THROW(cif_quote("first\r;second", "_t.v"), oeio::FormatError);
    EXPECT_THROW(cif_quote("first\r\n;second", "_t.v"), oeio::FormatError);
    try {
        cif_quote("a\r", "_refine.details");
        FAIL() << "no FormatError";
    } catch (const oeio::FormatError& e) {
        EXPECT_NE(std::string(e.what()).find("_refine.details"), std::string::npos);
    }
    for (const std::string v : {"a\r\nb", "a\rb", "a\r\n", "\r\nlead", "x;\ry"}) {
        const std::string token = cif_quote(v, "_t.v");
        EXPECT_EQ(token.rfind("\n;", 0), 0u) << "not a text field";
        EXPECT_EQ(gemmi_reparse(token), v);
    }
}

TEST(FormatReal, ModerateMagnitudesUseFixedNotation) {
    EXPECT_EQ(format_real(0.0), "0");
    EXPECT_EQ(format_real(50.0), "50");
    EXPECT_EQ(format_real(90.0), "90");
    EXPECT_EQ(format_real(2.0), "2");
    EXPECT_EQ(format_real(-120.0), "-120");
    EXPECT_EQ(format_real(1.5), "1.5");
    EXPECT_EQ(format_real(0.1), "0.1");
    EXPECT_EQ(format_real(0.0001), "0.0001");
    EXPECT_EQ(format_real(-0.016667), "-0.016667");
    EXPECT_EQ(format_real(123456789012345.0), "123456789012345");
    // Outside the fixed range the shortest %g form is kept.
    EXPECT_EQ(format_real(1e-5), "1e-05");
    EXPECT_EQ(format_real(1e15), "1e+15");
}

TEST(FormatReal, EveryFormReadsBackExactly) {
    const std::vector<double> values = {0.1 + 0.2,
                                        1.0 / 3.0,
                                        2.0 / 3.0 * 1e10,
                                        1.234567890123e-4,
                                        -7.7e14,
                                        std::nextafter(90.0, 100.0),
                                        std::nextafter(1e-4, 0.0),
                                        std::nextafter(1e15, 0.0),
                                        999999999999999.9,
                                        1e300,
                                        -5e-300};
    for (double v : values) {
        const std::string text = format_real(v);
        EXPECT_EQ(std::strtod(text.c_str(), nullptr), v) << text;
    }
}

TEST(FormatReal, CellAndResolutionWrittenWithoutExponents) {
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.crystal.has_cell = true;
    s.crystal.a = 50.0;
    s.crystal.b = 60.0;
    s.crystal.c = 70.0;
    s.crystal.alpha = s.crystal.beta = s.crystal.gamma = 90.0;
    s.meta.resolution = 2.0;
    std::ostringstream out;
    write_mmcif_block(s, out);
    const gemmi::cif::Document doc = gemmi::cif::read_memory(out.str().data(), out.str().size(), "w");
    const gemmi::cif::Block& block = doc.blocks.at(0);
    for (const auto& [item, want] : std::vector<std::pair<std::string, std::string>>{
             {"_cell.length_a", "50"}, {"_cell.angle_alpha", "90"}, {"_refine.ls_d_res_high", "2"}}) {
        const std::string* value = block.find_value(item);
        ASSERT_NE(value, nullptr) << item << "\n" << out.str();
        EXPECT_EQ(*value, want) << item;
    }
}

TEST(MmcifWrite, StructureRoundTripsThroughText) {
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna"}) {
        Structure a = read_fixture(std::string(id) + ".cif.gz");
        std::ostringstream out;
        write_mmcif_block(a, out);
        Structure b = MmcifDocument(out.str(), "w").read_block(0);
        std::string why;
        EXPECT_TRUE(structures_equal(a, b, &why)) << id << ": " << why;
    }
}

TEST(MmcifWrite, OtherFixturesRoundTripThroughText) {
    for (const char* name : {"1l2y.cif.gz", "schrodinger_style.cif"}) {
        Structure a = read_fixture(name);
        std::ostringstream out;
        write_mmcif_block(a, out);
        Structure b = MmcifDocument(out.str(), "w").read_block(0);
        std::string why;
        EXPECT_TRUE(structures_equal(a, b, &why)) << name << ": " << why;
    }
}

TEST(MmcifWrite, ComponentTemplatesRoundTrip) {
    const Structure a = read_fixture("schrodinger_style.cif");
    std::ostringstream out;
    write_mmcif_block(a, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(a.components.size(), b.components.size());
    std::size_t atoms = 0, bonds = 0;
    for (std::size_t i = 0; i < a.components.size(); ++i) {
        EXPECT_TRUE(b.components[i].has_template) << b.components[i].id;
        atoms += b.components[i].atoms.size();
        bonds += b.components[i].bonds.size();
    }
    EXPECT_EQ(atoms, 49u);
    EXPECT_EQ(bonds, 44u);
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why;
}

/// The `_chem_comp_atom.charge` token of every written row, keyed comp_id/atom_id;
/// an absent column yields no entries.
std::map<std::string, std::string> written_template_charges(const std::string& text) {
    gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "t");
    gemmi::cif::Table t = doc.blocks.at(0).find("_chem_comp_atom.", {"comp_id", "atom_id", "?charge"});
    std::map<std::string, std::string> out;
    if (!t.ok() || !t.has_column(2)) return out;
    for (auto row : t) out[gemmi::cif::as_string(row[0]) + "/" + gemmi::cif::as_string(row[1])] = row[2];
    return out;
}

TEST(MmcifWrite, WwpdbTemplatesKeepTheirUnsetCharges) {
    // wwPDB templates have no charge column; writing them must not invent 0.
    for (const char* name : {"1crn.cif.gz", "3htb.cif.gz", "1l2y.cif.gz", "1bna.cif.gz", "1aho.cif.gz",
                             "2buk.cif.gz"}) {
        const Structure a = read_fixture(name);
        std::size_t templated = 0;
        for (const Component& c : a.components) {
            if (!c.has_template) continue;
            ++templated;
            for (const ComponentAtom& at : c.atoms) EXPECT_FALSE(at.charge.has_value()) << name << " " << c.id;
        }
        EXPECT_GT(templated, 0u) << name;
        std::ostringstream out;
        write_mmcif_block(a, out);
        EXPECT_NE(out.str().find("_chem_comp_atom.comp_id"), std::string::npos) << name;
        // No atom has a charge, so the loop has no charge column at all.
        EXPECT_EQ(out.str().find("_chem_comp_atom.charge"), std::string::npos) << name;
        const Structure b = MmcifDocument(out.str(), "w").read_block(0);
        std::string why;
        EXPECT_TRUE(structures_equal(a, b, &why)) << name << ": " << why;
    }
}

TEST(MmcifWrite, UnsetTemplateChargeIsWrittenAsNull) {
    Structure a = read_fixture("schrodinger_style.cif");
    Component& lig = *std::find_if(a.components.begin(), a.components.end(),
                                   [](const Component& c) { return c.id == "LIG"; });
    lig.atoms[2].charge.reset();  // O1
    std::ostringstream out;
    write_mmcif_block(a, out);
    const std::map<std::string, std::string> charges = written_template_charges(out.str());
    EXPECT_EQ(charges.at("LIG/O1"), "?");
    EXPECT_EQ(charges.at("LIG/O2"), "-1");
    EXPECT_EQ(charges.at("LIG/C1"), "0");
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why;
}

TEST(MmcifWrite, PatchedCategoriesCreatedPatchedAndCleared) {
    Structure s;
    {
        Model m;
        Chain c;
        c.auth_id = "A";
        Residue r;
        r.name = "GLY";
        r.seq_num = 1;
        Atom a;
        a.name = "CA";
        a.element = "C";
        r.atoms.push_back(a);
        c.residues.push_back(r);
        m.chains.push_back(c);
        s.models.push_back(m);
    }
    s.meta.entry_id = "1ABC";
    s.meta.deposition_date = "1981-04-30";
    s.meta.resolution = 1.5;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("_pdbx_database_status.recvd_initial_deposition_date"), std::string::npos);
    EXPECT_NE(out.str().find("_refine.ls_d_res_high"), std::string::npos);
    // now with existing _refine/_reflns/_em_3d_reconstruction and no model values -> '?'
    s.meta.resolution.reset();
    s.meta.deposition_date.clear();
    s.extra_categories = {
        {"_refine", {"pdbx_refine_id", "ls_d_res_high", "ls_R_factor_obs"}, {{"X-RAY DIFFRACTION", "1.50", "0.19"}}},
        {"_reflns", {"entry_id", "d_resolution_high"}, {{"1ABC", "1.40"}}},
        {"_em_3d_reconstruction", {"id", "resolution"}, {{"1", "3.1"}}},
        {"_pdbx_database_status", {"entry_id", "recvd_initial_deposition_date"}, {{"1ABC", "1981-04-30"}}}};
    std::ostringstream out2;
    write_mmcif_block(s, out2);
    Structure back = MmcifDocument(out2.str() + "", "w").read_block(0);
    EXPECT_FALSE(back.meta.resolution.has_value());
    EXPECT_TRUE(back.meta.deposition_date.empty());
    EXPECT_NE(out2.str().find("0.19"), std::string::npos);  // other items kept
}

TEST(MmcifWrite, PatchKeepsEquivalentRawValueAndCreatesNothingTwice) {
    Structure s = read_fixture("1crn.cif.gz");
    ASSERT_TRUE(s.meta.resolution.has_value());
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::string text = out.str();
    // One _refine category, still the source's own row.
    EXPECT_EQ(text.find("_refine.ls_d_res_high"), text.rfind("_refine.ls_d_res_high"));
    s.meta.resolution = 2.25;
    std::ostringstream out2;
    write_mmcif_block(s, out2);
    Structure back = MmcifDocument(out2.str(), "w").read_block(0);
    ASSERT_TRUE(back.meta.resolution.has_value());
    EXPECT_DOUBLE_EQ(*back.meta.resolution, 2.25);
}

TEST(MmcifWrite, UnrepresentableValueLeavesStreamUntouched) {
    Structure s;
    s.extra_categories = {{"_refine", {"details"}, {{"first\n;second"}}}};
    std::ostringstream out;
    EXPECT_THROW(write_mmcif_block(s, out), oeio::FormatError);
    EXPECT_TRUE(out.str().empty());
}

TEST(MmcifWrite, NonFiniteAtomValuesAreAFormatError) {
    for (int field = 0; field < 5; ++field) {
        Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
        Atom& a = s.models[0].chains[0].residues[0].atoms[0];
        const double bad = field % 2 ? std::numeric_limits<double>::infinity()
                                     : std::numeric_limits<double>::quiet_NaN();
        (field == 0 ? a.xyz.x : field == 1 ? a.xyz.y : field == 2 ? a.xyz.z
                     : field == 3 ? a.occupancy : a.b_iso) = bad;
        std::ostringstream out;
        EXPECT_THROW(write_mmcif_block(s, out), oeio::FormatError) << field;
        EXPECT_TRUE(out.str().empty()) << field;
    }
    // The message names the atom and the item.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.models[0].chains[0].residues[0].atoms[0].b_iso = std::numeric_limits<double>::infinity();
    std::ostringstream out;
    try {
        write_mmcif_block(s, out);
        ADD_FAILURE() << "no FormatError";
    } catch (const oeio::FormatError& e) {
        EXPECT_EQ(std::string(e.what()), "oeio: mmCIF: atom N of GLY A5 has a non-finite B_iso_or_equiv");
    }
}

TEST(MmcifWrite, MetadataBlockOmitsCoordinatesKeepsOwnedCategories) {
    Structure s = read_fixture("3htb.cif.gz");
    std::ostringstream out;
    write_mmcif_block(s, out, /*include_atoms=*/false);
    EXPECT_EQ(out.str().find("_atom_site."), std::string::npos);
    EXPECT_NE(out.str().find("_entity_poly_seq."), std::string::npos);
    EXPECT_NE(out.str().find("_entity.formula_weight"), std::string::npos);  // extra_items survive
}

TEST(MmcifWrite, BlockNames) {
    BlockNames used;
    EXPECT_EQ(make_block_name("", used), "molecule");
    EXPECT_EQ(make_block_name("my mol!", used), "my_mol_");
    EXPECT_EQ(make_block_name("my mol!", used), "my_mol__2");
}

TEST(MmcifWrite, BlockNamesUniqueIgnoringCase) {
    // CIF block codes are case-insensitive: "Mol" and "MOL" name one block.
    BlockNames used;
    EXPECT_EQ(make_block_name("Mol", used), "Mol");
    EXPECT_EQ(make_block_name("MOL", used), "MOL_2");
    EXPECT_EQ(make_block_name("mol_2", used), "mol_2_2");
    EXPECT_EQ(make_block_name("mol", used), "mol_3");
    // A name given back (a record that was not written) is free again.
    used.release("MOL_2");
    EXPECT_EQ(make_block_name("Mol_2", used), "Mol_2");
}

TEST(MmcifWrite, BlockNamesFitTheCifLengthLimit) {
    // CIF 1.1 block codes hold at most 75 characters, suffix included.
    BlockNames used;
    const std::string first = make_block_name(std::string(100, 'n'), used);
    const std::string second = make_block_name(std::string(100, 'n'), used);
    EXPECT_EQ(first, std::string(75, 'n'));
    EXPECT_EQ(second, std::string(73, 'n') + "_2");
}

TEST(MmcifWrite, BlockNameLinearForRepeatedTitles) {
    BlockNames used;
    std::vector<std::string> names;
    names.reserve(20000);
    const auto start = std::chrono::steady_clock::now();
    for (int i = 0; i < 20000; ++i) names.push_back(make_block_name("protein", used));
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
    EXPECT_LT(elapsed.count(), 1.0);
    EXPECT_EQ(std::set<std::string>(names.begin(), names.end()).size(), names.size());
    EXPECT_EQ(names.back(), "protein_20000");
}

TEST(MmcifWrite, PrintedBlockNameIsValidCif) {
    // A block code is printable ASCII without blanks, at most 75 characters.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.block_name = "caf\xc3\xa9 \x01x";
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(out.str().rfind("data_caf____x\n", 0), 0u) << out.str().substr(0, 40);
    EXPECT_EQ(MmcifDocument(out.str(), "w").block_name(0), "caf____x");

    s.block_name = std::string(100, 'n');
    std::ostringstream longer;
    write_mmcif_block(s, longer);
    EXPECT_EQ(longer.str().rfind("data_" + std::string(75, 'n') + "\n", 0), 0u);

    // The title check takes the printed name, which is what the reader
    // derives a title from: both titles come back as given.
    s.block_name = "caf\xc3\xa9 \x01x";
    for (const std::string title : {"caf____x", "caf\xc3\xa9 \x01x"}) {
        s.meta.molecule_title = title;
        std::ostringstream text;
        write_mmcif_block(s, text);
        const Structure b = MmcifDocument(text.str(), "w").read_block(0);
        EXPECT_EQ(b.meta.molecule_title.value_or(derived_title(b, !to_pdb_records(b).empty())), title);
    }
}

TEST(MmcifWrite, TitleJudgedAgainstTheWrittenStructTitle) {
    // An extra item overriding _struct.title is what the reader takes as the
    // title, so a molecule title equal to the model's title is not derivable.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.meta.title = "Model title";
    s.extra_items["_struct"][compose_key({entry_key(s.meta)})] = {{"title", "Filed title"}};
    s.meta.molecule_title = "Model title";
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.meta.title, "Filed title");
    EXPECT_EQ(b.meta.molecule_title, std::optional<std::string>("Model title")) << out.str();

    s.meta.molecule_title = "Filed title";
    std::ostringstream filed;
    write_mmcif_block(s, filed);
    EXPECT_EQ(filed.str().find("molecule_title"), std::string::npos) << filed.str();
}

TEST(MmcifWrite, PdbPairsJudgedAgainstTheWrittenEntryId) {
    // An extra item blanks _entry.id, so the reader sees no PDB id code and
    // no PDB pairs, and derives the block name as the title of an untitled
    // record. The title check must judge has_pairs on that written header,
    // not on the model's id code (which alone would give a HEADER record).
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.meta.entry_id.clear();
    s.meta.title.clear();
    s.meta.id_code = "1ABC";
    ASSERT_FALSE(to_pdb_records(s).empty());
    s.extra_items["_entry"]["1ABC"] = {{"id", raw_from_text("")}};
    const auto read_title = [](const Structure& b) {
        return b.meta.molecule_title.value_or(derived_title(b, !to_pdb_records(b).empty()));
    };
    for (const std::string title : {"", "t"}) {
        s.meta.molecule_title = title;
        std::ostringstream out;
        write_mmcif_block(s, out);
        const Structure b = MmcifDocument(out.str(), "w").read_block(0);
        EXPECT_TRUE(b.meta.entry_id.empty() && b.meta.id_code.empty()) << out.str();
        EXPECT_EQ(read_title(b), title) << out.str();
    }
}

TEST(MmcifWrite, WriterAndReaderAgreeOnPdbPairs) {
    // The title check decides on PDB pairs before the block exists; the
    // reader of the written block must find the same.
    const auto headerless = [] {
        return MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    };
    const auto title_only = [&] {
        Structure s = headerless();
        s.meta.title = "A title";
        return s;
    };
    // PdbPairsJudgedAgainstTheWrittenEntryId's model: pairs of its own, none
    // once the written _entry.id is blank.
    const auto edited_entry_id = [&] {
        Structure s = headerless();
        s.meta.entry_id.clear();
        s.meta.title.clear();
        s.meta.id_code = "1ABC";
        s.extra_items["_entry"]["1ABC"] = {{"id", raw_from_text("")}};
        return s;
    };
    std::set<bool> seen;
    for (const Structure& s : {read_fixture("1crn.cif.gz"), headerless(), title_only(), edited_entry_id()}) {
        const bool writer = written_block_has_pdb_pairs(s);
        std::ostringstream out;
        write_mmcif_block(s, out);
        const Structure back = MmcifDocument(out.str(), "w").read_block(0);
        EXPECT_EQ(writer, !to_pdb_records(back).empty()) << out.str();
        seen.insert(writer);
    }
    EXPECT_EQ(seen.size(), 2u) << "the cases cover blocks with and without PDB pairs";
}

TEST(MmcifWrite, PrivateFlagsAndPdbRecords) {
    Structure s = read_fixture("1crn.cif.gz");
    s.meta.model_numbers_explicit = true;
    s.meta.pdb_text_upper = false;
    s.extra_pdb_records = {{"REMARK", "   3 trailing   "}, {"JRNL  ", "        it's \"q\" "}};
    std::ostringstream out;
    write_mmcif_block(s, out);
    Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_TRUE(b.meta.model_numbers_explicit);
    EXPECT_FALSE(b.meta.pdb_text_upper);
    EXPECT_EQ(b.extra_pdb_records, s.extra_pdb_records);
    // With the upper-case flag set (the reader's default), nothing is said.
    s.meta.pdb_text_upper = true;
    std::ostringstream out2;
    write_mmcif_block(s, out2);
    EXPECT_EQ(out2.str().find("pdb_text_verbatim"), std::string::npos);
}

TEST(MmcifWrite, HeaderlessFlagRoundTrips) {
    Structure s = read_fixture("1crn.cif.gz");
    s.meta.headerless = true;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("headerless"), std::string::npos);
    EXPECT_TRUE(MmcifDocument(out.str(), "w").read_block(0).meta.headerless);

    s.meta.headerless = false;
    std::ostringstream plain;
    write_mmcif_block(s, plain);
    EXPECT_EQ(plain.str().find("headerless"), std::string::npos);
    EXPECT_FALSE(MmcifDocument(plain.str(), "w").read_block(0).meta.headerless);
}

TEST(MmcifWrite, LabelsDerivedFingerprintRoundTrips) {
    Structure s = read_fixture("1crn.cif.gz");
    s.meta.labels_derived = "0123456789abcdef";
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("_oeio_structure.labels_derived"), std::string::npos);
    Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.meta.labels_derived, s.meta.labels_derived);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
    b.meta.labels_derived.clear();
    EXPECT_FALSE(structures_equal(s, b, &why));
    EXPECT_EQ(why, "meta.labels_derived");
}

TEST(MmcifWrite, LabelFingerprintCoversEveryResidueInputOfTheDerivation) {
    // from_oemol's derivation reads each residue's author chain, number,
    // insertion code, name, HETATM flag and segment; any of them, or a label
    // id, changes the fingerprint. Chain objects do not: to_oemol's molecule
    // keeps only each residue's author chain.
    const Structure s = read_fixture("1crn.cif.gz");
    const std::string base = label_fingerprint(s.models[0]);
    const std::vector<std::pair<const char*, void (*)(Model&)>> edits = {
        {"auth chain", [](Model& m) { m.chains[0].auth_id = "Z"; }},
        {"number", [](Model& m) { ++m.chains[0].residues[5].seq_num; }},
        {"icode", [](Model& m) { m.chains[0].residues[5].icode = 'A'; }},
        {"name", [](Model& m) { m.chains[0].residues[5].name = "ALA"; }},
        {"het", [](Model& m) { m.chains[0].residues[5].het = !m.chains[0].residues[5].het; }},
        {"segment", [](Model& m) { ++m.chains[0].residues[5].segment; }},
        {"label_asym_id", [](Model& m) { m.chains[0].residues[5].label_asym_id = "Q"; }},
        {"entity_id", [](Model& m) { m.chains[0].residues[5].entity_id = "9"; }},
        {"label_seq_id", [](Model& m) { m.chains[0].residues[5].label_seq_id.reset(); }},
    };
    for (const auto& [what, edit] : edits) {
        Model m = s.models[0];
        edit(m);
        EXPECT_NE(label_fingerprint(m), base) << what;
    }
    Model split = s.models[0];
    Chain rest;
    rest.auth_id = split.chains[0].auth_id;
    rest.residues.assign(split.chains[0].residues.begin() + 20, split.chains[0].residues.end());
    split.chains[0].residues.resize(20);
    split.chains.insert(split.chains.begin() + 1, rest);
    EXPECT_EQ(label_fingerprint(split), base);

    // A segment the reader would not derive comes back through mmCIF, so the
    // fingerprint of an unedited model survives the round trip.
    Structure segmented = s;
    for (std::size_t i = 20; i < segmented.models[0].chains[0].residues.size(); ++i)
        segmented.models[0].chains[0].residues[i].segment = 2;
    std::ostringstream out;
    write_mmcif_block(segmented, out);
    EXPECT_EQ(label_fingerprint(MmcifDocument(out.str(), "w").read_block(0).models[0]),
              label_fingerprint(segmented.models[0]));
}

TEST(MmcifWrite, UndecodedMappedRecordsPassThrough) {
    // A free-text COMPND cannot be decoded, so it lives in extra_pdb_records
    // and must come back from _oeio_pdb_record, also next to a COMPND the
    // model produces (the writer emits only what no adapter decoded).
    Structure s = read_fixture("1crn.cif.gz");
    for (Entity& e : s.entities) {
        e.compnd.clear();
        e.description.clear();
    }
    s.extra_items.erase("_entity");
    s.extra_pdb_records = {{"COMPND", "    LYSOZYME FROM AN OLDER PROGRAM"}};
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.extra_pdb_records, s.extra_pdb_records);

    Structure tokens = read_fixture("1crn.cif.gz");
    tokens.extra_pdb_records = {{"COMPND", "    LYSOZYME FROM AN OLDER PROGRAM"}, {"REMARK", "   3 KEPT"}};
    std::ostringstream again;
    write_mmcif_block(tokens, again);
    const Structure c = MmcifDocument(again.str(), "w").read_block(0);
    EXPECT_EQ(c.extra_pdb_records, tokens.extra_pdb_records);
}

TEST(MmcifWrite, PassthroughPositionsRoundTrip) {
    Structure s = read_fixture("1crn.cif.gz");
    s.extra_pdb_records = {{"HET   ", "    SO4  A 201       5"}, {"REMARK", "   3 KEPT"}};
    s.extra_pdb_positions = {0, -1};
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("_oeio_pdb_record.rank_position"), std::string::npos);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.extra_pdb_records, s.extra_pdb_records);
    EXPECT_EQ(b.extra_pdb_positions, s.extra_pdb_positions);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;

    // Unknown positions need no column, and compare equal to none at all.
    s.extra_pdb_positions.clear();
    std::ostringstream plain;
    write_mmcif_block(s, plain);
    EXPECT_EQ(plain.str().find("rank_position"), std::string::npos);
    Structure c = MmcifDocument(plain.str(), "w").read_block(0);
    c.extra_pdb_positions = {-1, -1};
    EXPECT_TRUE(structures_equal(s, c, &why)) << why;
    c.extra_pdb_positions = {0, -1};
    EXPECT_FALSE(structures_equal(s, c, &why));
    EXPECT_EQ(why, "extra_pdb_positions");
}

TEST(MmcifWrite, AbsentCompndStaysAbsent) {
    // A polymer entity always has _entity_poly.pdbx_strand_id, from which the
    // reader derives a COMPND CHAIN token; without COMPND tokens in the model
    // (a PDB file without COMPND, or a deleted family) none may appear.
    Structure s = read_fixture("1crn.cif.gz");
    for (Entity& e : s.entities) {
        e.compnd.clear();
        e.description.clear();
    }
    s.extra_items.erase("_entity");
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    for (const Entity& e : b.entities) EXPECT_TRUE(e.compnd.empty()) << e.id;
    for (const PdbRecord& r : to_pdb_records(b)) EXPECT_NE(r.first, "COMPND") << r.second;
    ASSERT_FALSE(b.entities.empty());
    EXPECT_EQ(b.entities[0].strand_ids, s.entities[0].strand_ids);

    // An entity with tokens still gets them all back.
    const Structure src = read_fixture("1crn.cif.gz");
    std::ostringstream again;
    write_mmcif_block(src, again);
    EXPECT_EQ(again.str().find("compnd_absent"), std::string::npos);
    EXPECT_EQ(MmcifDocument(again.str(), "w").read_block(0).entities[0].compnd, src.entities[0].compnd);
}

TEST(MmcifWrite, WwpdbFixturesWriteNoPrivateItems) {
    // Every private item is written only where the model differs from what
    // the reader derives, which a wwPDB block never does.
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna", "1l2y"}) {
        std::ostringstream out;
        write_mmcif_block(read_fixture(std::string(id) + ".cif.gz"), out);
        EXPECT_EQ(out.str().find("_oeio_"), std::string::npos) << id;
    }
}

TEST(MmcifWrite, PdbHeaderFamiliesTheCarriersCannotHoldRoundTrip) {
    // Values a PDB file can give that wwPDB blocks derive otherwise: no HET
    // or water FORMUL records, HET text, its own FORMUL numbers, COMPND and
    // SOURCE tokens in its own order, unknown tokens, an entity without
    // tokens, a TITLE without COMPND MOLECULE.
    Structure s = read_fixture("3htb.cif.gz");
    s.meta.pdb_title_without_molecule = true;
    s.meta.het_absent = "0123456789abcdef";
    s.meta.water_formul_absent = "fedcba9876543210";
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.het && r.name != "HOH" && s.het_text.empty()) {
                s.het_text[het_key({c.auth_id, r.seq_num, r.icode, r.name})] = "BOUND IN SITE 1";
            }
        }
    }
    ASSERT_EQ(s.het_text.size(), 1u);
    Component* comp = nullptr;
    for (Component& c : s.components) {
        if (c.formul_number != 0) comp = &c;
    }
    ASSERT_NE(comp, nullptr);
    comp->formul_number = 17;
    ASSERT_GE(s.entities.size(), 2u);
    Entity& e = s.entities[0];
    ASSERT_GE(e.compnd.size(), 2u);
    std::swap(e.compnd[0], e.compnd[1]);
    e.compnd.emplace_back("BIOLOGICAL_UNIT", "MONOMER");
    e.source = {{"SECRETION", "NONE"}, {"ORGANISM_TAXID", "10665"}};
    std::ostringstream out;
    write_mmcif_block(s, out);
    for (const char* text : {"pdb_title_without_molecule", "het_absent", "water_formul_absent", "_oeio_het_text.",
                             "_oeio_formul.", "_oeio_entity_token."}) {
        EXPECT_NE(out.str().find(text), std::string::npos) << text;
    }
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
    EXPECT_EQ(b.entities[0].compnd, e.compnd);
    EXPECT_EQ(b.entities[0].source, e.source);

    // An entity the reader would give a CHAIN token keeps having none.
    Structure t = read_fixture("1crn.cif.gz");
    Entity bare;
    bare.id = "9";
    bare.type = "polymer";
    bare.strand_ids = {"Z"};
    t.entities.push_back(bare);
    std::ostringstream again;
    write_mmcif_block(t, again);
    const Structure c = MmcifDocument(again.str(), "w").read_block(0);
    ASSERT_EQ(c.entities.size(), t.entities.size());
    EXPECT_TRUE(c.entities.back().compnd.empty());
    EXPECT_EQ(c.entities.front().compnd, t.entities.front().compnd);
}

TEST(MmcifWrite, DerivedHeaderFieldsKeepTheModelsValue) {
    // The reader derives NOT APPLICABLE from the method and a unit cell and
    // identity ORIGX from SCALE; the writer says so where the model differs.
    Structure s = read_fixture("1l2y.cif.gz");
    ASSERT_TRUE(s.meta.resolution_not_applicable);
    std::ostringstream plain;
    write_mmcif_block(s, plain);
    for (const char* flag : {"resolution_not_applicable", "cell_absent", "origx_absent"}) {
        EXPECT_EQ(plain.str().find(flag), std::string::npos) << flag;
    }

    s.meta.resolution_not_applicable = false;
    s.crystal.has_cell = false;
    s.crystal.has_origx = false;
    s.crystal.has_scale = true;
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_FALSE(b.meta.resolution_not_applicable);
    EXPECT_FALSE(b.crystal.has_cell);
    EXPECT_FALSE(b.crystal.has_origx);
    EXPECT_TRUE(b.crystal.has_scale);

    Structure x = read_fixture("1crn.cif.gz");
    x.meta.resolution.reset();
    x.meta.resolution_not_applicable = true;
    std::ostringstream again;
    write_mmcif_block(x, again);
    EXPECT_TRUE(MmcifDocument(again.str(), "w").read_block(0).meta.resolution_not_applicable);
}

TEST(MmcifWrite, AtomSiteColumnsAndFormats) {
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    s.models[0].chains[0].residues[0].atoms[0].charge = -1;
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::string text = out.str();
    EXPECT_NE(text.find("_atom_site.pdbx_PDB_model_num"), std::string::npos);
    EXPECT_NE(text.find("HETATM 3 O O . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1"),
              std::string::npos)
        << text;
    EXPECT_NE(text.find("ATOM 1 N N . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 -1 5 GLY A N 1"),
              std::string::npos)
        << text;
}

/// The `_oeio_bond` rows of \p text, each as its five values joined by spaces.
std::vector<std::string> oeio_bond_rows(const std::string& text) {
    gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "w", 0);
    std::vector<std::string> out;
    for (auto row : doc.blocks[0].find(
             "_oeio_bond.", {"model_num", "atom_id_1", "atom_id_2", "value_order", "pdbx_aromatic_flag"})) {
        out.push_back(row[0] + " " + row[1] + " " + row[2] + " " + row[3] + " " + row[4]);
    }
    return out;
}

Structure minimal_with_bonds() {
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    std::vector<Atom>& gly = s.models[0].chains[0].residues[0].atoms;
    gly[0].serial = 11;
    gly[1].serial = 12;
    Bond n_ca;
    n_ca.a = {0, 0, 0};
    n_ca.b = {0, 0, 1};
    n_ca.order = 2;
    n_ca.aromatic = true;
    Bond ca_o;
    ca_o.a = {0, 0, 1};
    ca_o.b = {0, 1, 0};
    s.models[0].bonds = {n_ca, ca_o};
    return s;
}

TEST(MmcifWrite, OeioBondNamesTheWrittenAtomIds) {
    const Structure s = minimal_with_bonds();
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::string text = out.str();
    EXPECT_EQ(oeio_bond_rows(text), (std::vector<std::string>{"1 11 12 doub Y", "1 12 3 sing N"})) << text;
    // After _atom_site, the category it refers to.
    EXPECT_LT(text.find("_atom_site.id"), text.find("_oeio_bond.model_num"));
    const Structure b = MmcifDocument(text, "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;

    // The OEChem MMCIF block has no _atom_site to refer to.
    std::ostringstream meta;
    write_mmcif_block(s, meta, /*include_atoms=*/false);
    EXPECT_EQ(meta.str().find("_oeio_bond"), std::string::npos);
    // No bonds, no category: wwPDB-sourced structures write as before.
    std::ostringstream plain;
    write_mmcif_block(read_fixture("1crn.cif.gz"), plain);
    EXPECT_EQ(plain.str().find("_oeio_bond"), std::string::npos);
}

TEST(MmcifWrite, OeioBondStaysUnambiguousWithRepeatedSerials) {
    // Two atoms share serial 7, so the writer numbers the model's atoms
    // itself and both categories use those ids.
    Structure s = minimal_with_bonds();
    for (Atom& a : s.models[0].chains[0].residues[0].atoms) a.serial = 7;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(oeio_bond_rows(out.str()), (std::vector<std::string>{"1 1 2 doub Y", "1 2 3 sing N"})) << out.str();
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(b.models[0].bonds.size(), 2u);
    EXPECT_EQ(b.models[0].bonds[0].b.atom, 1u);
    EXPECT_EQ(b.models[0].bonds[1].b.residue, 1u);
}

TEST(MmcifWrite, OeioBondFindsARepeatedSerialOutOfOrder) {
    // Serials 5, 3, 5: the repeat is not between neighbours in writing
    // order, so the writer must still number the atoms itself.
    Structure s = minimal_with_bonds();
    std::vector<Atom>& gly = s.models[0].chains[0].residues[0].atoms;
    gly[0].serial = 5;
    gly[1].serial = 3;
    s.models[0].chains[0].residues[1].atoms[0].serial = 5;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(oeio_bond_rows(out.str()), (std::vector<std::string>{"1 1 2 doub Y", "1 2 3 sing N"})) << out.str();
}

TEST(MmcifWrite, OeioBondRowsPerModel) {
    Structure s = minimal_with_bonds();
    s.models.push_back(s.models[0]);
    s.models[1].number = 2;
    s.models[1].bonds.resize(1);
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(oeio_bond_rows(out.str()),
              (std::vector<std::string>{"1 11 12 doub Y", "1 12 3 sing N", "2 11 12 doub Y"}));
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
}

TEST(MmcifWrite, OeioSegmentRowsPerModel) {
    // Model 1 keeps the derived segments (GLY, then HOH after the polymer)
    // and writes no rows; models 2 and 3 differ and each lists its starts.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_EQ(s.models[0].chains[0].residues.size(), 2u);
    for (int n = 2; n <= 3; ++n) {
        s.models.push_back(s.models[0]);
        s.models.back().number = n;
    }
    std::vector<Residue>& two = s.models[1].chains[0].residues;
    two[0].segment = 1;
    two[1].segment = 1;
    std::vector<Residue>& three = s.models[2].chains[0].residues;
    three[0].segment = 2;
    three[1].segment = 5;
    std::ostringstream out;
    write_mmcif_block(s, out);
    gemmi::cif::Document doc = gemmi::cif::read_memory(out.str().data(), out.str().size(), "w", 0);
    std::vector<std::string> rows;
    for (auto row : doc.blocks[0].find("_oeio_segment.", {"model_num", "residue_ordinal", "segment"})) {
        rows.push_back(row[0] + " " + row[1] + " " + row[2]);
    }
    EXPECT_EQ(rows, (std::vector<std::string>{"2 1 1", "3 1 2", "3 2 5"})) << out.str();
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
    ASSERT_EQ(b.models.size(), 3u);
    for (std::size_t m = 0; m < 3; ++m) {
        for (std::size_t r = 0; r < 2; ++r) {
            EXPECT_EQ(b.models[m].chains[0].residues[r].segment, s.models[m].chains[0].residues[r].segment)
                << "model " << m + 1 << " residue " << r;
        }
    }
}

TEST(MmcifWrite, ExtraItemWinsOverDerivedValueButNotAFiledNullOverAnEdit) {
    Structure s = read_fixture("3htb.cif.gz");
    // A filed null does not erase a value set after reading.
    s.extra_items["_struct"][s.meta.entry_id].push_back({"title", "?"});
    s.meta.title = "Edited title";
    std::ostringstream out;
    write_mmcif_block(s, out);
    Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.meta.title, "Edited title");
    // A filed non-null value wins over the model's.
    s.extra_items["_struct"][s.meta.entry_id].back().second = "Filed title";
    std::ostringstream out2;
    write_mmcif_block(s, out2);
    EXPECT_EQ(MmcifDocument(out2.str(), "w").read_block(0).meta.title, "Filed title");
}

TEST(MmcifWrite, RawKeysOfRegeneratedIdsSurvive) {
    // 1AHO's alt-loc disulfide rows share SSBOND serial 1 but keep distinct ids.
    Structure s = read_fixture("1aho.cif.gz");
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::string text = out.str();
    EXPECT_NE(text.find("disulf1"), std::string::npos);
    EXPECT_NE(text.find("disulf2"), std::string::npos);
    // A key that is not the regenerated one comes back verbatim.
    const char* cif = R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.pdbx_beg_PDB_ins_code
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_end_PDB_ins_code
_struct_conf.pdbx_PDB_helix_class
_struct_conf.details
_struct_conf.pdbx_PDB_helix_length
HELX_P H_one 1 GLY A 5 ? GLY A 5 ? 1 ? 1
loop_
_audit_author.name
_audit_author.pdbx_ordinal
'Doe, J.' 7
'Roe, R.' 2
)";
    Structure t = MmcifDocument(std::string("data_t\n") + cif + MINIMAL_ATOMS, "t").read_block(0);
    std::ostringstream out2;
    write_mmcif_block(t, out2);
    Structure back = MmcifDocument(out2.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(t, back, &why)) << why;
    EXPECT_NE(out2.str().find("H_one"), std::string::npos);
    EXPECT_NE(out2.str().find("'Doe, J.' 7"), std::string::npos) << out2.str();
}

TEST(MmcifWrite, FormulaWrittenInMmcifForm) {
    Structure s = read_fixture("3htb.cif.gz");
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("'O4 P -3'"), std::string::npos);
    Structure t;
    Component c;
    c.id = "CL";
    c.formula = "CL 1-";
    t.components.push_back(c);
    std::ostringstream out2;
    write_mmcif_block(t, out2);
    EXPECT_NE(out2.str().find("'Cl -1'"), std::string::npos) << out2.str();
}

TEST(MmcifWrite, PdbSourcedMetadataKeepsItsPdbView) {
    // A Structure whose metadata came from PDB records has no extra_items:
    // everything the PDB view holds must be written from the model alone.
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna", "1l2y"}) {
        const Structure a = read_fixture(std::string(id) + ".cif.gz");
        Structure p;
        p.models = a.models;
        from_pdb_records(to_pdb_records(a), p);
        std::ostringstream out;
        write_mmcif_block(p, out);
        const Structure b = MmcifDocument(out.str(), "w").read_block(0);
        const std::vector<PdbRecord> expected = to_pdb_records(p);
        const std::vector<PdbRecord> actual = to_pdb_records(b);
        std::string diff;
        for (std::size_t i = 0; i < std::max(expected.size(), actual.size()) && diff.size() < 2000; ++i) {
            const std::string e = i < expected.size() ? expected[i].first + expected[i].second : "<none>";
            const std::string g = i < actual.size() ? actual[i].first + actual[i].second : "<none>";
            if (e != g) diff += "\n  want: " + e + "\n  got:  " + g;
        }
        EXPECT_TRUE(diff.empty()) << id << diff;
    }
}

// --- value-level guarantee (spec 6.1, 9.4 item 3, 11) -----------------------------

/// One category as gemmi parses it: lower-case item names and unquoted values
/// (null markers kept as written).
struct ParsedCategory {
    std::vector<std::string> items;
    std::vector<std::vector<std::string>> rows;

    int column(const std::string& item) const {
        const auto it = std::find(items.begin(), items.end(), lower(item));
        return it == items.end() ? -1 : static_cast<int>(it - items.begin());
    }
};

std::map<std::string, ParsedCategory> parse_categories(const std::string& text) {
    const gemmi::cif::Document doc = gemmi::cif::read_memory(text.data(), text.size(), "t");
    std::map<std::string, ParsedCategory> out;
    const auto value = [](const std::string& raw) {
        return raw == "?" || raw == "." ? raw : gemmi::cif::as_string(raw);
    };
    const auto add = [&](const std::string& tag, const std::vector<std::string>& column) {
        const std::size_t dot = tag.find('.');
        ParsedCategory& c = out[lower(tag.substr(0, dot))];
        c.items.push_back(lower(tag.substr(dot + 1)));
        if (c.rows.size() < column.size()) c.rows.resize(column.size());
        for (std::size_t r = 0; r < column.size(); ++r) c.rows[r].push_back(value(column[r]));
    };
    for (const gemmi::cif::Item& item : doc.blocks.at(0).items) {
        if (item.type == gemmi::cif::ItemType::Pair) {
            add(item.pair[0], {item.pair[1]});
        } else if (item.type == gemmi::cif::ItemType::Loop) {
            for (std::size_t c = 0; c < item.loop.tags.size(); ++c) {
                std::vector<std::string> column;
                for (std::size_t r = 0; r < item.loop.length(); ++r) column.push_back(item.loop.val(r, c));
                add(item.loop.tags[c], column);
            }
        }
    }
    return out;
}

/// The carrier is keyed by the _struct_conn.id actually written, also when
/// a preserved source id ("metalc_src") stands in for the generated one.
TEST(MmcifWrite, ConnElementKeyedByTheWrittenStructConnId) {
    const std::string text = std::string("data_t\n") + MINIMAL_ATOMS + R"(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
metalc_src metalc A GLY 5 N A HEM 201 FE
)";
    Structure s = MmcifDocument(text, "t").read_block(0);
    ASSERT_EQ(s.connections.size(), 1u);
    ASSERT_NE(s.connections[0].p2.element, "FE");   // the name rule's guess for an absent " FE "
    s.connections[0].p2.element = "FE";
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto cats = parse_categories(out.str());
    const ParsedCategory& conn = cats.at("_struct_conn");
    const std::string written_id = conn.rows[0][static_cast<std::size_t>(conn.column("id"))];
    const ParsedCategory& carrier = cats.at("_oeio_conn_element");
    ASSERT_EQ(carrier.rows.size(), 1u) << out.str();
    EXPECT_EQ(carrier.rows[0][static_cast<std::size_t>(carrier.column("conn_id"))], written_id);
    EXPECT_EQ(MmcifDocument(out.str(), "w").read_block(0).connections[0].p2.element, "FE");
}

/// A LINK partner atom only the second model has still gives the reader its
/// element, so the writer lists no `_oeio_conn_element` row for it.
TEST(MmcifWrite, ConnElementFromAnAtomOnlyALaterModelHas) {
    const std::string text = std::string("data_t\n") + MINIMAL_ATOMS + R"(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
metalc_src metalc A GLY 5 N A HEM 201 FE
)";
    Structure s = MmcifDocument(text, "t").read_block(0);
    ASSERT_EQ(s.connections.size(), 1u);
    s.models[0].number = 1;
    s.models.push_back(s.models[0]);
    s.models[1].number = 2;
    Residue hem;
    hem.name = "HEM";
    hem.seq_num = 201;
    hem.het = true;
    Atom fe;
    fe.name = "FE";
    fe.element = "FE";
    hem.atoms.push_back(fe);
    s.models[1].chains[0].residues.push_back(hem);
    s.connections[0].p2.element = "FE";
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(parse_categories(out.str()).count("_oeio_conn_element"), 0u) << out.str();
    const Structure back = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(back.models.size(), 2u);
    ASSERT_EQ(back.connections.size(), 1u);
    EXPECT_EQ(back.connections[0].p2.element, "FE");
}

/// models[0] decides a partner atom's element; an atom it lacks takes the
/// element of the first later model that has it.
TEST(PartnerAtoms, FirstModelDecidesAndLaterModelsFillGaps) {
    const auto atom = [](const std::string& name, const std::string& element) {
        Atom a;
        a.name = name;
        a.element = element;
        return a;
    };
    Residue hem;
    hem.name = "HEM";
    hem.seq_num = 201;
    hem.atoms.push_back(atom("NA", "N"));
    Model one;
    one.number = 1;
    one.chains.push_back({"A", {hem}});
    Model two = one;
    two.number = 2;
    two.chains[0].residues[0].atoms[0].element = "C";
    two.chains[0].residues[0].atoms.push_back(atom("FE", "FE"));
    Structure s;
    s.models = {one, two};
    const PartnerAtoms partners(s);

    ConnPartner p;
    p.res = {"A", 201, ' ', "HEM"};
    p.atom = "NA";
    ASSERT_NE(partners.element_of(p), nullptr);
    EXPECT_EQ(*partners.element_of(p), "N");
    p.atom = "FE";
    ASSERT_NE(partners.element_of(p), nullptr);
    EXPECT_EQ(*partners.element_of(p), "FE");
    p.atom = "CA";
    EXPECT_EQ(partners.element_of(p), nullptr);
    p.atom = "FE";
    p.res.seq_num = 202;
    EXPECT_EQ(partners.element_of(p), nullptr);
}

/// REMARK 350 can name author chains without atoms, which `asym_id_list`
/// (label subchains only) cannot hold: absent chain B shares its id with
/// chain A's water subchain B. `_oeio_assembly_chains` carries the author
/// chains under the generator row's written key, and only when needed.
TEST(MmcifWrite, AssemblyChainsWithoutAtomsRoundTrip) {
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    Operator identity;
    identity.id = 1;
    s.operators.push_back(identity);
    Assembly a;
    a.id = "1";
    a.author_unit = "TRIMERIC";
    a.gens.push_back({{"A", "B", "C"}, {1}});
    s.assemblies.push_back(a);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto cats = parse_categories(out.str());
    // The standard list names label subchains of the block only.
    const ParsedCategory& gen = cats.at("_pdbx_struct_assembly_gen");
    ASSERT_EQ(gen.rows.size(), 1u);
    EXPECT_EQ(gen.rows[0][static_cast<std::size_t>(gen.column("asym_id_list"))], "A,B");
    const ParsedCategory& carrier = cats.at("_oeio_assembly_chains");
    ASSERT_EQ(carrier.rows.size(), 1u) << out.str();
    const auto cell = [&carrier](const char* item) {
        return carrier.rows[0][static_cast<std::size_t>(carrier.column(item))];
    };
    EXPECT_EQ(cell("assembly_id"), "1");
    EXPECT_EQ(cell("oper_expression"), "1");
    EXPECT_EQ(cell("asym_id_list"), "A,B");
    EXPECT_EQ(cell("auth_asym_id_list"), "A,B,C");
    const Structure back = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(back.assemblies.size(), 1u);
    ASSERT_EQ(back.assemblies[0].gens.size(), 1u);
    EXPECT_EQ(back.assemblies[0].gens[0].chains, (std::vector<std::string>{"A", "B", "C"}));

    // An edited generator row no longer matches the carrier's key, so the
    // reader derives its chains from the standard list.
    std::string edited = out.str();
    const std::size_t item = edited.find("_pdbx_struct_assembly_gen.asym_id_list");
    ASSERT_NE(item, std::string::npos);
    const std::size_t value = edited.find("A,B", item);
    ASSERT_LT(value, edited.find('\n', item));
    edited.replace(value, 3, "A");
    EXPECT_EQ(MmcifDocument(edited, "w").read_block(0).assemblies[0].gens[0].chains,
              (std::vector<std::string>{"A"}));

    // No chain has atoms: the list is empty, and the carrier's key says so.
    s.assemblies[0].gens[0].chains = {"C"};
    std::ostringstream absent;
    write_mmcif_block(s, absent);
    EXPECT_EQ(MmcifDocument(absent.str(), "w").read_block(0).assemblies[0].gens[0].chains,
              (std::vector<std::string>{"C"}))
        << absent.str();

    // Every chain has atoms: the standard list says it all.
    s.assemblies[0].gens[0].chains = {"A"};
    std::ostringstream plain;
    write_mmcif_block(s, plain);
    EXPECT_EQ(plain.str().find("_oeio_"), std::string::npos) << plain.str();
    EXPECT_EQ(MmcifDocument(plain.str(), "w").read_block(0).assemblies[0].gens[0].chains,
              (std::vector<std::string>{"A"}));
}

bool as_number(const std::string& s, double& out) {
    if (s.empty()) return false;
    char* end = nullptr;
    out = std::strtod(s.c_str(), &end);
    return end == s.c_str() + s.size();
}

/// Values the reader kept raw for owned category \p cat: every (item, value)
/// filed in extra_items under any row key, and the kept-whole rows of
/// extra_rows. The writer must give these back exactly.
struct RawValues {
    std::set<std::pair<std::string, std::string>> filed;
    std::vector<std::map<std::string, std::string>> whole_rows;

    RawValues(const Structure& s, const std::string& cat) {
        for (const auto& c : s.extra_items) {
            if (lower(c.first) != cat) continue;
            for (const auto& row : c.second) {
                for (const auto& item : row.second) filed.insert({lower(item.first), item.second});
            }
        }
        for (const RawCategory& raw : s.extra_rows) {
            if (lower(raw.name) != cat) continue;
            for (const auto& values : raw.rows) {
                std::map<std::string, std::string> row;
                for (std::size_t i = 0; i < raw.items.size() && i < values.size(); ++i) {
                    row[lower(raw.items[i])] = values[i];
                }
                whole_rows.push_back(std::move(row));
            }
        }
    }

    bool kept_whole(const ParsedCategory& src, const std::vector<std::string>& row) const {
        return std::any_of(whole_rows.begin(), whole_rows.end(), [&](const auto& kept) {
            for (std::size_t i = 0; i < src.items.size(); ++i) {
                const auto it = kept.find(src.items[i]);
                if (it == kept.end() || it->second != row[i]) return false;
            }
            return true;
        });
    }
};

/// Deliberate normalisations, as (category, item): see the task report.
bool exempt(const std::string& category, const std::string& item) {
    static const std::set<std::pair<std::string, std::string>> EXEMPT = {};
    return EXEMPT.count({category, item}) != 0;
}

/// Every row of every non-regenerated source category is present in the
/// written file with the same values, each written row standing for at most
/// one source row. Values compare as raw text, except a modelled item of an
/// owned category that the model stores for its row (it is not filed raw and
/// the row is not kept whole): the writer prints that value from the model,
/// so it may differ in spelling but not as a number ("40.960" -> "40.96").
void expect_values_survive(const std::string& name, const std::string& source) {
    const Structure read = MmcifDocument(source, name).read_block(0);
    std::ostringstream out;
    write_mmcif_block(read, out);
    const auto before = parse_categories(source);
    const auto after = parse_categories(out.str());
    int failures = 0;
    for (const auto& entry : before) {
        const std::string& cat = entry.first;
        const ParsedCategory& src = entry.second;
        if (is_regenerated_category(cat) || cat.rfind("_oeio_", 0) == 0) continue;
        const auto found = after.find(cat);
        if (found == after.end()) {
            ADD_FAILURE() << name << ": category " << cat << " missing";
            continue;
        }
        const ParsedCategory& dst = found->second;
        const CarrierSpec* spec = is_owned_category(cat) ? find_carrier(cat) : nullptr;
        std::set<std::string> modelled;
        std::vector<std::string> keys;
        if (spec != nullptr) {
            for (const char* m : spec->modelled_items) modelled.insert(lower(m));
            for (const char* k : spec->key_items) keys.push_back(lower(k));
        }
        if (keys.empty()) keys = src.items;
        const RawValues raw(read, cat);
        std::vector<bool> used(dst.rows.size(), false);
        for (const auto& row : src.rows) {
            const bool whole_raw = spec == nullptr || raw.kept_whole(src, row);
            const auto matches = [&](const std::vector<std::string>& other, const std::vector<std::string>& items) {
                for (const std::string& item : items) {
                    const int s = src.column(item);
                    const int d = dst.column(item);
                    if (s < 0) continue;
                    if (exempt(cat, item)) continue;
                    if (d < 0) return false;
                    const std::string& a = row[static_cast<std::size_t>(s)];
                    const std::string& b = other[static_cast<std::size_t>(d)];
                    if (a == b) continue;
                    const bool stored = !whole_raw && modelled.count(item) != 0 && raw.filed.count({item, a}) == 0;
                    double x = 0, y = 0;
                    if (!(stored && as_number(a, x) && as_number(b, y) && x == y)) return false;
                }
                return true;
            };
            std::size_t match = dst.rows.size();
            for (std::size_t d = 0; d < dst.rows.size() && match == dst.rows.size(); ++d) {
                if (!used[d] && matches(dst.rows[d], src.items)) match = d;
            }
            if (match != dst.rows.size()) {
                used[match] = true;
                continue;
            }
            const bool keyed = std::any_of(dst.rows.begin(), dst.rows.end(),
                                           [&](const auto& other) { return matches(other, keys); });
            if (failures++ < 25) {
                std::string text;
                for (std::size_t i = 0; i < src.items.size(); ++i) text += " " + src.items[i] + "=" + row[i];
                ADD_FAILURE() << name << ": " << cat << (keyed ? " row differs:" : " row missing:") << text;
            }
        }
    }
    EXPECT_EQ(failures, 0) << name;
}

TEST(MmcifWriteValues, EverySourceValueSurvives) {
    for (const char* name : {"1crn.cif.gz", "3htb.cif.gz", "1aho.cif.gz", "2buk.cif.gz", "1bna.cif.gz",
                             "1l2y.cif.gz", "schrodinger_style.cif"}) {
        expect_values_survive(name, read_text_file(oeio::test::fixture_path(name)));
    }
}

/// Inline block: write, read back, compare the model and the source values.
void expect_block_round_trips(const std::string& categories) {
    const std::string text = "data_t\n" + categories + MINIMAL_ATOMS;
    const Structure a = MmcifDocument(text, "t").read_block(0);
    std::ostringstream out;
    write_mmcif_block(a, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why << "\n" << out.str();
    expect_values_survive("inline", text);
}

TEST(MmcifWriteValues, LabelAtomIdsThatDifferFromAuthorNamesSurvive) {
    // Connection partners resolve to the atoms' author names; the label ids
    // of both _struct_conn and _atom_site are written back as they were read.
    const std::string text = std::string("data_t\n") + oeio::test::LABEL_ATOM_DISULFIDE;
    const Structure a = MmcifDocument(text, "t").read_block(0);
    ASSERT_EQ(a.connections.size(), 1u);
    EXPECT_EQ(a.connections[0].p1.atom, "SG");
    EXPECT_EQ(a.connections[0].p2.atom, "SG");
    std::ostringstream out;
    write_mmcif_block(a, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why << "\n" << out.str();
    expect_values_survive("label atom ids", text);
    // _atom_site is regenerated, so expect_values_survive does not look at it.
    const ParsedCategory sites = parse_categories(out.str()).at("_atom_site");
    const int label = sites.column("label_atom_id");
    const int auth = sites.column("auth_atom_id");
    ASSERT_TRUE(label >= 0 && auth >= 0);
    std::vector<std::pair<std::string, std::string>> names;
    for (const auto& row : sites.rows)
        names.emplace_back(row[static_cast<std::size_t>(label)], row[static_cast<std::size_t>(auth)]);
    EXPECT_EQ(names, (std::vector<std::pair<std::string, std::string>>{
                         {"CB", "CB"}, {"SG1", "SG"}, {"SG1", "SG"}, {"CB", "CB"}}));
}

/// A held numeric item whose value is not a number is written as read, not
/// as the model's default.
TEST(MmcifWriteValues, NonNumericHeldValuesSurvive) {
    std::string text = read_text_file(oeio::test::fixture_path("1crn.cif.gz"));
    const auto replace = [&text](const std::string& from, const std::string& to) {
        const std::size_t at = text.find(from);
        ASSERT_NE(at, std::string::npos) << from;
        text.replace(at, from.size(), to);
    };
    replace("_cell.Z_PDB              2 ", "_cell.Z_PDB              two ");
    replace("_struct_sheet.number_strands   2 ", "_struct_sheet.number_strands   some ");
    expect_values_survive("non-numeric", text);
}

TEST(MmcifWriteValues, ExtraRowsJoinTheModelRowsOfTheirCategory) {
    // Rows the model cannot represent share a loop with the model's rows; the
    // writer adds no column the source lacked to them.
    expect_block_round_trips(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.details
_struct_conf.beg_label_comp_id
HELX_P HELX_P1 ILE A 7 PRO A 19 ? ILE
TURN_P TURN_P1 GLY A 20 ALA A 23 'type I turn' GLY
loop_
_struct_conf_type.id
_struct_conf_type.criteria
HELX_P DSSP
TURN_P DSSP
loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
1 Y 1 A LEU 164
2 N 1 A HOH 500
)");
}

TEST(MmcifWriteValues, FiledNullsReplaceReaderDefaultsAndUnstoredKeys) {
    // A null helix class reads back as class 1, and a null ordinal is stored
    // nowhere, so both nulls come back as written.
    expect_block_round_trips(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_PDB_helix_class
_struct_conf.pdbx_PDB_helix_length
HELX_P HELX_P1 1 ILE A 7 PRO A 19 ? .
loop_
_audit_author.name
_audit_author.pdbx_ordinal
'Doe, J.' 1
'Roe, R.' ?
_cell.entry_id ?
_cell.length_a 10.0
_cell.length_b 10.0
_cell.length_c 10.0
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_cell.Z_PDB ?
)");
}

TEST(MmcifWriteValues, EditedValueIsNotErasedByAFiledNull) {
    Structure s = MmcifDocument(std::string("data_t\n_cell.length_a 10\n_cell.length_b 10\n"
                                            "_cell.length_c 10\n_cell.Z_PDB ?\n") + MINIMAL_ATOMS, "t")
                      .read_block(0);
    s.crystal.z = 4;
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(MmcifDocument(out.str(), "w").read_block(0).crystal.z, 4);
}

/// Phenix writes CRYST1 without Z. The cell stays typed in mmCIF with a null
/// Z, the PDB view gains no Z, and wwPDB's null Z still reads as 1.
TEST(MmcifWriteValues, Cryst1WithoutZKeepsTypedCell) {
    const std::vector<PdbRecord> crystal = {
        {"CRYST1", "   50.000   60.000   70.000  90.00  90.00  90.00 P 21 21 21"},
        {"SCALE1", "      0.020000  0.000000  0.000000        0.00000"},
        {"SCALE2", "      0.000000  0.016667  0.000000        0.00000"},
        {"SCALE3", "      0.000000  0.000000  0.014286        0.00000"},
    };
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    from_pdb_records(crystal, s);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::string text = out.str();
    EXPECT_NE(text.find("_cell.length_a"), std::string::npos) << text;
    EXPECT_NE(text.find("_symmetry.space_group_name_H-M"), std::string::npos) << text;
    EXPECT_EQ(text.find("cell_absent"), std::string::npos) << text;
    EXPECT_EQ(text.find("_oeio_pdb_record"), std::string::npos) << text;
    const Structure b = MmcifDocument(text, "w").read_block(0);
    ASSERT_TRUE(b.crystal.has_cell);
    EXPECT_FALSE(b.crystal.z.has_value());
    std::vector<PdbRecord> cryst1;
    for (const PdbRecord& r : to_pdb_records(b)) {
        if (r.first == "CRYST1") cryst1.push_back(r);
    }
    EXPECT_EQ(cryst1, std::vector<PdbRecord>{crystal[0]});

    const Structure wwpdb = MmcifDocument(std::string("data_t\n_cell.length_a 10\n_cell.length_b 10\n"
                                                      "_cell.length_c 10\n_cell.Z_PDB ?\n") + MINIMAL_ATOMS, "t")
                                .read_block(0);
    EXPECT_EQ(wwpdb.crystal.z, 1);
}

TEST(MmcifWriteValues, NullSourceIdKeepsItsMarkerAndItsRowItems) {
    // The writer gives a source row without an id pdbx_src_id 1; the null
    // marker as written and the row's other items must come back with it.
    const std::string categories = R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'First protein'
2 polymer 'Second protein'
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_src_id
_entity_src_gen.pdbx_gene_src_scientific_name
_entity_src_gen.pdbx_alt_source_flag
1 ? 'Homo sapiens' sample
2 . 'Mus musculus' model
)";
    expect_block_round_trips(categories);
    const Structure a = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    std::ostringstream out;
    write_mmcif_block(a, out);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    const auto items = b.extra_items.find("_entity_src_gen");
    ASSERT_NE(items, b.extra_items.end()) << out.str();
    using Items = std::vector<std::pair<std::string, std::string>>;
    ASSERT_EQ(items->second.count("1|1"), 1u) << out.str();
    EXPECT_EQ(items->second.at("1|1"), (Items{{"pdbx_src_id", "?"}, {"pdbx_alt_source_flag", "sample"}}));
    ASSERT_EQ(items->second.count("2|1"), 1u) << out.str();
    EXPECT_EQ(items->second.at("2|1"), (Items{{"pdbx_src_id", "."}, {"pdbx_alt_source_flag", "model"}}));
}

TEST(MmcifWriteValues, IdenticalRowsAreEachWritten) {
    // Each written row stands for one source row, so repeats must all survive.
    expect_block_round_trips(R"(loop_
_citation_author.citation_id
_citation_author.name
primary 'Doe, J.'
primary 'Doe, J.'
loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
1 N 1 A HOH 500
1 N 1 A HOH 500
)");
}

TEST(MmcifWriteValues, DeletedSourceRowTakesItsItemsAlong) {
    const std::string categories = R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'First protein'
2 polymer 'Second protein'
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_src_id
_entity_src_gen.pdbx_gene_src_scientific_name
_entity_src_gen.pdbx_gene_src_gene
_entity_src_gen.pdbx_alt_source_flag
1 1 'Homo sapiens' GENE1 sample
2 1 'Mus musculus' GENE2 model
)";
    Structure s = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_EQ(s.entities.size(), 2u);
    ASSERT_EQ(s.extra_items.at("_entity_src_gen").count("1|1"), 1u);
    s.entities[0].source.clear();
    s.entities[0].source_category.clear();
    s.entities[0].source_id.clear();
    std::ostringstream out;
    write_mmcif_block(s, out);
    const auto written = parse_categories(out.str());
    const ParsedCategory& gen = written.at("_entity_src_gen");
    ASSERT_EQ(gen.rows.size(), 1u) << out.str();
    const std::vector<std::pair<std::string, std::string>> expected = {
        {"entity_id", "2"}, {"pdbx_src_id", "1"}, {"pdbx_gene_src_scientific_name", "Mus musculus"},
        {"pdbx_gene_src_gene", "GENE2"}, {"pdbx_alt_source_flag", "model"}};
    for (const auto& item : expected) {
        const int c = gen.column(item.first);
        ASSERT_GE(c, 0) << item.first;
        EXPECT_EQ(gen.rows[0][static_cast<std::size_t>(c)], item.second) << item.first;
    }
    EXPECT_EQ(out.str().find("GENE1"), std::string::npos) << out.str();
    EXPECT_EQ(out.str().find("sample"), std::string::npos) << out.str();
}

/// Deletes connection \p gone of 1AHO, whose disulfides carry their label
/// partners as extra items, and checks that every other connection is written
/// with its own items (ids may renumber, distances may be respelled).
void expect_connection_deletion_keeps_items(std::size_t gone) {
    const std::string source = read_text_file(oeio::test::fixture_path("1aho.cif.gz"));
    const ParsedCategory src = parse_categories(source).at("_struct_conn");
    Structure s = MmcifDocument(source, "1aho").read_block(0);
    ASSERT_EQ(s.connections.size(), src.rows.size());
    ASSERT_LT(gone, src.rows.size());
    s.connections.erase(s.connections.begin() + static_cast<std::ptrdiff_t>(gone));
    std::ostringstream out;
    write_mmcif_block(s, out);
    const ParsedCategory dst = parse_categories(out.str()).at("_struct_conn");
    ASSERT_EQ(dst.rows.size(), src.rows.size() - 1);
    std::size_t d = 0;
    for (std::size_t r = 0; r < src.rows.size(); ++r) {
        if (r == gone) continue;
        for (std::size_t i = 0; i < src.items.size(); ++i) {
            if (src.items[i] == "id" || src.items[i] == "pdbx_dist_value") continue;
            const int c = dst.column(src.items[i]);
            ASSERT_GE(c, 0) << src.items[i];
            EXPECT_EQ(dst.rows[d][static_cast<std::size_t>(c)], src.rows[r][i])
                << "deleted row " << gone << ", source row " << r << ", " << src.items[i];
        }
        ++d;
    }
}

TEST(MmcifWriteValues, DeletedLastConnectionTakesItsItemsAlong) {
    expect_connection_deletion_keeps_items(4);
}

// Connection ids are positional (type plus count), so their extra items are
// keyed by the connection's identity: deleting any connection must not hand
// its items to the next one of its type.
TEST(MmcifWriteValues, DeletedConnectionAnywhereTakesItsItemsAlong) {
    for (std::size_t gone = 0; gone < 5; ++gone) expect_connection_deletion_keeps_items(gone);
}

using Items = std::vector<std::pair<std::string, std::string>>;

/// Reads \p categories, removes element \p gone of \p category from the model
/// with \p erase, writes and re-reads. Every source row but the deleted one
/// must be written in order with each of its items as written (raw ids
/// included: each source id differs from its position, so it is filed), no
/// written row may carry the deleted row's \p gone_marker, and the re-read block
/// must file each surviving element's extra items as the first read did. The
/// survivors' keys may change (a deletion can leave a colliding identity
/// unique), their items may not. The written text goes to \p written if given.
template <class Erase>
void expect_deletion_keeps_items(const std::string& categories, const std::string& category,
                                 std::size_t gone, const std::string& gone_marker, Erase erase,
                                 std::string* written = nullptr) {
    const std::string text = "data_t\n" + categories + MINIMAL_ATOMS;
    const ParsedCategory src = parse_categories(text).at(category);
    Structure a = MmcifDocument(text, "t").read_block(0);
    const std::vector<std::string> keys = identity_keys(a, category);
    ASSERT_EQ(keys.size(), src.rows.size());
    const auto& filed = a.extra_items.at(category);
    ASSERT_EQ(filed.size(), src.rows.size()) << "every source row files its raw id";
    std::vector<Items> expected;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        if (i != gone) expected.push_back(filed.at(keys[i]));
    }
    erase(a);
    std::ostringstream out;
    write_mmcif_block(a, out);
    const ParsedCategory dst = parse_categories(out.str()).at(category);
    ASSERT_EQ(dst.rows.size(), src.rows.size() - 1) << out.str();
    std::size_t d = 0;
    for (std::size_t r = 0; r < src.rows.size(); ++r) {
        if (r == gone) continue;
        for (std::size_t i = 0; i < src.items.size(); ++i) {
            const int c = dst.column(src.items[i]);
            ASSERT_GE(c, 0) << src.items[i];
            EXPECT_EQ(dst.rows[d][static_cast<std::size_t>(c)], src.rows[r][i])
                << "source row " << r << ", " << src.items[i] << "\n" << out.str();
        }
        ++d;
    }
    for (const auto& row : dst.rows) {
        EXPECT_EQ(std::find(row.begin(), row.end(), gone_marker), row.end()) << out.str();
    }
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    const std::vector<std::string> survivors = identity_keys(b, category);
    ASSERT_EQ(survivors.size(), expected.size());
    const auto& refiled = b.extra_items.at(category);
    EXPECT_EQ(refiled.size(), expected.size()) << out.str();
    for (std::size_t j = 0; j < survivors.size(); ++j) {
        const auto it = refiled.find(survivors[j]);
        ASSERT_NE(it, refiled.end()) << "survivor " << j << "\n" << out.str();
        EXPECT_EQ(it->second, expected[j]) << "survivor " << j << "\n" << out.str();
    }
    if (written != nullptr) *written = out.str();
}

TEST(MmcifWriteValues, DeletedMiddleAuthorTakesItsItemsAlong) {
    expect_deletion_keeps_items(R"(loop_
_audit_author.name
_audit_author.pdbx_ordinal
_audit_author.identifier_ORCID
'Doe, J.' 10 0000-0001
'Roe, R.' 20 0000-0002
'Poe, E.' 30 0000-0003
)",
                                "_audit_author", 1, "0000-0002",
                                [](Structure& s) { s.meta.authors.erase(s.meta.authors.begin() + 1); });
}

TEST(MmcifWriteValues, DeletedMiddleUnobservedResidueTakesItsItemsAlong) {
    expect_deletion_keeps_items(R"(loop_
_pdbx_unobs_or_zero_occ_residues.id
_pdbx_unobs_or_zero_occ_residues.PDB_model_num
_pdbx_unobs_or_zero_occ_residues.polymer_flag
_pdbx_unobs_or_zero_occ_residues.occupancy_flag
_pdbx_unobs_or_zero_occ_residues.auth_asym_id
_pdbx_unobs_or_zero_occ_residues.auth_comp_id
_pdbx_unobs_or_zero_occ_residues.auth_seq_id
_pdbx_unobs_or_zero_occ_residues.label_asym_id
_pdbx_unobs_or_zero_occ_residues.label_comp_id
_pdbx_unobs_or_zero_occ_residues.label_seq_id
11 1 Y 1 A MET 1 A MET 101
12 1 Y 1 A LYS 2 A LYS 102
13 1 Y 1 A GLU 3 A GLU 103
)",
                                "_pdbx_unobs_or_zero_occ_residues", 1, "102", [](Structure& s) {
                                    s.missing_residues.erase(s.missing_residues.begin() + 1);
                                });
}

TEST(MmcifWriteValues, DeletedMiddleHelixTakesItsItemsAlong) {
    // The conformation type is not modelled, so the middle helix's type goes
    // with it too.
    expect_deletion_keeps_items(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_PDB_helix_class
_struct_conf.pdbx_PDB_helix_length
_struct_conf.beg_label_seq_id
HELX_P H1 AA1 ILE A 7 PRO A 19 1 13 107
HELX_RH_3T_P H2 AA2 GLY A 25 ALA A 30 5 6 125
HELX_P H3 AA3 SER A 40 LEU A 50 1 11 140
)",
                                "_struct_conf", 1, "HELX_RH_3T_P",
                                [](Structure& s) { s.helices.erase(s.helices.begin() + 1); });
}

TEST(MmcifWriteValues, RepeatedIdentityKeepsEachRowsItems) {
    // Two authors of one name: the occurrence suffix keeps their rows apart.
    const std::string categories = R"(loop_
_audit_author.name
_audit_author.pdbx_ordinal
_audit_author.identifier_ORCID
'Smith, J.' 1 0000-0001
'Doe, J.'   2 0000-0002
'Smith, J.' 3 0000-0003
)";
    expect_block_round_trips(categories);
    const Structure a = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    const auto& filed = a.extra_items.at("_audit_author");
    ASSERT_EQ(filed.size(), 3u);
    EXPECT_EQ(filed.at("Smith, J."), (Items{{"pdbx_ordinal", "1"}, {"identifier_ORCID", "0000-0001"}}));
    EXPECT_EQ(filed.at("Doe, J."), (Items{{"pdbx_ordinal", "2"}, {"identifier_ORCID", "0000-0002"}}));
    EXPECT_EQ(filed.at("Smith, J.#2"), (Items{{"pdbx_ordinal", "3"}, {"identifier_ORCID", "0000-0003"}}));
}

/// Round-trips \p categories and checks that the first read files one key per
/// source row of \p category, so no row's extra items overwrote another's.
void expect_one_key_per_row(const std::string& categories, const std::string& category, std::size_t rows) {
    expect_block_round_trips(categories);
    const Structure a = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    const std::vector<std::string> keys = identity_keys(a, category);
    ASSERT_EQ(keys.size(), rows);
    EXPECT_EQ(std::set<std::string>(keys.begin(), keys.end()).size(), rows) << ::testing::PrintToString(keys);
    EXPECT_EQ(a.extra_items.at(category).size(), rows);
}

TEST(MmcifWriteValues, NameSpellingAnOccurrenceSuffixKeepsItsRow) {
    // A name that already ends in "#2" must not take the key of the second
    // occurrence of "A".
    expect_one_key_per_row(R"(loop_
_audit_author.name
_audit_author.pdbx_ordinal
_audit_author.identifier_ORCID
A     1 0000-0001
A#2   2 0000-0002
A     3 0000-0003
)",
                           "_audit_author", 3);
}

TEST(MmcifWriteValues, NameEndingInABackslashKeepsItsRow) {
    // Escaping "#" alone would key the second "A\" and the name "A#2" alike.
    expect_one_key_per_row(R"(loop_
_audit_author.name
_audit_author.pdbx_ordinal
_audit_author.identifier_ORCID
'A\'   1 0000-0001
'A#2'  2 0000-0002
'A\'   3 0000-0003
)",
                           "_audit_author", 3);
}

TEST(MmcifWriteValues, FieldHoldingTheSeparatorKeepsItsRow) {
    // Joined unescaped, both helices read "A|1||GLY|B|C|9||ALA": the "|" in
    // one helix's begin residue name and the other's end chain shift a field
    // boundary. The occurrence suffix hides that until the first helix is
    // deleted; the second would then take over the first one's id and type.
    expect_deletion_keeps_items(R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
HELX_P       H1 'GLY|B' A 1 ALA C     9
HELX_RH_AL_P H2 GLY     A 1 ALA 'B|C' 9
)",
                                "_struct_conf", 0, "H1",
                                [](Structure& s) { s.helices.erase(s.helices.begin()); });
}

// Two helices over the same residues with one PDB helix id, told apart only
// by class and comment. Each files its own id, type and label begin.
const char* const COLLIDING_HELICES = R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_PDB_helix_class
_struct_conf.details
_struct_conf.beg_label_seq_id
HELX_P       H1 AA1 ILE A 7 PRO A 19 1 first  107
HELX_RH_3T_P H2 AA1 ILE A 7 PRO A 19 5 second 207
)";

TEST(MmcifWriteValues, CollidingHelicesRoundTripWithTheirOwnItems) {
    expect_one_key_per_row(COLLIDING_HELICES, "_struct_conf", 2);
}

// The helices share their short identity (the residues), so deleting either
// must not hand its items to the other through the occurrence suffix.
TEST(MmcifWriteValues, DeletedCollidingHelixTakesItsItemsAlong) {
    for (std::size_t gone = 0; gone < 2; ++gone) {
        SCOPED_TRACE("deleted helix " + std::to_string(gone));
        expect_deletion_keeps_items(COLLIDING_HELICES, "_struct_conf", gone, gone == 0 ? "107" : "207",
                                    [gone](Structure& s) {
                                        s.helices.erase(s.helices.begin() + static_cast<std::ptrdiff_t>(gone));
                                    });
    }
}

// Two helices equal in every modelled field but the serial the reader numbers
// them by; only unmodelled items (type, id, label begin) tell them apart.
const char* const HELICES_APART_BY_SERIAL = R"(loop_
_struct_conf.conf_type_id
_struct_conf.id
_struct_conf.pdbx_PDB_helix_id
_struct_conf.beg_auth_comp_id
_struct_conf.beg_auth_asym_id
_struct_conf.beg_auth_seq_id
_struct_conf.end_auth_comp_id
_struct_conf.end_auth_asym_id
_struct_conf.end_auth_seq_id
_struct_conf.pdbx_PDB_helix_class
_struct_conf.details
_struct_conf.beg_label_seq_id
HELX_P       H1 AA1 ILE A 7 PRO A 19 1 first 107
HELX_RH_3T_P H2 AA1 ILE A 7 PRO A 19 1 first 207
)";

TEST(MmcifWriteValues, HelicesApartBySerialRoundTripWithTheirOwnItems) {
    expect_one_key_per_row(HELICES_APART_BY_SERIAL, "_struct_conf", 2);
}

// Without the serial both would share one full identity, and the survivor of
// a deletion would take the deleted helix's items through the occurrence
// suffix.
TEST(MmcifWriteValues, DeletedHelixApartBySerialTakesItsItemsAlong) {
    for (std::size_t gone = 0; gone < 2; ++gone) {
        SCOPED_TRACE("deleted helix " + std::to_string(gone));
        expect_deletion_keeps_items(HELICES_APART_BY_SERIAL, "_struct_conf", gone, gone == 0 ? "107" : "207",
                                    [gone](Structure& s) {
                                        s.helices.erase(s.helices.begin() + static_cast<std::ptrdiff_t>(gone));
                                    });
    }
}

// Two alignments of one chain range to two references that differ only in
// accession. Each alignment files its own ref_id and label begin, and each
// reference its own sequence.
const char* const COLLIDING_DBREFS = R"(loop_
_struct_ref.id
_struct_ref.db_name
_struct_ref.db_code
_struct_ref.pdbx_db_accession
_struct_ref.pdbx_seq_one_letter_code
1 UNP LYS_HUMAN P00001 MKAAA
2 UNP LYS_HUMAN P00002 MKBBB
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_PDB_id_code
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
_struct_ref_seq.pdbx_db_accession
_struct_ref_seq.db_align_beg
_struct_ref_seq.db_align_end
_struct_ref_seq.seq_align_beg
11 1 1ABC A 1 10 P00001 1 10 101
12 2 1ABC A 1 10 P00002 1 10 201
)";

TEST(MmcifWriteValues, CollidingDbRefsRoundTripWithTheirOwnItems) {
    expect_one_key_per_row(COLLIDING_DBREFS, "_struct_ref_seq", 2);
}

// Deleting either alignment leaves the other with its own ref_id, so the one
// reference written is the survivor's, with its own accession and sequence.
TEST(MmcifWriteValues, DeletedCollidingDbRefTakesItsReferenceAlong) {
    const std::vector<std::vector<std::string>> refs = {{"1", "UNP", "LYS_HUMAN", "P00001", "MKAAA"},
                                                        {"2", "UNP", "LYS_HUMAN", "P00002", "MKBBB"}};
    const std::vector<std::string> items = {"id", "db_name", "db_code", "pdbx_db_accession",
                                            "pdbx_seq_one_letter_code"};
    for (std::size_t gone = 0; gone < 2; ++gone) {
        SCOPED_TRACE("deleted alignment " + std::to_string(gone));
        std::string written;
        expect_deletion_keeps_items(COLLIDING_DBREFS, "_struct_ref_seq", gone, gone == 0 ? "101" : "201",
                                    [gone](Structure& s) {
                                        s.dbrefs.erase(s.dbrefs.begin() + static_cast<std::ptrdiff_t>(gone));
                                    },
                                    &written);
        ASSERT_FALSE(written.empty());
        const ParsedCategory ref = parse_categories(written).at("_struct_ref");
        ASSERT_EQ(ref.rows.size(), 1u) << written;
        const std::vector<std::string>& survivor = refs[1 - gone];
        for (std::size_t i = 0; i < items.size(); ++i) {
            const int c = ref.column(items[i]);
            ASSERT_GE(c, 0) << items[i];
            EXPECT_EQ(ref.rows[0][static_cast<std::size_t>(c)], survivor[i]) << items[i] << "\n" << written;
        }
    }
}

TEST(MmcifWriteValues, NullKeyOfARowNotReKeyedKeepsItsMarker) {
    // An entity's id is written as the model stores it, so a null id is
    // filed and its row's items are keyed by the empty id the writer uses.
    expect_block_round_trips(R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
_entity.formula_weight
1 polymer 'First protein' 100.0
. non-polymer 'Odd one' 18.015
)");
}

// --- Task 26: CIF validity and keyed rows -------------------------------------------------

TEST(MmcifWrite, LongTokenWrittenAsTextField) {
    // CIF 1.1 lines hold at most 2048 characters. A longer value (a huge
    // asym_id_list) goes in a text field, where nothing but the value shares
    // its line (CIF 1.1 cannot fold a value without changing it), and a row
    // of many values is wrapped. gemmi reads the same values back.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    std::string list;
    for (int i = 0; i < 1500; ++i) list += (i == 0 ? "" : ",") + std::string("A") + std::to_string(i);
    ASSERT_GT(list.size(), 2048u);
    s.extra_categories.push_back({"_t", {"v", "w"}, {{list, "x"}, {"y", list}}});
    s.extra_categories.push_back({"_u", {"v"}, {{list}}});
    std::vector<std::string> items, row;
    for (int i = 0; i < 60; ++i) {
        items.push_back("i" + std::to_string(i));
        row.push_back(std::string(40, 'a' + static_cast<char>(i % 26)));
    }
    s.extra_categories.push_back({"_w", items, {row, row}});
    std::ostringstream out;
    write_mmcif_block(s, out);
    std::istringstream lines(out.str());
    std::string line;
    while (std::getline(lines, line)) {
        if (line.size() > 2048) {
            EXPECT_EQ(line, ";" + list);
        }
    }
    EXPECT_NE(out.str().find("\n;" + list + "\n;"), std::string::npos);
    const auto parsed = parse_categories(out.str());
    EXPECT_EQ(parsed.at("_t").rows, (std::vector<std::vector<std::string>>{{list, "x"}, {"y", list}}));
    EXPECT_EQ(parsed.at("_u").rows, (std::vector<std::vector<std::string>>{{list}}));
    EXPECT_EQ(parsed.at("_w").rows, (std::vector<std::vector<std::string>>{row, row}));
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
}

TEST(MmcifWrite, QuotedNullMarkersComeBackQuoted) {
    // '?' and '.' in quotes are the strings, not nulls; the writer keeps
    // them quoted, and bare nulls bare.
    const std::string text = std::string("data_t\n_struct.title '?'\nloop_\n_t.id\n_t.v\n1 ?\n2 '?'\n3 .\n4 '.'\n"
                                         "5 \"'?'\"\n") + MINIMAL_ATOMS;
    const Structure a = MmcifDocument(text, "t").read_block(0);
    std::ostringstream out;
    write_mmcif_block(a, out);
    for (const char* written : {"\n1 ?\n", "\n2 '?'\n", "\n3 .\n", "\n4 '.'\n", "\n5 \"'?'\"\n"}) {
        EXPECT_NE(out.str().find(written), std::string::npos) << written << "\n" << out.str();
    }
    EXPECT_NE(out.str().find("_struct.title "), std::string::npos);
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    EXPECT_EQ(b.meta.title, "?");
    std::string why;
    EXPECT_TRUE(structures_equal(a, b, &why)) << why;
}

TEST(MmcifWrite, LiteralNullTokenValuesNeedNoFromItemColumn) {
    // A quoted '.' reads as the string, so a token list can give literal
    // null markers without a column saying which values are items'.
    Structure s = MmcifDocument(std::string("data_t\n") + MINIMAL_ATOMS, "t").read_block(0);
    Entity e;
    e.id = "1";
    e.type = "polymer";
    e.compnd = {{"MOLECULE", "TEST PROTEIN"}, {"BIOLOGICAL_UNIT", "."}, {"OTHER_DETAILS", "?"}};
    s.entities = {e};
    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_EQ(out.str().find("from_item"), std::string::npos) << out.str();
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(b.entities.size(), 1u);
    EXPECT_EQ(b.entities[0].compnd, e.compnd) << out.str();
}

/// Literal strings a caller may store, including ones that look like a null
/// marker or like an encoded literal.
const std::vector<std::string> CALLER_LITERALS = {"?", ".", "'?'", "''?''", "'.'", "'abc'", "plain", ""};

TEST(MmcifRawValues, HelpersRoundTripEveryLiteral) {
    for (const std::string& text : CALLER_LITERALS) {
        const std::string raw = raw_from_text(text);
        EXPECT_FALSE(raw_is_null(raw)) << text;
        EXPECT_EQ(text_from_raw(raw), text);
    }
    EXPECT_TRUE(raw_is_null(RAW_UNKNOWN));
    EXPECT_TRUE(raw_is_null(RAW_INAPPLICABLE));
    EXPECT_EQ(text_from_raw(RAW_UNKNOWN), "");
    EXPECT_EQ(raw_from_text("?"), "'?'");
    EXPECT_EQ(raw_from_text("'?'"), "''?''");
    EXPECT_EQ(raw_from_text("'abc'"), "'abc'");
}

TEST(MmcifRawValues, CallerLiteralsSurviveWriteAndRead) {
    // A Structure built in memory: the raw values come from the public
    // helpers, not from the reader.
    Structure s;
    s.block_name = "t";
    s.meta.entry_id = "LITERALS";
    s.meta.title = "Literal values";
    Atom n;
    n.name = "N";
    n.element = "N";
    n.serial = 1;
    Residue gly;
    gly.name = "GLY";
    gly.seq_num = 1;
    gly.label_asym_id = "A";
    gly.label_seq_id = 1;
    gly.label_comp_id = "GLY";
    gly.entity_id = "1";
    gly.atoms = {n};
    Chain chain;
    chain.auth_id = "A";
    chain.residues = {gly};
    Model model;
    model.chains = {chain};
    s.models = {model};

    RawCategory extra{"_t", {"id", "v"}, {}};
    std::vector<std::pair<std::string, std::string>> items;
    for (std::size_t i = 0; i < CALLER_LITERALS.size(); ++i) {
        extra.rows.push_back({std::to_string(i + 1), raw_from_text(CALLER_LITERALS[i])});
        items.emplace_back("v" + std::to_string(i + 1), raw_from_text(CALLER_LITERALS[i]));
    }
    extra.rows.push_back({"unknown", RAW_UNKNOWN});
    extra.rows.push_back({"inapplicable", RAW_INAPPLICABLE});
    items.emplace_back("unknown", RAW_UNKNOWN);
    s.extra_categories = {extra};
    s.extra_items["_struct"]["LITERALS"] = items;
    std::ostringstream out;
    write_mmcif_block(s, out);

    // gemmi reads every literal as written and the nulls as nulls.
    const gemmi::cif::Document doc = gemmi::cif::read_memory(out.str().data(), out.str().size(), "w");
    gemmi::cif::Block block = doc.blocks.at(0);
    gemmi::cif::Table loop = block.find("_t.", {"id", "v"});
    ASSERT_EQ(loop.length(), CALLER_LITERALS.size() + 2) << out.str();
    for (std::size_t i = 0; i < CALLER_LITERALS.size(); ++i) {
        const std::string& token = loop[i][1];
        EXPECT_FALSE(gemmi::cif::is_null(token)) << CALLER_LITERALS[i] << "\n" << out.str();
        EXPECT_EQ(gemmi::cif::as_string(token), CALLER_LITERALS[i]) << out.str();
        const std::string* pair = block.find_value("_struct.v" + std::to_string(i + 1));
        ASSERT_NE(pair, nullptr) << out.str();
        EXPECT_FALSE(gemmi::cif::is_null(*pair)) << CALLER_LITERALS[i];
        EXPECT_EQ(gemmi::cif::as_string(*pair), CALLER_LITERALS[i]);
    }
    EXPECT_EQ(loop[CALLER_LITERALS.size()][1], "?");
    EXPECT_EQ(loop[CALLER_LITERALS.size() + 1][1], ".");
    const std::string* unknown = block.find_value("_struct.unknown");
    ASSERT_NE(unknown, nullptr) << out.str();
    EXPECT_EQ(*unknown, "?");

    // oeio reads back raw values that text_from_raw turns into the literals.
    const Structure b = MmcifDocument(out.str(), "w").read_block(0);
    const RawCategory* back = nullptr;
    for (const RawCategory& c : b.extra_categories) {
        if (c.name == "_t") back = &c;
    }
    ASSERT_NE(back, nullptr);
    ASSERT_EQ(back->rows.size(), CALLER_LITERALS.size() + 2);
    std::map<std::string, std::string> filed;
    for (const auto& [item, raw] : b.extra_items.at("_struct").at("LITERALS")) filed[item] = raw;
    for (std::size_t i = 0; i < CALLER_LITERALS.size(); ++i) {
        EXPECT_FALSE(raw_is_null(back->rows[i][1])) << CALLER_LITERALS[i];
        EXPECT_EQ(text_from_raw(back->rows[i][1]), CALLER_LITERALS[i]);
        const std::string& raw = filed.at("v" + std::to_string(i + 1));
        EXPECT_FALSE(raw_is_null(raw)) << CALLER_LITERALS[i];
        EXPECT_EQ(text_from_raw(raw), CALLER_LITERALS[i]);
    }
    EXPECT_EQ(back->rows[CALLER_LITERALS.size()][1], RAW_UNKNOWN);
    EXPECT_EQ(back->rows[CALLER_LITERALS.size() + 1][1], RAW_INAPPLICABLE);
    EXPECT_EQ(filed.at("unknown"), RAW_UNKNOWN);
    std::string why;
    EXPECT_TRUE(structures_equal(s, b, &why)) << why;
}

TEST(MmcifWriteValues, AssemblyGenRowsSharingAnAuthorChainKeepTheirLists) {
    // Label subchains A and B both belong to author chain A, so the writer
    // regenerates one key for both rows; the second is kept whole.
    expect_block_round_trips(R"(_pdbx_struct_assembly.id 1
_pdbx_struct_assembly.details author_defined_assembly
_pdbx_struct_assembly.oligomeric_details monomeric
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1 A
1 1 B
_pdbx_struct_oper_list.id 1
_pdbx_struct_oper_list.type 'identity operation'
)");
}

TEST(MmcifWriteValues, DuplicateExptlMethodsKeepTheirItems) {
    expect_block_round_trips(R"(_entry.id 1ABC
loop_
_exptl.entry_id
_exptl.method
_exptl.crystals_number
1ABC 'X-RAY DIFFRACTION' 1
1ABC 'X-RAY DIFFRACTION' 2
)");
    const Structure a = MmcifDocument(std::string("data_t\n_entry.id 1ABC\nloop_\n_exptl.entry_id\n_exptl.method\n"
                                                  "1ABC 'X-RAY DIFFRACTION'\n1ABC 'X-RAY DIFFRACTION'\n") +
                                          MINIMAL_ATOMS,
                                      "t")
                            .read_block(0);
    EXPECT_EQ(a.meta.methods, std::vector<std::string>{"X-RAY DIFFRACTION"});
}

TEST(MmcifWriteValues, DuplicateKeyRowsKeptWhole) {
    // Dictionary-invalid repeats of a key: the first row is the model's, a
    // later one passes through whole instead of merging into it.
    const std::string categories = R"(loop_
_entity.id
_entity.type
_entity.pdbx_description
_entity.formula_weight
1 polymer 'Protein one' 100
1 polymer 'Protein again' 200
2 water water 18
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.name
GLY 'peptide linking' GLYCINE
GLY 'peptide linking' 'GLYCINE AGAIN'
HOH non-polymer WATER
loop_
_struct_sheet.id
_struct_sheet.number_strands
_struct_sheet.type
S1 2 first
S1 3 second
loop_
_struct_site.id
_struct_site.pdbx_evidence_code
_struct_site.details
AC1 Software 'BINDING SITE FOR RESIDUE HOH A 101'
AC1 Author 'SECOND ROW'
)";
    expect_block_round_trips(categories);
    const Structure a = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    ASSERT_EQ(a.entities.size(), 2u);
    EXPECT_EQ(a.entities[0].description, "Protein one");
    ASSERT_GE(a.components.size(), 2u);
    EXPECT_EQ(a.components[0].name, "GLYCINE");
    EXPECT_EQ(a.components[1].id, "HOH");
    ASSERT_EQ(a.sheets.size(), 1u);
    EXPECT_EQ(a.sheets[0].num_strands, 2);
    ASSERT_EQ(a.sites.size(), 1u);
    EXPECT_EQ(a.sites[0].evidence, "Software");
}

TEST(MmcifWriteValues, NullStructRefIdKeepsItsItems) {
    // A null reference id is written null again, so the reference row's
    // items stay keyed by it.
    expect_block_round_trips(R"(_struct_ref.id ?
_struct_ref.db_name UNP
_struct_ref.db_code LYS_CHICK
_struct_ref.pdbx_db_accession P00698
_struct_ref.pdbx_seq_one_letter_code KVFGRCELAAAMKRHGLDNYRG
_struct_ref_seq.align_id 1
_struct_ref_seq.ref_id ?
_struct_ref_seq.pdbx_strand_id A
_struct_ref_seq.pdbx_auth_seq_align_beg 1
_struct_ref_seq.pdbx_auth_seq_align_end 129
_struct_ref_seq.db_align_beg 19
_struct_ref_seq.db_align_end 147
)");
}

TEST(MmcifWriteValues, SourceRowWithoutIdColumnStaysWithout) {
    const std::string categories = R"(_entity.id 1
_entity.type polymer
_entity.pdbx_description 'Protein'
_entity_src_gen.entity_id 1
_entity_src_gen.pdbx_gene_src_scientific_name 'Homo sapiens'
_entity_src_gen.pdbx_alt_source_flag sample
)";
    expect_block_round_trips(categories);
    const Structure a = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    std::ostringstream out;
    write_mmcif_block(a, out);
    EXPECT_EQ(out.str().find("pdbx_src_id"), std::string::npos) << out.str();
    EXPECT_NE(out.str().find("sample"), std::string::npos) << out.str();
}

TEST(MmcifWriteValues, IdsSurviveADeletion) {
    // Ids equal to their position stay with their row after an earlier row
    // is deleted, and a new row takes an id no kept row has.
    const std::string categories = R"(loop_
_audit_author.name
_audit_author.pdbx_ordinal
_audit_author.identifier_ORCID
'Doe, J.' 1 0000-0001
'Roe, R.' 2 0000-0002
'Poe, E.' 3 0000-0003
)";
    Structure s = MmcifDocument("data_t\n" + categories + MINIMAL_ATOMS, "t").read_block(0);
    s.meta.authors.erase(s.meta.authors.begin());
    s.meta.authors.push_back("New, N.");
    std::ostringstream out;
    write_mmcif_block(s, out);
    const ParsedCategory authors = parse_categories(out.str()).at("_audit_author");
    const int name = authors.column("name");
    const int ordinal = authors.column("pdbx_ordinal");
    ASSERT_TRUE(name >= 0 && ordinal >= 0);
    std::vector<std::pair<std::string, std::string>> rows;
    for (const auto& row : authors.rows) {
        rows.emplace_back(row[static_cast<std::size_t>(name)], row[static_cast<std::size_t>(ordinal)]);
    }
    EXPECT_EQ(rows, (std::vector<std::pair<std::string, std::string>>{
                        {"Roe, R.", "2"}, {"Poe, E.", "3"}, {"New, N.", "4"}}))
        << out.str();

    // 1AHO's disulfides: deleting the second keeps disulf3 and disulf4.
    const std::string source = read_text_file(oeio::test::fixture_path("1aho.cif.gz"));
    const ParsedCategory src = parse_categories(source).at("_struct_conn");
    Structure aho = MmcifDocument(source, "1aho").read_block(0);
    ASSERT_GE(aho.connections.size(), 3u);
    aho.connections.erase(aho.connections.begin() + 1);
    std::ostringstream written;
    write_mmcif_block(aho, written);
    const ParsedCategory dst = parse_categories(written.str()).at("_struct_conn");
    std::vector<std::string> expected, actual;
    for (std::size_t r = 0; r < src.rows.size(); ++r) {
        if (r != 1) expected.push_back(src.rows[r][static_cast<std::size_t>(src.column("id"))]);
    }
    for (const auto& row : dst.rows) actual.push_back(row[static_cast<std::size_t>(dst.column("id"))]);
    EXPECT_EQ(actual, expected);
}

TEST(MmcifWrite, CompndAndSourceTokensShareTheReadersDerivation) {
    CompndItems items;
    items.description = "Lysozyme";
    items.chains = "A, B";
    items.fragment = "F";
    items.synonym = "S";
    items.ec = "3.2.1.17";
    items.src_method = "man";
    items.mutation = "yes";
    items.details = "D";
    EXPECT_EQ(derive_compnd(items),
              (std::vector<SpecToken>{{"MOLECULE", "Lysozyme"}, {"CHAIN", "A, B"}, {"FRAGMENT", "F"},
                                      {"SYNONYM", "S"}, {"EC", "3.2.1.17"}, {"ENGINEERED", "YES"},
                                      {"MUTATION", "YES"}, {"OTHER_DETAILS", "D"}}));
    items.src_method = "nat";
    items.mutation.clear();
    items.fragment.clear();
    EXPECT_EQ(derive_compnd(items),
              (std::vector<SpecToken>{{"MOLECULE", "Lysozyme"}, {"CHAIN", "A, B"}, {"SYNONYM", "S"},
                                      {"EC", "3.2.1.17"}, {"OTHER_DETAILS", "D"}}));

    const std::map<std::string, std::string> row = {{"organism_scientific", "synthetic construct"},
                                                    {"ncbi_taxonomy_id", "32630"}};
    const auto value = [&row](const std::string& item) {
        const auto it = row.find(item);
        return it == row.end() ? std::string() : it->second;
    };
    EXPECT_EQ(derive_source("_pdbx_entity_src_syn", "syn", value),
              (std::vector<SpecToken>{{"SYNTHETIC", "YES"}, {"ORGANISM_SCIENTIFIC", "synthetic construct"},
                                      {"ORGANISM_TAXID", "32630"}}));
    // Without a source row, only a synthetic method gives a token.
    EXPECT_EQ(derive_source("", "syn", value), (std::vector<SpecToken>{{"SYNTHETIC", "YES"}}));
    EXPECT_TRUE(derive_source("", "man", value).empty());

    // The reader gives exactly these tokens for a block with these items.
    const Structure s = MmcifDocument(std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.src_method syn
_entity.pdbx_description Lysozyme
_entity.pdbx_ec 3.2.1.17
_entity.details D
_entity_poly.entity_id 1
_entity_poly.pdbx_strand_id A
_entity_name_com.entity_id 1
_entity_name_com.name S
_pdbx_entity_src_syn.entity_id 1
_pdbx_entity_src_syn.pdbx_src_id 1
_pdbx_entity_src_syn.organism_scientific 'synthetic construct'
_pdbx_entity_src_syn.ncbi_taxonomy_id 32630
)") + MINIMAL_ATOMS,
                                      "t")
                            .read_block(0);
    ASSERT_EQ(s.entities.size(), 1u);
    CompndItems read;
    read.description = "Lysozyme";
    read.chains = "A";
    read.synonym = "S";
    read.ec = "3.2.1.17";
    read.src_method = "syn";
    read.details = "D";
    EXPECT_EQ(s.entities[0].compnd, derive_compnd(read));
    EXPECT_EQ(s.entities[0].source, derive_source("_pdbx_entity_src_syn", "syn", value));
}

}  // namespace
