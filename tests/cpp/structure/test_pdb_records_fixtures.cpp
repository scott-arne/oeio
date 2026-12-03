/// \file test_pdb_records_fixtures.cpp
/// \brief Round trips of real wwPDB headers through the PDB-record codec.

#include <gtest/gtest.h>

#include <oechem.h>
#include <oesystem.h>

#include <algorithm>
#include <iterator>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "../../../src/structure/pdb_format.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {

using oeio::structure::PdbRecord;
using oeio::structure::Structure;
using oeio::structure::trim_tag;
using oeio::test::fixture_path;
using oeio::test::pdb_logically_equal;

std::vector<PdbRecord> oechem_pairs(const std::string& path) {
    OEChem::oemolistream ifs(path);
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    std::vector<PdbRecord> out;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        out.push_back({p->GetTag(), p->GetValue()});
    // from_oemol undoes OEChem's rewrite of the first MOLECULE line the same way.
    return oeio::structure::repair_oechem_compnd(std::move(out));
}

/// Stage 1 writes HET/HETNAM/HETSYN/FORMUL only for components with HETATM
/// residues and derives counts from atoms, which the codec alone never sees;
/// later stages compare these records end to end.
std::vector<PdbRecord> without_het(const std::vector<PdbRecord>& records) {
    static const std::set<std::string> HET_TAGS = {"HET", "HETNAM", "HETSYN", "FORMUL"};
    std::vector<PdbRecord> out;
    std::copy_if(records.begin(), records.end(), std::back_inserter(out),
                 [](const PdbRecord& r) { return HET_TAGS.count(trim_tag(r.first)) == 0; });
    return out;
}

std::string joined(const std::vector<PdbRecord>& records) {
    std::string text;
    for (const PdbRecord& r : records) text += r.first + r.second + "\n";
    return text;
}

/// Mapped records that fell back to passthrough, as "TAG xN" (REMARKs by
/// number), so a failure shows which family declined its group.
std::string passthrough_summary(const std::vector<PdbRecord>& extra) {
    std::map<std::string, int> counts;
    for (const PdbRecord& r : extra) {
        if (!oeio::structure::is_mapped_record(r)) continue;
        const int remark = oeio::structure::remark_number(r);
        ++counts[remark < 0 ? trim_tag(r.first) : "REMARK " + std::to_string(remark)];
    }
    std::string out;
    for (const auto& [tag, n] : counts) out += tag + " x" + std::to_string(n) + "; ";
    return out.empty() ? "none" : out;
}

/// Reads \p name with OEChem and round trips its records through the codec.
void expect_round_trip(const std::string& name) {
    const std::vector<PdbRecord> in = oechem_pairs(fixture_path(name));
    ASSERT_FALSE(in.empty()) << name;
    Structure s;
    oeio::structure::from_pdb_records(in, s);
    const std::vector<PdbRecord> out = oeio::structure::to_pdb_records(s);
    EXPECT_TRUE(pdb_logically_equal(joined(without_het(in)), joined(without_het(out))))
        << name << "; mapped records passed through: " << passthrough_summary(s.extra_pdb_records);
    // A family that declines its group still round trips through passthrough,
    // so the comparison above cannot tell a silent fallback from a mapping.
    EXPECT_EQ(passthrough_summary(without_het(s.extra_pdb_records)), "none") << name;
}

TEST(PdbRecordsFixtures, Crn) { expect_round_trip("1crn.pdb.gz"); }
TEST(PdbRecordsFixtures, Htb) { expect_round_trip("3htb.pdb.gz"); }
TEST(PdbRecordsFixtures, L2y) { expect_round_trip("1l2y.pdb.gz"); }
TEST(PdbRecordsFixtures, Bna) { expect_round_trip("1bna.pdb.gz"); }
TEST(PdbRecordsFixtures, Aho) { expect_round_trip("1aho.pdb.gz"); }
TEST(PdbRecordsFixtures, Buk) { expect_round_trip("2buk.pdb.gz"); }

TEST(PdbRecordsFixtures, InterleavedOrderCanonicalizes) {
    const std::vector<PdbRecord> in = oechem_pairs(fixture_path("interleaved_model1.pdb"));
    // The test means something only if the input puts USER before REMARK 2.
    const auto user =
        std::find_if(in.begin(), in.end(), [](const PdbRecord& r) { return trim_tag(r.first) == "USER"; });
    const auto remark = std::find_if(in.begin(), in.end(), [](const PdbRecord& r) {
        return oeio::structure::remark_number(r) == 2;
    });
    ASSERT_NE(user, in.end());
    ASSERT_NE(remark, in.end());
    EXPECT_LT(user - in.begin(), remark - in.begin());
    Structure s;
    oeio::structure::from_pdb_records(in, s);
    const std::vector<PdbRecord> out = oeio::structure::to_pdb_records(s);
    ASSERT_FALSE(out.empty());
    EXPECT_EQ(trim_tag(out.back().first), "USER");
    EXPECT_TRUE(pdb_logically_equal(joined(in), joined(out)));
}

}  // namespace
