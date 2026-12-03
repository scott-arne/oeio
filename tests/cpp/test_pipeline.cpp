#include <gtest/gtest.h>

#include "oeio/oeio.h"
#include "support/fixtures.h"

#include <oechem.h>

#include <filesystem>
#include <memory>
#include <string>

namespace oeio {
namespace test {
namespace {
/// Tag type for the TypedMolRange specialization below.
struct SourceProbe {};
}  // namespace
}  // namespace test

/// MolRange::release_source() is private, so a test cannot reach the source
/// behind a filter() or transform() range. MolRange::as<T>() hands its source
/// to TypedMolRange<T>; this specialization keeps it in a public member.
template <>
class TypedMolRange<test::SourceProbe> {
public:
    explicit TypedMolRange(std::unique_ptr<MolSource> s) : source(std::move(s)) {}
    std::unique_ptr<MolSource> source;
};

namespace test {

class PipelineTest : public ::testing::Test {
protected:
    void SetUp() override {
        tmpdir_ = std::filesystem::temp_directory_path() /
                  ("oeio_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override {
        std::filesystem::remove_all(tmpdir_);
    }

    std::string write_test_molecules() {
        std::string path = (tmpdir_ / "input.smi").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SMI);

        // Molecule with 3 heavy atoms
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::OEWriteMolecule(ofs, mol);

        // Molecule with 6 heavy atoms
        mol.Clear();
        OEChem::OESmilesToMol(mol, "c1ccccc1");
        mol.SetTitle("benzene");
        OEChem::OEWriteMolecule(ofs, mol);

        // Molecule with 1 heavy atom
        mol.Clear();
        OEChem::OESmilesToMol(mol, "C");
        mol.SetTitle("methane");
        OEChem::OEWriteMolecule(ofs, mol);

        // Molecule with 4 heavy atoms
        mol.Clear();
        OEChem::OESmilesToMol(mol, "CC(=O)O");
        mol.SetTitle("acetic_acid");
        OEChem::OEWriteMolecule(ofs, mol);

        ofs.close();
        return path;
    }

    int count_molecules(const std::string& path) {
        auto range = oeio::read(path);
        int count = 0;
        for (auto& mol : range) {
            count++;
        }
        return count;
    }

    std::filesystem::path tmpdir_;
};

TEST_F(PipelineTest, PipeReadToWrite) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "output.sdf").string();

    oeio::read(in_path) | oeio::write(out_path);

    int in_count = count_molecules(in_path);
    int out_count = count_molecules(out_path);

    EXPECT_EQ(in_count, out_count);
    EXPECT_EQ(out_count, 4);
}

TEST_F(PipelineTest, FilterReducesCount) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "filtered.sdf").string();

    // Filter to molecules with > 2 heavy atoms
    oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
        return mol.NumAtoms() > 2;
    }) | oeio::write(out_path);

    int out_count = count_molecules(out_path);

    // Should have 3 molecules: ethanol (3), benzene (6), acetic_acid (4)
    // Should exclude: methane (1)
    EXPECT_EQ(out_count, 3);
}

TEST_F(PipelineTest, TransformModifiesMolecules) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "transformed.sdf").string();

    // Transform that sets all titles to "modified"
    oeio::transform(oeio::read(in_path), [](OEChem::OEMolBase& mol) {
        mol.SetTitle("modified");
    }) | oeio::write(out_path);

    // Read back and verify titles
    auto range = oeio::read(out_path);
    std::vector<std::string> titles;
    for (auto& mol : range) {
        titles.push_back(mol.GetTitle());
    }

    ASSERT_EQ(titles.size(), 4);
    for (const auto& title : titles) {
        EXPECT_EQ(title, "modified");
    }
}

TEST_F(PipelineTest, ChainedFilterTransformWrite) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "chained.sdf").string();

    // Filter to molecules with > 2 heavy atoms, then add prefix to titles
    oeio::transform(
        oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
            return mol.NumAtoms() > 2;
        }),
        [](OEChem::OEMolBase& mol) {
            std::string old_title = mol.GetTitle();
            mol.SetTitle("filtered_" + old_title);
        }
    ) | oeio::write(out_path);

    // Read back and verify
    auto range = oeio::read(out_path);
    std::vector<std::string> titles;
    int count = 0;

    for (auto& mol : range) {
        count++;
        titles.push_back(mol.GetTitle());
    }

    EXPECT_EQ(count, 3);
    ASSERT_EQ(titles.size(), 3);

    // Check that titles have the prefix
    for (const auto& title : titles) {
        EXPECT_TRUE(title.substr(0, 9) == "filtered_");
    }
}

TEST_F(PipelineTest, FilteredReadToOEMolBase) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "molbase_filtered.sdf").string();

    // Filter + write pipeline (exercises FilteredMolSource)
    oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
        return mol.NumAtoms() > 2;
    }) | oeio::write(out_path);

    EXPECT_EQ(count_molecules(out_path), 3);
}

TEST_F(PipelineTest, ChainedFiltersCollapse) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "double_filtered.sdf").string();

    // Chain two filters — should produce same result as a single combined filter
    oeio::filter(
        oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& mol) {
            return mol.NumAtoms() > 1;  // excludes methane
        }),
        [](const OEChem::OEMolBase& mol) {
            return mol.NumAtoms() > 3;  // excludes ethanol
        }
    ) | oeio::write(out_path);

    // Should have 2 molecules: benzene (6) and acetic_acid (4)
    EXPECT_EQ(count_molecules(out_path), 2);
}

TEST_F(PipelineTest, TransformAcceptsOEMolBaseCallback) {
    std::string in_path = write_test_molecules();
    std::string out_path = (tmpdir_ / "xform.sdf").string();

    // Callback now takes OEMolBase& (widened from OEGraphMol&).
    oeio::transform(oeio::read(in_path), [](OEChem::OEMolBase& mol) {
        mol.SetTitle("x_" + std::string(mol.GetTitle()));
    }) | oeio::write(out_path);

    auto range = oeio::read(out_path);
    std::vector<std::string> titles;
    for (auto& mol : range) titles.push_back(mol.GetTitle());
    ASSERT_EQ(titles.size(), 4u);
    EXPECT_EQ(titles[0].rfind("x_", 0), 0u);  // starts with "x_"
}

TEST_F(PipelineTest, TransformPreservesConformers) {
    std::string in_path = (tmpdir_ / "mc.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 2 confs
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(in_path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto range = oeio::transform(oeio::read(in_path),
                                 [](OEChem::OEMolBase&) { /* no-op */ });
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    EXPECT_EQ((*it).NumConfs(), 2u);
}

TEST_F(PipelineTest, PipeMultiConformerPreservesConformersOnDisk) {
    std::string in_path = (tmpdir_ / "mc_src.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> c(mc.NumAtoms() * 3);
        mc.GetCoords(c.data());
        mc.NewConf(c.data());  // 3 confs total
        mc.NewConf(c.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(in_path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    std::string out_path = (tmpdir_ / "mc_out.oeb").string();
    oeio::read(in_path) | oeio::write(out_path);

    // Read the written file back and confirm conformers survived on disk.
    auto range = oeio::read(out_path);
    auto it = range.begin();
    ASSERT_NE(it, range.end());
    EXPECT_EQ((*it).NumConfs(), 3u);
}

TEST_F(PipelineTest, FilterAndTransformForwardPosition) {
    std::string in_path = write_test_molecules();
    OEChem::OEGraphMol mol;

    // Reference: the plain source's position after the first two records.
    auto plain = oeio::read(in_path).as<SourceProbe>().source;
    ASSERT_TRUE(plain->next(mol));
    ASSERT_TRUE(plain->next(mol));
    const auto after_two = plain->position();
    ASSERT_TRUE(after_two.has_value());

    // The filter skips ethanol (record 1) and yields benzene (record 2).
    auto filtered = oeio::filter(oeio::read(in_path), [](const OEChem::OEMolBase& m) {
        return m.NumAtoms() > 3;
    }).as<SourceProbe>().source;
    EXPECT_EQ(filtered->position(), std::optional<std::uint64_t>{0});
    ASSERT_TRUE(filtered->next(mol));
    EXPECT_EQ(std::string(mol.GetTitle()), "benzene");
    EXPECT_EQ(filtered->position(), after_two);

    auto transformed = oeio::transform(oeio::read(in_path), [](OEChem::OEMolBase&) {})
                           .as<SourceProbe>().source;
    EXPECT_EQ(transformed->position(), std::optional<std::uint64_t>{0});
    ASSERT_TRUE(transformed->next(mol));
    ASSERT_TRUE(transformed->next(mol));
    EXPECT_EQ(transformed->position(), after_two);
}

namespace {

/// A molecule the mmCIF writer rejects: a passthrough value with a line
/// starting with ';' cannot be written in CIF 1.1.
void make_unwritable(OEChem::OEMolBase& mol) {
    if (std::string(mol.GetTitle()) == "methane")
        OEChem::OEAddPDBData(mol, "USER  ", "line one\n;line two");
}

}  // namespace

TEST_F(PipelineTest, PipeWarnsOnceAboutRejectedRecords) {
    const std::string in_path = write_test_molecules();
    const std::string out_path = (tmpdir_ / "out.cif").string();
    CapturedWarnings warnings;
    oeio::transform(oeio::read(in_path), make_unwritable) | oeio::write(out_path);
    const std::string text = warnings.str();
    const std::string summary = "oeio: 1 of 4 records were not written to " + out_path;
    EXPECT_EQ(count_of(text, summary), 1u) << text;
    // The summary comes after the writer closed, so after its own warnings.
    EXPECT_GT(text.find(summary), text.find("methane")) << text;
    EXPECT_EQ(count_molecules(out_path), 3);
}

TEST_F(PipelineTest, PipeIntoBorrowedWriterWarnsAboutRejectedRecords) {
    const std::string in_path = write_test_molecules();
    const std::string out_path = (tmpdir_ / "borrowed.cif").string();
    CapturedWarnings warnings;
    {
        auto writer = oeio::write(out_path);
        oeio::transform(oeio::read(in_path), make_unwritable) | writer;
        EXPECT_EQ(count_of(warnings.str(), "oeio: 1 of 4 records were not written to " + out_path), 1u)
            << warnings.str();
    }
    EXPECT_EQ(count_molecules(out_path), 3);
}

namespace {

/// A user-defined format for the compile-time write<Format>() overload.
struct CifFormat {
    using WriterConfig = oeio::oechem::WriterConfig;
    static const FormatHandler* handler() {
        return FormatRegistry::instance().lookup("x.cif");
    }
};

}  // namespace

TEST_F(PipelineTest, PipeIntoCompileTimeWriterNamesThePath) {
    const std::string in_path = write_test_molecules();
    const std::string out_path = (tmpdir_ / "typed.cif").string();
    CapturedWarnings warnings;
    oeio::transform(oeio::read(in_path), make_unwritable) | oeio::write<CifFormat>(out_path);
    EXPECT_EQ(count_of(warnings.str(), "oeio: 1 of 4 records were not written to " + out_path), 1u)
        << warnings.str();
    EXPECT_EQ(count_molecules(out_path), 3);
}

TEST_F(PipelineTest, PipeWithEveryRecordWrittenIsSilent) {
    const std::string in_path = write_test_molecules();
    CapturedWarnings warnings;
    oeio::read(in_path) | oeio::write((tmpdir_ / "all.cif").string());
    EXPECT_EQ(warnings.str(), "");
}

}  // namespace test
}  // namespace oeio
