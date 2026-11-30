#include <gtest/gtest.h>

#include "oeio/oeio.h"

#include <oechem.h>

#include <filesystem>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace oeio {
namespace test {

class OEChemHandlerTest : public ::testing::Test {
protected:
    void SetUp() override {
        tmpdir_ = std::filesystem::temp_directory_path() /
                  ("oeio_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override {
        std::filesystem::remove_all(tmpdir_);
    }

    std::string write_temp_smi() {
        std::string path = (tmpdir_ / "test_mols.smi").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SMI);

        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "CC(=O)O");
        mol.SetTitle("acetic_acid");
        OEChem::OEWriteMolecule(ofs, mol);

        ofs.close();
        return path;
    }

    std::string write_temp_sdf() {
        std::string path = (tmpdir_ / "test_mols.sdf").string();
        OEChem::oemolostream ofs;
        if (!ofs.open(path)) {
            throw std::runtime_error("Failed to open " + path + " for writing");
        }
        ofs.SetFormat(OEChem::OEFormat::SDF);

        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "CC(=O)O");
        mol.SetTitle("acetic_acid");
        OEChem::OEWriteMolecule(ofs, mol);

        mol.Clear();
        OEChem::OESmilesToMol(mol, "c1ccccc1");
        mol.SetTitle("benzene");
        OEChem::OEWriteMolecule(ofs, mol);

        ofs.close();
        return path;
    }

    std::filesystem::path tmpdir_;
};

TEST_F(OEChemHandlerTest, ReadSMILES) {
    std::string path = write_temp_smi();

    auto range = oeio::read(path);
    int count = 0;
    std::vector<std::string> titles;

    for (auto& mol : range) {
        count++;
        titles.push_back(mol.GetTitle());
    }

    EXPECT_EQ(count, 2);
    ASSERT_EQ(titles.size(), 2);
    EXPECT_EQ(titles[0], "ethanol");
    EXPECT_EQ(titles[1], "acetic_acid");
}

TEST_F(OEChemHandlerTest, ReadSDF) {
    std::string path = write_temp_sdf();

    auto range = oeio::read(path);
    int count = 0;

    for (auto& mol : range) {
        count++;
    }

    EXPECT_EQ(count, 3);
}

TEST_F(OEChemHandlerTest, WriteSDF) {
    std::string out_path = (tmpdir_ / "written.sdf").string();

    auto writer = oeio::write(out_path);

    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    writer.append(mol);

    mol.Clear();
    OEChem::OESmilesToMol(mol, "CC(=O)O");
    mol.SetTitle("acetic_acid");
    writer.append(mol);

    writer.close();

    // Read back with OEChem to verify
    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(out_path));

    int count = 0;
    OEChem::OEGraphMol read_mol;
    while (OEChem::OEReadMolecule(ifs, read_mol)) {
        count++;
    }

    EXPECT_EQ(count, 2);
}

TEST_F(OEChemHandlerTest, RoundTrip) {
    std::string in_path = write_temp_sdf();
    std::string out_path = (tmpdir_ / "roundtrip.sdf").string();

    // Read molecules and collect their properties
    std::vector<std::string> original_titles;
    std::vector<unsigned int> original_atom_counts;

    {
        auto range = oeio::read(in_path);
        for (auto& mol : range) {
            original_titles.push_back(mol.GetTitle());
            original_atom_counts.push_back(mol.NumAtoms());
        }
    }

    // Write molecules
    {
        auto range = oeio::read(in_path);
        auto writer = oeio::write(out_path);
        for (auto& mol : range) {
            writer.append(mol);
        }
        writer.close();
    }

    // Read back and verify
    std::vector<std::string> roundtrip_titles;
    std::vector<unsigned int> roundtrip_atom_counts;

    {
        auto range = oeio::read(out_path);
        for (auto& mol : range) {
            roundtrip_titles.push_back(mol.GetTitle());
            roundtrip_atom_counts.push_back(mol.NumAtoms());
        }
    }

    ASSERT_EQ(original_titles.size(), roundtrip_titles.size());
    ASSERT_EQ(original_atom_counts.size(), roundtrip_atom_counts.size());

    for (size_t i = 0; i < original_titles.size(); i++) {
        EXPECT_EQ(original_titles[i], roundtrip_titles[i]);
        EXPECT_EQ(original_atom_counts[i], roundtrip_atom_counts[i]);
    }
}

TEST_F(OEChemHandlerTest, ReadIntoOEMolBase) {
    std::string path = write_temp_smi();

    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into OEMolBase& (the new virtual overload)
    OEChem::OEGraphMol container;
    OEChem::OEMolBase& mol_base = container;
    int count = 0;
    while (source->next(mol_base)) {
        EXPECT_GT(mol_base.NumAtoms(), 0);
        ++count;
        container.Clear();
    }
    EXPECT_EQ(count, 2);
}

TEST_F(OEChemHandlerTest, NextOEMolReadsMultiConformer) {
    // Write a genuine 3-conformer molecule to an OEB file.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(mc.NumAtoms() * 3);
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }

    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    // Read into an OEMol bound as OEMolBase& — must preserve all 3 conformers.
    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    ASSERT_TRUE(source->next(ref));
    EXPECT_EQ(mol.NumConfs(), 3u);
}

TEST_F(OEChemHandlerTest, NextOEGraphMolFlattensMultiConformer) {
    // Same 3-conformer OEB as above: through an OEGraphMol path each conformer
    // surfaces as its own single-conformer record (3 records), confirming the
    // dispatch does NOT route OEGraphMol through the multi-conformer overload.
    std::string path = (tmpdir_ / "multiconf.oeb").string();
    {
        OEChem::OEMol mc;
        OEChem::OESmilesToMol(mc, "CCO");
        mc.SetTitle("ethanol_mc");
        OEChem::OEAddExplicitHydrogens(mc);
        std::vector<float> coords(mc.NumAtoms() * 3);
        mc.GetCoords(coords.data());
        mc.NewConf(coords.data());
        mc.NewConf(coords.data());
        ASSERT_EQ(mc.NumConfs(), 3u);
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(path));
        OEChem::OEWriteMolecule(ofs, mc);
        ofs.close();
    }
    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});
    ASSERT_NE(source, nullptr);

    OEChem::OEGraphMol mol;
    OEChem::OEMolBase& ref = mol;
    int count = 0;
    while (source->next(ref)) { ++count; }
    EXPECT_EQ(count, 3);  // one single-conformer record per conformer
}

TEST_F(OEChemHandlerTest, AppendReturnsTrueOnSuccess) {
    auto writer = oeio::write((tmpdir_ / "ok.sdf").string());
    OEChem::OEGraphMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    EXPECT_TRUE(writer.append(mol));
}

TEST_F(OEChemHandlerTest, WriteSingleConformerOEMolKeepsConformerData) {
    // Reading an SDF record into an OEMol puts its SD tags on the conformer.
    std::string in_path = (tmpdir_ / "tagged.sdf").string();
    {
        OEChem::OEGraphMol src;
        OEChem::OESmilesToMol(src, "CCO");
        src.SetTitle("ethanol");
        OEChem::OESetSDData(src, "foo", "bar");
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(in_path));
        OEChem::OEWriteMolecule(ofs, src);
    }
    OEChem::OEMol mol;
    {
        OEChem::oemolistream ifs;
        ASSERT_TRUE(ifs.open(in_path));
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    }
    ASSERT_EQ(mol.NumConfs(), 1u);

    std::string out_path = (tmpdir_ / "out.sdf").string();
    {
        auto writer = oeio::write(out_path);
        EXPECT_TRUE(writer.append(mol));
    }

    OEChem::oemolistream ifs;
    ASSERT_TRUE(ifs.open(out_path));
    OEChem::OEGraphMol back;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back));
    EXPECT_EQ(std::string(back.GetTitle()), "ethanol");
    EXPECT_EQ(OEChem::OEGetSDData(back, "foo"), "bar");
}

TEST_F(OEChemHandlerTest, PositionAdvancesWithEachRecord) {
    std::string path = write_temp_sdf();
    auto* handler = oeio::FormatRegistry::instance().lookup(path);
    ASSERT_NE(handler, nullptr);
    auto source = handler->make_reader(path, std::any{});

    auto start = source->position();
    ASSERT_TRUE(start.has_value());
    EXPECT_EQ(*start, 0u);

    OEChem::OEGraphMol mol;
    ASSERT_TRUE(source->next(mol));
    auto first = source->position();
    ASSERT_TRUE(first.has_value());
    EXPECT_GT(*first, *start);

    ASSERT_TRUE(source->next(mol));
    auto second = source->position();
    ASSERT_TRUE(second.has_value());
    EXPECT_GT(*second, *first);
}

namespace {
class NoPositionSource : public MolSource {
public:
    bool next(OEChem::OEGraphMol&) override { return false; }
};
}  // namespace

TEST(MolSourceTest, PositionDefaultsToNullopt) {
    NoPositionSource source;
    EXPECT_FALSE(source.position().has_value());
}

namespace {
// Two SDF records of one ethanol (same title) followed by methane.
std::string write_two_conformer_sdf(const std::filesystem::path& dir) {
    std::string path = (dir / "confs.sdf").string();
    OEChem::OEMol ethanol;
    OEChem::OESmilesToMol(ethanol, "CCO");
    ethanol.SetTitle("ethanol");
    std::vector<float> coords(ethanol.NumAtoms() * 3);
    ethanol.GetCoords(coords.data());
    ethanol.NewConf(coords.data());
    OEChem::OEGraphMol methane;
    OEChem::OESmilesToMol(methane, "C");
    methane.SetTitle("methane");
    OEChem::oemolostream ofs;
    if (!ofs.open(path)) throw std::runtime_error("cannot open " + path);
    OEChem::OEWriteMolecule(ofs, ethanol);  // SDF writes one record per conformer
    OEChem::OEWriteMolecule(ofs, methane);
    ofs.close();
    return path;
}
}  // namespace

TEST_F(OEChemHandlerTest, ConfTestMergesConsecutiveRecords) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    oechem::ReaderConfig cfg;
    cfg.conf_test = oechem::CONF_TEST_OMEGA;
    auto source = FormatRegistry::instance().lookup(path)->make_reader(path, std::any{cfg});

    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    ASSERT_TRUE(source->next(ref));
    EXPECT_EQ(std::string(mol.GetTitle()), "ethanol");
    EXPECT_EQ(mol.NumConfs(), 2u);
    ASSERT_TRUE(source->next(ref));
    EXPECT_EQ(std::string(mol.GetTitle()), "methane");
    EXPECT_EQ(mol.NumConfs(), 1u);
    EXPECT_FALSE(source->next(ref));
}

TEST_F(OEChemHandlerTest, DefaultConfTestKeepsRecordsSeparate) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    auto source = FormatRegistry::instance().lookup(path)->make_reader(
        path, std::any{oechem::ReaderConfig{}});

    OEChem::OEMol mol;
    OEChem::OEMolBase& ref = mol;
    int count = 0;
    while (source->next(ref)) {
        EXPECT_EQ(mol.NumConfs(), 1u);
        ++count;
    }
    EXPECT_EQ(count, 3);
}

TEST_F(OEChemHandlerTest, UnknownConfTestThrowsFormatError) {
    std::string path = write_two_conformer_sdf(tmpdir_);
    oechem::ReaderConfig cfg;
    cfg.conf_test = 99;
    const auto* handler = FormatRegistry::instance().lookup(path);
    EXPECT_THROW(handler->make_reader(path, std::any{cfg}), FormatError);
}

TEST_F(OEChemHandlerTest, WriteToReadOnlyExtensionThrowsFormatError) {
    // OEChem reads RDF and ISIS sketch files but cannot write them. Without a
    // guard, oemolostream falls back to SMILES and writes into the file.
    for (const char* name : {"out.rdf", "out.rd", "out.skc", "OUT.RDF.gz"}) {
        const auto path = tmpdir_ / name;
        EXPECT_THROW(oeio::write(path.string()), FormatError) << name;
        EXPECT_FALSE(std::filesystem::exists(path)) << name;
    }
}

TEST_F(OEChemHandlerTest, ReadFromWriteOnlyExtensionThrowsFormatError) {
    // OEChem writes these formats but cannot read them. Without a guard,
    // oemolistream falls back to SMILES and parses the file as SMILES.
    for (const char* name : {"in.inchikey", "in.mf", "in.sln", "in.mf.gz"}) {
        const auto path = tmpdir_ / name;
        std::ofstream(path) << "CCO ethanol\n";
        EXPECT_THROW(oeio::read(path.string()), FormatError) << name;
    }
}

TEST_F(OEChemHandlerTest, ConfiguredFormatMustSupportTheDirection) {
    oechem::WriterConfig wcfg;
    wcfg.format = OEChem::OEFormat::RDF;
    EXPECT_THROW(oeio::write((tmpdir_ / "out.sdf").string(), std::any{wcfg}), FormatError);

    oechem::ReaderConfig rcfg;
    rcfg.format = OEChem::OEFormat::MF;
    EXPECT_THROW(oeio::read(write_temp_sdf(), std::any{rcfg}), FormatError);
}

namespace {
std::vector<std::pair<std::string, unsigned>> titles_and_atoms(const std::string& path) {
    std::vector<std::pair<std::string, unsigned>> out;
    for (auto& mol : oeio::read(path)) out.emplace_back(mol.GetTitle(), mol.NumAtoms());
    return out;
}
}  // namespace

TEST_F(OEChemHandlerTest, MmcifExtensionReadsAsMmcif) {
    // OEChem names mmCIF files ".cif"; ".mmcif" is not in its table.
    const auto cif = tmpdir_ / "m.cif";
    {
        OEChem::OEGraphMol mol;
        OEChem::OESmilesToMol(mol, "CCO");
        mol.SetTitle("ethanol");
        OEChem::oemolostream ofs;
        ASSERT_TRUE(ofs.open(cif.string()));
        ASSERT_TRUE(ofs.SetFormat(OEChem::OEFormat::MMCIF));
        ASSERT_EQ(OEChem::OEWriteMolecule(ofs, mol), OEChem::OEWriteMolReturnCode::Success);
    }
    const auto expected = titles_and_atoms(cif.string());
    ASSERT_EQ(expected, (std::vector<std::pair<std::string, unsigned>>{{"ethanol", 3u}}));

    // Distinct stems: on a case-insensitive filesystem (macOS default)
    // "m.mmcif" and "M.MMCIF" would be the same file.
    for (const char* name : {"lower.mmcif", "UPPER.MMCIF"}) {
        const auto copy = tmpdir_ / name;
        std::filesystem::copy_file(cif, copy);
        EXPECT_EQ(titles_and_atoms(copy.string()), expected) << name;
    }
}

TEST_F(OEChemHandlerTest, MmcifExtensionWritesMmcif) {
    for (const char* name : {"out.mmcif", "out.mmcif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        {
            auto writer = oeio::write(path);
            OEChem::OEGraphMol mol;
            OEChem::OESmilesToMol(mol, "CCO");
            mol.SetTitle("ethanol");
            EXPECT_TRUE(writer.append(mol)) << name;
        }
        // Read with the format set explicitly, so a SMILES file would not parse.
        // Opening ".mmcif" directly makes OEChem warn about the extension.
        OEChem::oemolistream ifs;
        {
            OESystem::OEScopedErrorLevelOverride quiet(OESystem::OEErrorLevel::Error);
            ASSERT_TRUE(ifs.open(path)) << name;
        }
        ifs.SetFormat(OEChem::OEFormat::MMCIF);
        OEChem::OEGraphMol back;
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back)) << name;
        EXPECT_EQ(std::string(back.GetTitle()), "ethanol") << name;
        EXPECT_EQ(back.NumAtoms(), 3u) << name;
    }
}

}  // namespace test
}  // namespace oeio
