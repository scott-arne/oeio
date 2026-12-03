#include <gtest/gtest.h>

#include "oeio/mmcif_handler.h"
#include "oeio/oeio.h"
#include "oeio/structure/mmcif.h"
#include "support/fixtures.h"

#include <oechem.h>
#include <oeplatform.h>
#include <oesystem.h>

#include <sys/resource.h>
#include <unistd.h>

#include <cerrno>
#include <csignal>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

namespace oeio {
void oeio_force_link_mmcif_handler();

namespace test {

namespace {

using oeio::structure::read_text_file;

/// Caps the size of files this process writes, so a write past the cap
/// fails with EFBIG the way a full disk fails with ENOSPC.
///
/// RLIMIT_FSIZE is per process and ignores pipes and terminals, so test
/// output is unaffected; SIGXFSZ is ignored so the write fails instead of
/// killing the process. Both are restored on destruction.
///
/// A sandbox or hard limit can refuse either change. Without the cap the
/// writes succeed and the test would fail for the wrong reason, so callers
/// check error() and skip instead.
class FileSizeLimit {
public:
    explicit FileSizeLimit(rlim_t bytes) {
        if (getrlimit(RLIMIT_FSIZE, &saved_) != 0) {
            error_ = std::string("getrlimit(RLIMIT_FSIZE) failed: ") + std::strerror(errno);
            return;
        }
        saved_handler_ = std::signal(SIGXFSZ, SIG_IGN);
        if (saved_handler_ == SIG_ERR) {
            error_ = std::string("signal(SIGXFSZ, SIG_IGN) failed: ") + std::strerror(errno);
            return;
        }
        rlimit capped = saved_;
        capped.rlim_cur = bytes;
        if (setrlimit(RLIMIT_FSIZE, &capped) != 0) {
            error_ = std::string("setrlimit(RLIMIT_FSIZE) failed: ") + std::strerror(errno);
            std::signal(SIGXFSZ, saved_handler_);
            saved_handler_ = SIG_ERR;
            return;
        }
        capped_ = true;
    }
    ~FileSizeLimit() {
        if (capped_) setrlimit(RLIMIT_FSIZE, &saved_);
        if (saved_handler_ != SIG_ERR) std::signal(SIGXFSZ, saved_handler_);
    }
    FileSizeLimit(const FileSizeLimit&) = delete;
    FileSizeLimit& operator=(const FileSizeLimit&) = delete;

    /// Empty when the cap is in place; otherwise why it is not.
    const std::string& error() const { return error_; }

private:
    rlimit saved_{};
    void (*saved_handler_)(int) = SIG_ERR;
    bool capped_ = false;
    std::string error_;
};

}  // namespace

class MmcifHandlerTest : public ::testing::Test {
protected:
    void SetUp() override {
        oeio::oeio_force_link_mmcif_handler();
        tmpdir_ = std::filesystem::temp_directory_path() /
                  ("oeio_mmcif_test_" + std::to_string(getpid()));
        std::filesystem::create_directories(tmpdir_);
    }

    void TearDown() override { std::filesystem::remove_all(tmpdir_); }

    static void write_text(const std::filesystem::path& path, const std::string& text) {
        std::ofstream out(path, std::ios::binary);
        out << text;
    }

    static std::string good_block_text() { return std::string("data_good\n") + MINIMAL_ATOMS; }

    /// A small-molecule CIF (no `_atom_site.` items, so no mmCIF block).
    ///
    /// Written by hand: OEChem's CIF writer refuses a molecule built from
    /// SMILES ("Unable to write ... to a Crystallographic Information File").
    static void write_small_molecule_cif(const std::filesystem::path& path) {
        write_text(path, R"(data_nacl
_cell_length_a 5.64
_cell_length_b 5.64
_cell_length_c 5.64
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0.0 0.0 0.0
Cl1 Cl 0.5 0.5 0.5
)");
    }

    std::filesystem::path tmpdir_;
};

TEST_F(MmcifHandlerTest, CifAndMmcifRouteToNewHandler) {
    for (const char* ext : {"x.cif", "x.mmcif", "x.cif.gz", "X.MMCIF.GZ"})
        EXPECT_EQ(oeio::FormatRegistry::instance().lookup(ext)->info().name, "mmCIF") << ext;
}

TEST_F(MmcifHandlerTest, ReadsSchrodingerFileThroughRegistry) {
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("schrodinger_style.cif"))) {
        ++n;
        EXPECT_TRUE(OEChem::OEHasPDBData(mol, "SEQRES"));
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, MultiModelYieldsOneRecordPerModel) {
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("1l2y.cif.gz"))) { (void)mol; ++n; }
    EXPECT_EQ(n, 38u);
}

TEST_F(MmcifHandlerTest, ReadsIntoDefaultTypeAndGraphMol) {
    const std::string path = oeio::test::fixture_path("1crn.cif.gz");
    // The default range yields OEMol, which next(OEMolBase&) fills.
    std::vector<unsigned> default_atoms;
    for (auto& mol : oeio::read(path)) {
        EXPECT_EQ(mol.NumConfs(), 1u);
        EXPECT_TRUE(OEChem::OEHasPDBData(mol));
        default_atoms.push_back(mol.NumAtoms());
    }
    std::vector<unsigned> graph_atoms;
    for (auto& mol : oeio::read(path).as<OEChem::OEGraphMol>()) {
        EXPECT_TRUE(OEChem::OEHasPDBData(mol));
        graph_atoms.push_back(mol.NumAtoms());
    }
    ASSERT_EQ(default_atoms.size(), 1u);
    EXPECT_EQ(default_atoms, graph_atoms);
    EXPECT_EQ(default_atoms[0], 327u);
}

TEST_F(MmcifHandlerTest, SmallMoleculeCifDelegatesToOEChem) {
    // write a small-molecule CIF, read it back through oeio
    const auto path = tmpdir_ / "nacl.cif";
    write_small_molecule_cif(path);
    std::size_t n = 0;
    for (auto& mol : oeio::read(path.string())) { EXPECT_GT(mol.NumAtoms(), 0u); ++n; }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, ExplicitFormatUsesOEChem) {
    oeio::oechem::ReaderConfig cfg; cfg.format = OEChem::OEFormat::MMCIF;
    auto src = oeio::FormatRegistry::instance().lookup("x.cif")->make_reader(
        oeio::test::fixture_path("1crn.cif.gz"), cfg);
    OEChem::OEGraphMol mol; ASSERT_TRUE(src->next(mol));
    EXPECT_FALSE(OEChem::OEHasPDBData(mol));  // OEChem's own reader attaches no PDB pairs
}

TEST_F(MmcifHandlerTest, ExplicitFormatOnMmcifExtensionIsQuiet) {
    // ".mmcif" is not in OEChem's table; the delegated open must not warn
    // about the extension it is about to override.
    const auto copy = tmpdir_ / "crambin.mmcif.gz";
    std::filesystem::copy_file(oeio::test::fixture_path("1crn.cif.gz"), copy);
    oeio::oechem::ReaderConfig cfg; cfg.format = OEChem::OEFormat::MMCIF;
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : oeio::read(copy.string(), std::any{cfg})) { EXPECT_GT(mol.NumAtoms(), 0u); ++n; }
    EXPECT_EQ(n, 1u);
    EXPECT_EQ(warnings.str(), "");
}

TEST_F(MmcifHandlerTest, BadBlockResynchronizes) {
    const auto path = tmpdir_ / "two.cif";
    write_text(path, "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" + good_block_text());
    auto src = oeio::FormatRegistry::instance().lookup(path.string())->make_reader(path.string(), {});
    EXPECT_TRUE(src->can_resynchronize());
    EXPECT_FALSE(src->position().has_value());
    OEChem::OEGraphMol mol;
    auto r1 = src->try_next(mol);
    EXPECT_EQ(r1.status, oeio::ReadStatus::RecordError);
    EXPECT_TRUE(r1.resynchronized);
    EXPECT_EQ(src->try_next(mol).status, oeio::ReadStatus::Ok);
    EXPECT_EQ(src->try_next(mol).status, oeio::ReadStatus::EndOfStream);
}

TEST_F(MmcifHandlerTest, BooleanNextStopsAtBadBlockWithWarning) {
    // Spec 5.6: next() returns false at a failing block, as other oeio
    // readers do; only try_next() resynchronizes past it.
    const auto path = tmpdir_ / "three.cif";
    write_text(path, good_block_text() + "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" +
                         "data_after\n" + MINIMAL_ATOMS);
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : oeio::read(path.string())) { EXPECT_EQ(mol.NumAtoms(), 3u); ++n; }
    EXPECT_EQ(n, 1u);
    EXPECT_NE(warnings.str().find("bad"), std::string::npos) << warnings.str();
}

TEST_F(MmcifHandlerTest, BooleanNextStaysFalseAfterBadBlock) {
    const auto path = tmpdir_ / "two.cif";
    write_text(path, "data_bad\nloop_\n_atom_site.id\n_atom_site.label_atom_id\n1 N\n" + good_block_text());
    CapturedWarnings warnings;
    auto src = oeio::FormatRegistry::instance().lookup(path.string())->make_reader(path.string(), {});
    OEChem::OEGraphMol mol;
    EXPECT_FALSE(src->next(mol));
    EXPECT_EQ(mol.NumAtoms(), 0u);
    // A stream that has reported its end does not resume at the next block.
    EXPECT_FALSE(src->next(mol));
    EXPECT_EQ(count_of(warnings.str(), "bad"), 1u) << warnings.str();
}

TEST_F(MmcifHandlerTest, AltLocOnlyModelIsSkippedAndCountedOnce) {
    // Every atom of block "alt" has alt loc B, so without the ALTLOC flavor
    // it converts to an empty molecule; OEChem's PDB reader yields nothing.
    // The first " . " of each atom row is its label_alt_id.
    std::string alt = std::string("data_alt\n") + MINIMAL_ATOMS;
    for (std::size_t line = 0; line < alt.size(); line = alt.find('\n', line) + 1) {
        const std::size_t end = alt.find('\n', line);
        const std::size_t at = alt.find(" . ", line);
        if (at != std::string::npos && at < end) alt.replace(at, 3, " B ");
        if (end == std::string::npos) break;
    }
    const auto path = tmpdir_ / "alt.cif";
    write_text(path, "data_meta\n_entry.id META\n" + alt + good_block_text());
    CapturedWarnings warnings;
    std::size_t n = 0;
    {
        for (auto& mol : oeio::read(path.string())) { EXPECT_EQ(mol.NumAtoms(), 3u); ++n; }
    }
    EXPECT_EQ(n, 1u);
    const std::string text = warnings.str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find("meta"), std::string::npos) << text;
    EXPECT_NE(text.find("1 model"), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, ConfigWarningsAreIssuedOncePerReader) {
    oeio::oechem::ReaderConfig cfg;
    cfg.conf_test = oeio::oechem::CONF_TEST_OMEGA;
    cfg.iflavor_format = OEChem::OEFormat::PDB;
    cfg.iflavor = OEChem::OEIFlavor::PDB::DEFAULT;
    CapturedWarnings warnings;
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("1l2y.cif.gz"), std::any{cfg})) { (void)mol; ++n; }
    EXPECT_EQ(n, 38u);
    const std::string text = warnings.str();
    EXPECT_EQ(count_of(text, "conf_test"), 1u) << text;
    EXPECT_EQ(count_of(text, "iflavor_format"), 1u) << text;
}

TEST_F(MmcifHandlerTest, SyntaxErrorAtOpenIsFormatError) {
    const auto path = tmpdir_ / "syntax.cif";
    write_text(path, "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1\n");
    EXPECT_THROW(oeio::read(path.string()), oeio::FormatError);
}

namespace {

std::string read_bytes(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
}

/// ISIZE of the last gzip member: the uncompressed length mod 2^32,
/// little-endian in the final four bytes (RFC 1952).
std::uint32_t gzip_isize(const std::string& bytes) {
    std::uint32_t v = 0;
    for (int i = 1; i <= 4; ++i) v = (v << 8) | static_cast<unsigned char>(bytes[bytes.size() - i]);
    return v;
}

}  // namespace

TEST_F(MmcifHandlerTest, IntactGzipFixturesReadInFull) {
    for (const char* id : {"1aho", "1bna", "1crn", "1l2y", "2buk", "3htb"}) {
        const std::string path = oeio::test::fixture_path(std::string(id) + ".cif.gz");
        EXPECT_EQ(read_text_file(path).size(), gzip_isize(read_bytes(path))) << id;
        std::size_t n = 0;
        for (auto& mol : oeio::read(path)) { EXPECT_GT(mol.NumAtoms(), 0u) << id; ++n; }
        EXPECT_EQ(n, std::string(id) == "1l2y" ? 38u : 1u) << id;
    }
}

TEST_F(MmcifHandlerTest, TruncatedOrCorruptGzipIsFormatErrorAtOpen) {
    const std::string whole = read_bytes(oeio::test::fixture_path("1crn.cif.gz"));
    std::string bad_crc = whole;
    bad_crc[bad_crc.size() - 6] = static_cast<char>(bad_crc[bad_crc.size() - 6] ^ 0xff);
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"half", whole.substr(0, whole.size() / 2)},
        {"last_block", whole.substr(0, whole.size() - 100)},
        {"no_trailer", whole.substr(0, whole.size() - 8)},
        {"no_isize", whole.substr(0, whole.size() - 4)},
        {"bad_crc", bad_crc},
    };
    for (const auto& [name, bytes] : cases) {
        const std::string path = (tmpdir_ / (name + ".cif.gz")).string();
        write_text(path, bytes);
        try {
            oeio::read(path);
            ADD_FAILURE() << name << ": no exception";
        } catch (const oeio::FormatError& e) {
            const std::string what = e.what();
            EXPECT_NE(what.find("gzip"), std::string::npos) << name << ": " << what;
            EXPECT_NE(what.find(path), std::string::npos) << name << ": " << what;
        }
    }
}

TEST_F(MmcifHandlerTest, GzipCutAtBlockBoundaryIsFormatErrorAtOpen) {
    // One gzip member per block, cut just after the second member's header:
    // the surviving text is a complete, valid one-block document, so only
    // the gzip framing can tell that the second block is missing.
    std::string first, second;
    ASSERT_TRUE(OEPlatform::OECompress(first, good_block_text(), "gz"));
    ASSERT_TRUE(OEPlatform::OECompress(second, std::string("data_second\n") + MINIMAL_ATOMS, "gz"));
    ASSERT_EQ(first.substr(0, 2), "\x1f\x8b");

    const std::string whole = (tmpdir_ / "whole.cif.gz").string();
    write_text(whole, first + second);
    std::size_t n = 0;
    for (auto& mol : oeio::read(whole)) { (void)mol; ++n; }
    ASSERT_EQ(n, 2u);

    const std::string cut = (tmpdir_ / "cut.cif.gz").string();
    write_text(cut, first + second.substr(0, 10));
    {
        // Context, not a requirement: with the OpenEye release this was
        // written against, OEPlatform's own gzip stream reads the cut file as
        // the whole first block and reports no error, which is why oeio
        // checks the framing itself. A release that starts reporting the cut
        // changes this property, not the outcome below.
        OEPlatform::oeifstream file(cut.c_str());
        OEPlatform::oeigzstream gz(&file, false);
        std::string text(4096, '\0');
        text.resize(gz.read(text.data(), text.size()));
        RecordProperty("oeplatform_reads_cut_gzip_silently",
                       text == good_block_text() ? "true" : "false");
    }
    EXPECT_THROW(oeio::read(cut), oeio::FormatError);
}

TEST_F(MmcifHandlerTest, ExplicitFormatTruncatedGzipIsFormatErrorAtOpen) {
    // OEChem reads gzip through OEPlatform, which reads a truncated stream as
    // a clean, shorter text, so the delegated path checks the framing first.
    const std::string whole = read_bytes(oeio::test::fixture_path("1crn.cif.gz"));
    const std::string cut = (tmpdir_ / "cut.cif.gz").string();
    write_text(cut, whole.substr(0, whole.size() - 4));
    oeio::oechem::ReaderConfig cfg; cfg.format = OEChem::OEFormat::MMCIF;
    try {
        oeio::read(cut, std::any{cfg});
        ADD_FAILURE() << "no exception";
    } catch (const oeio::FormatError& e) {
        const std::string what = e.what();
        EXPECT_NE(what.find("gzip"), std::string::npos) << what;
        EXPECT_NE(what.find(cut), std::string::npos) << what;
    }
    // The intact file still reads through OEChem.
    std::size_t n = 0;
    for (auto& mol : oeio::read(oeio::test::fixture_path("1crn.cif.gz"), std::any{cfg})) {
        EXPECT_GT(mol.NumAtoms(), 0u);
        ++n;
    }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, GzSuffixWithoutGzipMagicIsFormatErrorAtOpen) {
    // A damaged magic number must not let a .gz file bypass the gzip checks,
    // on either the native or the explicit-format (OEChem) path.
    std::string bad_magic = read_bytes(oeio::test::fixture_path("1crn.cif.gz"));
    bad_magic[0] = static_cast<char>(bad_magic[0] ^ 0xff);
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"bad_magic", bad_magic},
        {"plain_text", good_block_text()},
    };
    oeio::oechem::ReaderConfig explicit_cfg; explicit_cfg.format = OEChem::OEFormat::MMCIF;
    for (const auto& [name, bytes] : cases) {
        const std::string path = (tmpdir_ / (name + ".cif.gz")).string();
        write_text(path, bytes);
        for (const bool explicit_format : {false, true}) {
            const std::string label = name + (explicit_format ? " (explicit)" : " (native)");
            try {
                if (explicit_format) oeio::read(path, std::any{explicit_cfg});
                else oeio::read(path);
                ADD_FAILURE() << label << ": no exception";
            } catch (const oeio::FormatError& e) {
                const std::string what = e.what();
                EXPECT_NE(what.find("gzip"), std::string::npos) << label << ": " << what;
                EXPECT_NE(what.find(path), std::string::npos) << label << ": " << what;
            }
        }
    }
}

TEST_F(MmcifHandlerTest, ReadTextGzHelperDecompresses) {
    const std::string path = oeio::test::fixture_path("1crn.cif.gz");
    const std::string text = read_text_gz(path);
    EXPECT_EQ(text.rfind("data_", 0), 0u) << text.substr(0, 16);
    EXPECT_EQ(text.size(), gzip_isize(read_bytes(path)));
}

TEST_F(MmcifHandlerTest, MultiMemberGzipReadsEveryMember) {
    // bgzip and `cat a.gz b.gz` both produce several gzip members in one file.
    const std::string one = read_bytes(oeio::test::fixture_path("1crn.cif.gz"));
    const std::string path = (tmpdir_ / "two_members.cif.gz").string();
    write_text(path, one + one);
    EXPECT_EQ(read_text_file(path).size(), 2u * gzip_isize(one));
    std::size_t n = 0;
    for (auto& mol : oeio::read(path)) { EXPECT_EQ(mol.NumAtoms(), 327u); ++n; }
    EXPECT_EQ(n, 2u);
}

TEST_F(MmcifHandlerTest, ZeroPaddingAfterGzipIsIgnored) {
    // Tape and block-device copies pad the file with zero bytes after the
    // last member; gzip itself accepts that.
    const std::string path = (tmpdir_ / "padded.cif.gz").string();
    write_text(path, read_bytes(oeio::test::fixture_path("1crn.cif.gz")) + std::string(512, '\0'));
    std::size_t n = 0;
    for (auto& mol : oeio::read(path)) { (void)mol; ++n; }
    EXPECT_EQ(n, 1u);
}

TEST_F(MmcifHandlerTest, WritesMmcifThatOEChemReads) {
    for (const char* name : {"out.cif", "out.mmcif", "out.mmcif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        { auto w = oeio::write(path); OEChem::OEGraphMol m; OEChem::OESmilesToMol(m, "CCO"); m.SetTitle("ethanol"); EXPECT_TRUE(w.append(m)); }
        OEChem::oemolistream ifs;
        { OESystem::OEScopedErrorLevelOverride quiet(OESystem::OEErrorLevel::Error); ASSERT_TRUE(ifs.open(path)); }
        ifs.SetFormat(OEChem::OEFormat::MMCIF);
        OEChem::OEGraphMol back; ASSERT_TRUE(OEChem::OEReadMolecule(ifs, back)) << name;
        EXPECT_EQ(back.NumAtoms(), 3u) << name;
        if (std::string(name).size() > 3 && std::string(name).substr(std::string(name).size() - 3) == ".gz") {
            std::ifstream raw(path, std::ios::binary);
            unsigned char magic[2] = {0, 0};
            raw.read(reinterpret_cast<char*>(magic), 2);
            EXPECT_TRUE(magic[0] == 0x1f && magic[1] == 0x8b) << name;
        }
    }
}

TEST_F(MmcifHandlerTest, ExplicitFormatWritesThroughOEChem) {
    const std::string path = (tmpdir_ / "out.mmcif").string();
    oeio::oechem::WriterConfig cfg; cfg.format = OEChem::OEFormat::MMCIF;
    {
        CapturedWarnings warnings;
        auto w = oeio::write(path, std::any{cfg});
        OEChem::OEGraphMol m; OEChem::OESmilesToMol(m, "CCO"); m.SetTitle("ethanol");
        EXPECT_TRUE(w.append(m));
        w.close();
        EXPECT_EQ(warnings.str(), "");
    }
    // oeio's own writer always emits _oeio_bond; OEChem's does not.
    const std::string text = read_text_file(path);
    EXPECT_NE(text.find("data_ethanol"), std::string::npos) << text;
    EXPECT_EQ(text.find("_oeio_bond"), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, MultiConformerMoleculeWritesOneModelPerConformer) {
    const std::string path = (tmpdir_ / "confs.cif").string();
    OEChem::OEMol mol;
    OEChem::OESmilesToMol(mol, "CCO");
    mol.SetTitle("ethanol");
    {
        float xyz[9] = {0, 0, 0, 1.5f, 0, 0, 2.0f, 1.4f, 0};
        mol.GetActive()->SetCoords(xyz);
        OEChem::OEConfBase* second = mol.NewConf(mol.GetActive());
        float moved[9] = {0, 0, 1, 1.5f, 0, 1, 2.0f, 1.4f, 1};
        second->SetCoords(moved);
    }
    ASSERT_EQ(mol.NumConfs(), 2u);
    {
        auto w = oeio::write(path);
        EXPECT_TRUE(w.append(mol));
    }
    const std::string text = read_text_file(path);
    EXPECT_EQ(count_of(text, "data_ethanol"), 1u) << text;  // one block, two models
    std::vector<double> z;
    for (auto& back : oeio::read(path)) {
        ASSERT_EQ(back.NumAtoms(), 3u);
        float c[3];
        OESystem::OEIter<OEChem::OEAtomBase> first = back.GetAtoms();
        back.GetCoords(static_cast<const OEChem::OEAtomBase*>(first), c);
        z.push_back(c[2]);
    }
    ASSERT_EQ(z.size(), 2u);
    EXPECT_NEAR(z[0], 0.0, 1e-3);
    EXPECT_NEAR(z[1], 1.0, 1e-3);
}

TEST_F(MmcifHandlerTest, FailedWriteFailsEveryLaterAppendAndWarnsOnce) {
    OEChem::OEMol crn;
    {
        auto range = oeio::read(oeio::test::fixture_path("1crn.cif.gz"));
        ASSERT_TRUE(range.read_into(crn));
    }
    OEChem::OEGraphMol after; OEChem::OESmilesToMol(after, "CCO"); after.SetTitle("after");
    const std::string path = (tmpdir_ / "full.cif").string();
    CapturedWarnings warnings;
    {
        // 1crn's block is several times this cap, but smaller than the
        // stream's buffer, so only a flush can reveal the failure.
        FileSizeLimit cap(4096);
        if (!cap.error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.error();
        auto w = oeio::write(path);
        EXPECT_FALSE(w.append(crn));
        EXPECT_FALSE(w.append(after));
        w.close();
    }
    const std::string text = warnings.str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
    const std::string written = read_text_file(path);
    EXPECT_LE(written.size(), 4096u);
    EXPECT_EQ(written.find("data_after"), std::string::npos);
}

TEST_F(MmcifHandlerTest, GzipFailureAtCloseIsReported) {
    OEChem::OEGraphMol mol; OEChem::OESmilesToMol(mol, "CCO"); mol.SetTitle("ethanol");
    const std::string path = (tmpdir_ / "full.cif.gz").string();
    CapturedWarnings warnings;
    {
        FileSizeLimit cap(16);
        if (!cap.error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.error();
        auto w = oeio::write(path);
        // The compressed bytes are still buffered when append returns; the
        // failure surfaces only when close pushes them and the trailer out.
        EXPECT_TRUE(w.append(mol));
        w.close();
    }
    const std::string text = warnings.str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, GzipFailureBeforeCloseIsReported) {
    OEChem::OEMol crn;
    {
        auto range = oeio::read(oeio::test::fixture_path("1crn.cif.gz"));
        ASSERT_TRUE(range.read_into(crn));
    }
    const std::string path = (tmpdir_ / "big.cif.gz").string();
    CapturedWarnings warnings;
    {
        // Enough compressed output to overflow the file stream's buffer, so
        // the failure happens inside an earlier flush, not the final one.
        FileSizeLimit cap(16);
        if (!cap.error().empty()) GTEST_SKIP() << "file size cap unavailable: " << cap.error();
        auto w = oeio::write(path);
        for (int i = 0; i < 40; ++i) w.append(crn);
        w.close();
    }
    const std::string text = warnings.str();
    EXPECT_EQ(count_of(text, "Warning"), 1u) << text;
    EXPECT_NE(text.find(path), std::string::npos) << text;
}

TEST_F(MmcifHandlerTest, SuccessfulCloseIsSilent) {
    for (const char* name : {"ok.cif", "ok.cif.gz"}) {
        const std::string path = (tmpdir_ / name).string();
        CapturedWarnings warnings;
        {
            auto w = oeio::write(path);
            OEChem::OEGraphMol m; OEChem::OESmilesToMol(m, "CCO"); m.SetTitle("ethanol");
            EXPECT_TRUE(w.append(m));
            w.close();
        }
        EXPECT_EQ(warnings.str(), "") << name;
        std::size_t n = 0;
        for (auto& mol : oeio::read(path)) { (void)mol; ++n; }
        EXPECT_EQ(n, 1u) << name;
    }
}

TEST_F(MmcifHandlerTest, UnrepresentableRecordWritesNothingAndKeepsEarlierBlocks) {
    const std::string path = (tmpdir_ / "partial.cif").string();
    {
        auto w = oeio::write(path);
        OEChem::OEGraphMol good; OEChem::OESmilesToMol(good, "CCO"); good.SetTitle("good");
        EXPECT_TRUE(w.append(good));
        OEChem::OEGraphMol bad; OEChem::OESmilesToMol(bad, "CC"); bad.SetTitle("bad");
        OEChem::OEAddPDBData(bad, "USER  ", "line one\n;line two");  // passthrough value CIF cannot hold
        CapturedWarnings warnings;
        EXPECT_FALSE(w.append(bad));
        EXPECT_NE(warnings.str().find("'bad' not written as mmCIF"), std::string::npos) << warnings.str();
    }
    const std::string text = read_text_file(path);
    EXPECT_NE(text.find("data_good"), std::string::npos);
    EXPECT_EQ(text.find("data_bad"), std::string::npos);
    std::size_t n = 0;
    for (auto& mol : oeio::read(path)) { (void)mol; ++n; }
    EXPECT_EQ(n, 1u);
}

}  // namespace test
}  // namespace oeio
