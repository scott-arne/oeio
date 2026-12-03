#include <gtest/gtest.h>

#include "oeio/oeio.h"

#include <oechem.h>

#include <sstream>
#include <string>
#include <vector>

namespace oeio {
namespace test {

namespace {
std::vector<std::string> split_extensions(const char* list) {
    std::vector<std::string> out;
    std::stringstream ss(list ? list : "");
    std::string ext;
    while (std::getline(ss, ext, ',')) {
        if (!ext.empty()) out.push_back(ext);
    }
    return out;
}
}  // namespace

TEST(ExtensionMatchingTest, EveryOEChemExtensionResolvesToOEChem) {
    const auto& registry = FormatRegistry::instance();
    for (unsigned int fmt = 1; fmt < OEChem::OEFormat::MAXFORMAT; ++fmt) {
        for (const auto& ext : split_extensions(OEChem::OEGetFormatExtension(fmt))) {
            // ".cif" (OEChem's CIF and MMCIF) belongs to oeio's mmCIF
            // handler, which hands small-molecule CIF back to OEChem.
            const std::string expected = ext == "cif" ? "mmCIF" : "OEChem";
            for (const std::string path : {"x." + ext, "x." + ext + ".gz"}) {
                const auto* handler = registry.lookup(path);
                ASSERT_NE(handler, nullptr) << path;
                EXPECT_EQ(handler->info().name, expected) << path;
            }
        }
    }
}

TEST(ExtensionMatchingTest, LookupIsCaseInsensitive) {
    const auto& registry = FormatRegistry::instance();
    for (const std::string path : {"x.SDF", "x.Sdf.GZ", "DIR/X.OEB.GZ"}) {
        const auto* handler = registry.lookup(path);
        ASSERT_NE(handler, nullptr) << path;
        EXPECT_EQ(handler->info().name, "OEChem") << path;
    }
}

TEST(ExtensionMatchingTest, LookupExtIsCaseInsensitive) {
    EXPECT_NE(FormatRegistry::instance().lookup_ext(".SDF"), nullptr);
}

TEST(ExtensionMatchingTest, CubeAndFchkKeepTheirHandlers) {
    const auto& registry = FormatRegistry::instance();
    EXPECT_EQ(registry.lookup("x.cube")->info().name, "CUBE");
    EXPECT_EQ(registry.lookup("x.fchk")->info().name, "FCHK");
}

TEST(ExtensionMatchingTest, SimpleExtension) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup("test.sdf");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->info().name, "OEChem");
}

TEST(ExtensionMatchingTest, CompoundExtension) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup("test.sdf.gz");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->info().name, "OEChem");
}

TEST(ExtensionMatchingTest, PathWithDirectories) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup("/some/path/to/file.sdf");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->info().name, "OEChem");
}

TEST(ExtensionMatchingTest, LookupExtDirect) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup_ext(".sdf");
    EXPECT_NE(handler, nullptr);
}

TEST(ExtensionMatchingTest, LookupExtUnknown) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup_ext(".unknown");
    EXPECT_EQ(handler, nullptr);
}

TEST(ExtensionMatchingTest, OebGzExtension) {
    const auto& registry = FormatRegistry::instance();
    const auto* handler = registry.lookup("test.oeb.gz");
    ASSERT_NE(handler, nullptr);
    EXPECT_EQ(handler->info().name, "OEChem");
}

}  // namespace test
}  // namespace oeio
