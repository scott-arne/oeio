#pragma once

/// \file oechem_config.h
/// \brief Configuration structures for OEChem-based I/O.

namespace oeio {
namespace oechem {

/// Conformer tests for ReaderConfig::conf_test. They select how consecutive
/// records group into one multi-conformer molecule when reading into an OEMol,
/// matching oemolistream::SetConfTest with the named OEChem test. Reads into
/// an OEGraphMol ignore them.
constexpr unsigned int CONF_TEST_DEFAULT = 0;        ///< OEDefaultConfTest: every record is its own molecule.
constexpr unsigned int CONF_TEST_OMEGA = 1;          ///< OEOmegaConfTest
constexpr unsigned int CONF_TEST_ABSOLUTE = 2;       ///< OEAbsoluteConfTest
constexpr unsigned int CONF_TEST_ISOMERIC = 3;       ///< OEIsomericConfTest
constexpr unsigned int CONF_TEST_ABS_CANONICAL = 4;  ///< OEAbsCanonicalConfTest

/// \brief Configuration for OEChem-based molecule readers.
struct ReaderConfig {
    /// The file format constant (e.g., OEFormat::SDF). 0 means auto-detect.
    unsigned int format = 0;

    /// Input flavor format specifier.
    unsigned int iflavor_format = 0;

    /// Input flavor flags.
    unsigned int iflavor = 0;

    /// Number of threads to use for reading (0 means single-threaded).
    unsigned int num_threads = 0;

    /// Conformer test (one of the CONF_TEST_* constants).
    unsigned int conf_test = CONF_TEST_DEFAULT;
};

/// \brief Configuration for OEChem-based molecule writers.
struct WriterConfig {
    /// The file format constant (e.g., OEFormat::SDF). 0 means auto-detect.
    unsigned int format = 0;

    /// Output flavor format specifier.
    unsigned int oflavor_format = 0;

    /// Output flavor flags.
    unsigned int oflavor = 0;

    /// Number of threads to use for writing (0 means single-threaded).
    unsigned int num_threads = 0;
};

}  // namespace oechem
}  // namespace oeio
