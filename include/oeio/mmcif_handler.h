#pragma once

/// \file mmcif_handler.h
/// \brief Built-in mmCIF format handler: oeio's native reader and writer for
/// ".cif" and ".mmcif", delegating to OEChem where the native path does not
/// apply.

#include <any>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <set>
#include <string>

#include <oechem.h>
#include <oeplatform.h>

#include "oeio/format_handler.h"
#include "oeio/oechem_config.h"
#include "oeio/read_status.h"
#include "oeio/structure/mmcif_write.h"

namespace oeio {

namespace structure {
class MmcifDocument;
struct Structure;
}  // namespace structure

namespace builtin {

/// \brief MolSource for mmCIF files.
///
/// Records are (data block, model) pairs: a multi-model block yields one
/// molecule per model, and only the first model carries the header (title,
/// PDB data pairs and the OEChem MMCIF block), as OEChem's PDB reader does.
/// A block that cannot be converted ends next(), with a warning naming it;
/// try_next() reports it as a record error and continues at the next block.
///
/// An explicit ReaderConfig::format hands the file to OEChem unchanged, and
/// a document with no `_atom_site` item (small-molecule CIF) is read by
/// OEChem as OEFormat::CIF.
class MmcifMolSource : public MolSource {
public:
    /// \param path File to read; ".gz" is decompressed.
    /// \param cfg Reader configuration. ReaderConfig::iflavor applies when
    /// ReaderConfig::iflavor_format is 0 or OEFormat::MMCIF.
    /// \throws FileError when the file cannot be opened.
    /// \throws FormatError on a CIF syntax error.
    MmcifMolSource(const std::string& path, const oechem::ReaderConfig& cfg);
    ~MmcifMolSource() override;

    bool next(OEChem::OEGraphMol& mol) override;
    /// \returns false, with a warning naming the block, at a block that
    /// cannot be converted, and false on every later call.
    bool next(OEChem::OEMolBase& mol) override;
    bool can_resynchronize() const override;
    std::optional<std::uint64_t> position() override;
    ReadResult try_next(OEChem::OEMolBase& mol) override;

private:
    /// One native record, or the error of the block that failed to convert.
    ReadResult read_record(OEChem::OEMolBase& mol);
    /// Reports, once, blocks without atoms and models left empty by the
    /// alternate-location filter.
    void warn_skipped();

    std::string path_;
    std::unique_ptr<MolSource> delegate_;
    std::unique_ptr<structure::MmcifDocument> doc_;
    std::unique_ptr<structure::Structure> block_;  // block being read, if any
    std::size_t next_block_ = 0;
    std::size_t next_model_ = 0;
    unsigned int iflavor_ = 0;
    std::size_t empty_models_ = 0;
    bool skipped_warned_ = false;
    bool next_failed_ = false;  // next() hit a bad block; it stays at end
};

/// \brief MolSink that writes one mmCIF data block per molecule.
///
/// Block names come from molecule titles, made CIF-safe and unique. A
/// multi-conformer molecule becomes one block with a model per conformer.
/// An explicit WriterConfig::format hands writing to OEChem.
class MmcifMolSink : public MolSink {
public:
    /// \param path File to write; a ".gz" suffix gzips the output.
    /// \param cfg Writer configuration.
    /// \throws FileError when the file cannot be opened.
    MmcifMolSink(const std::string& path, const oechem::WriterConfig& cfg);
    ~MmcifMolSink() override;

    /// \returns false, with a warning and nothing written, when the molecule
    /// holds a value mmCIF cannot represent. Returns false, with one warning
    /// naming the file, once the file cannot be written, and on every later
    /// call, so no block follows a partly written one.
    bool write(const OEChem::OEMolBase& mol) override;
    /// Warns, naming the file, when the final flush fails; close() cannot
    /// report it otherwise.
    void close() override;

private:
    /// Enters the failed state, warning once.
    void fail_output();

    std::string path_;
    std::unique_ptr<MolSink> delegate_;
    std::unique_ptr<OEPlatform::oeofstream> file_;
    std::unique_ptr<OEPlatform::oeogzstream> gz_;
    OEPlatform::oeostream* out_ = nullptr;  // gz_ or file_; null once closed
    structure::BlockNames used_names_;
    bool output_failed_ = false;
};

/// \brief FormatHandler for mmCIF (".cif", ".mmcif" and their ".gz" forms).
class MmcifHandler : public FormatHandler {
public:
    FormatInfo info() const override;
    std::unique_ptr<MolSource> make_reader(const std::string& path,
                                           const std::any& config) const override;
    std::unique_ptr<MolSink> make_writer(const std::string& path,
                                         const std::any& config) const override;
};

}  // namespace builtin
}  // namespace oeio
