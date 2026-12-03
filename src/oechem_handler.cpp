/// \file oechem_handler.cpp
/// \brief Built-in OEChem format handler for native OpenEye file formats.

#include "oeio/exceptions.h"
#include "oeio/format_handler.h"
#include "oeio/format_registry.h"
#include "oeio/oechem_config.h"
#include "oeio/read_status.h"
#include "oechem_internal.h"

#include <oechem.h>
#include <oesystem.h>

#include <algorithm>
#include <cstddef>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace oeio {

namespace detail {

/// Picks the OEMCMolBase record oeio writes for `mol`, or returns nullptr when
/// `mol` should be written through the overload for its own type.
///
/// An OEMCMolBase with conformers is written through the OEMCMolBase overload,
/// which writes each conformer as its own record carrying both the molecule's
/// and the conformer's data. This matters even for a single conformer: reading
/// an SDF record into an OEMol puts its SD tags on the conformer, and the
/// OEMolBase overload would drop them.
///
/// Each record takes the conformer's title. Readers give conformers their own
/// title, so a molecule-level SetTitle (e.g. from a transform) would not reach
/// the output. For a single conformer the molecule title wins: when it differs
/// from the conformer's, the conformer is retitled in a copy held in
/// `retitled`, leaving the caller's molecule untouched. Conformer titles fall
/// back to the molecule title when unset, so the copy happens only when the two
/// genuinely differ. A genuinely multi-conformer molecule keeps each
/// conformer's own title.
///
/// OEChemMolSink::write and the in-memory serializers (serialize.cpp) both use
/// this, so files and byte payloads carry the same data. The returned pointer
/// may point into `retitled`, which must outlive the write.
const OEChem::OEMCMolBase* mcmol_for_write(const OEChem::OEMolBase& mol,
                                           std::optional<OEChem::OEMol>& retitled) {
    const auto* mc = dynamic_cast<const OEChem::OEMCMolBase*>(&mol);
    if (mc == nullptr || mc->NumConfs() == 0) return nullptr;
    if (mc->NumConfs() == 1) {
        const std::string title = mc->GetTitle();
        if (title != mc->GetActive()->GetTitle()) {
            retitled.emplace(*mc);
            retitled->GetActive()->SetTitle(title);
            return &retitled->MCMol();
        }
    }
    return mc;
}

}  // namespace detail

namespace builtin {

namespace {

/// Every extension in OEChem's format table, each with a ".gz" variant.
///
/// OEGetFormatExtension returns a comma-separated list without dots
/// (e.g. "sdf,sd"). Deriving the list from OEChem means formats OEChem adds
/// open through oeio without an oeio change.
std::vector<std::string> oechem_extensions() {
    std::vector<std::string> exts;
    auto add = [&exts](const std::string& ext) {
        if (std::find(exts.begin(), exts.end(), ext) == exts.end()) {
            exts.push_back(ext);
        }
    };
    for (unsigned int fmt = 1; fmt < OEChem::OEFormat::MAXFORMAT; ++fmt) {
        const char* list = OEChem::OEGetFormatExtension(fmt);
        if (list == nullptr) continue;
        std::stringstream ss(list);
        std::string ext;
        while (std::getline(ss, ext, ',')) {
            // ".cif" (CIF and MMCIF in OEChem's table) belongs to
            // MmcifHandler, which hands these files back through
            // make_oechem_source/make_oechem_sink when OEChem should read them.
            if (ext.empty() || ext == "cif") continue;
            add("." + ext);
            add("." + ext + ".gz");
        }
    }
    return exts;
}

/// Opens `stream` on `path`, without OEChem's warning about an unknown
/// extension when `quiet` is set. Only MmcifHandler's delegation sets it: it
/// hands over ".mmcif", an extension OEChem's table lacks, together with the
/// explicit format that replaces the one OEChem would pick. A caller of
/// OEChemHandler itself still hears about an extension OEChem does not know.
/// The error level is thread-local, so other threads' messages are
/// unaffected.
template <typename Stream>
bool open_stream(Stream& stream, const std::string& path, bool quiet) {
    if (!quiet) return stream.open(path);
    OESystem::OEScopedErrorLevelOverride quieter(
        std::max(OESystem::OEThrow.GetLevel(), OESystem::OEErrorLevel::Error));
    return stream.open(path);
}

/// Reads one record using the OEReadMolecule overload that matches the
/// molecule's dynamic type.
///
/// OEReadMolecule's overloads resolve by static type, and the OEMolBase&
/// overload flattens conformers. Dispatching on the dynamic type is what lets an
/// OEMol (OEMCMolBase) assemble a multi-conformer record and an OEQMol
/// (OEQMolBase) read as a query.
bool read_dispatched(OEChem::oemolistream& ifs, OEChem::OEMolBase& mol) {
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
        return OEChem::OEReadMolecule(ifs, *mc);
    }
    if (auto* q = dynamic_cast<OEChem::OEQMolBase*>(&mol)) {
        return OEChem::OEReadMolecule(ifs, *q);
    }
    return OEChem::OEReadMolecule(ifs, mol);
}

}  // namespace

// ============================================================================
// OEChemMolSource — reads molecules via oemolistream
// ============================================================================

/// \brief MolSource implementation that reads molecules using OEChem's oemolistream.
class OEChemMolSource : public MolSource {
public:
    /// \brief Construct a reader from a file path.
    ///
    /// \param path The file path to read from.
    /// \param cfg Reader configuration.
    /// \param quiet_open Suppress OEChem's unknown-extension warning on open;
    /// see make_oechem_source.
    OEChemMolSource(const std::string& path, const oechem::ReaderConfig& cfg,
                    bool quiet_open) {
        // Check the format before opening: oemolistream falls back to SMILES
        // for a format it cannot read (e.g. ".inchikey") instead of failing.
        const unsigned int format = cfg.format;
        if (format != 0 ? !OEChem::OEIsReadable(format) : !OEChem::OEIsReadable(path)) {
            throw FormatError("oeio: OEChem cannot read the format of '" + path + "'");
        }
        if (!open_stream(ifs_, path, quiet_open)) {
            throw FileError("oeio: unable to open '" + path + "' for reading");
        }
        if (format != 0) {
            ifs_.SetFormat(format);
        }
        if (cfg.iflavor != 0) {
            unsigned int fmt = cfg.iflavor_format ? cfg.iflavor_format
                                                  : ifs_.GetFormat();
            ifs_.SetFlavor(fmt, cfg.iflavor);
        }
        switch (cfg.conf_test) {
            case oechem::CONF_TEST_DEFAULT:
                break;
            case oechem::CONF_TEST_OMEGA:
                ifs_.SetConfTest(OEChem::OEOmegaConfTest());
                break;
            case oechem::CONF_TEST_ABSOLUTE:
                ifs_.SetConfTest(OEChem::OEAbsoluteConfTest());
                break;
            case oechem::CONF_TEST_ISOMERIC:
                ifs_.SetConfTest(OEChem::OEIsomericConfTest());
                break;
            case oechem::CONF_TEST_ABS_CANONICAL:
                ifs_.SetConfTest(OEChem::OEAbsCanonicalConfTest());
                break;
            default:
                throw FormatError("oeio: unknown conf_test value " +
                                  std::to_string(cfg.conf_test));
        }
    }

    bool next(OEChem::OEGraphMol& mol) override {
        mol.Clear();
        return OEChem::OEReadMolecule(ifs_, mol);
    }

    bool next(OEChem::OEMolBase& mol) override {
        mol.Clear();
        return read_dispatched(ifs_, mol);
    }

    bool can_resynchronize() const override {
        // OEChem provides no skip-to-next-record primitive. Claiming resynchronized=true
        // would send callers into a retry loop on a stuck stream (the ReadResult contract
        // says resynchronized=true means positioned at the next boundary). A handler that
        // owns its tokenizer (e.g., oemaestro when implemented) can implement true recovery;
        // OEChemMolSource cannot. Return false to prevent infinite loops.
        return false;
    }

    std::optional<std::uint64_t> position() override {
        return static_cast<std::uint64_t>(ifs_.tell());
    }

    oeio::ReadResult try_next(OEChem::OEMolBase& mol) override {
        // Terminal state: once a non-EOF failure occurs, all subsequent calls return EndOfStream.
        if (failed_) {
            mol.Clear();
            return oeio::read_end();
        }

        mol.Clear();

        // Same dispatch as next(), and for the same reason. It matters more here:
        // oeviz classifies an imported record as a trajectory by NumConfs(), so
        // reading through the OEMolBase& overload would flatten a multi-conformer
        // record and silently reclassify it as a single static structure.
        const bool read = read_dispatched(ifs_, mol);
        if (read) {
            ++records_read_;
            return oeio::read_ok();
        }

        // This is the distinction the boolean API cannot make: the stream is only at
        // its end if oemolistream says so. Otherwise the record failed.
        //
        // IMPORTANT: Whether a malformed record surfaces as RecordError depends on the
        // underlying reader's strictness. OEChem's SDF reader is very lenient — it
        // returns true and creates a partial molecule even for invalid data (emitting
        // only a stderr warning). Binary formats like OEB are stricter. This eof()
        // check is correct for readers that DO fail; for lenient readers, RecordError
        // is simply unreachable for most corruption.
        if (ifs_.eof()) {
            mol.Clear();
            return oeio::read_end();
        }

        // Non-EOF failure without resynchronization support: transition to terminal state.
        // A failed read without resynchronization support ends the stream; subsequent
        // calls return EndOfStream to prevent retry loops.
        failed_ = true;

        mol.Clear();
        std::string message = "record " + std::to_string(records_read_ + 1) + " of this " +
                              std::string(OEChem::OEGetFormatString(ifs_.GetFormat())) +
                              " stream could not be parsed";
        return oeio::read_error(std::move(message), false);
    }

private:
    mutable OEChem::oemolistream ifs_;
    std::size_t records_read_ = 0;
    bool failed_ = false;  // Terminal state: true after first non-EOF failure
};

// ============================================================================
// OEChemMolSink — writes molecules via oemolostream
// ============================================================================

/// \brief MolSink implementation that writes molecules using OEChem's oemolostream.
class OEChemMolSink : public MolSink {
public:
    /// \brief Construct a writer from a file path.
    ///
    /// \param path The file path to write to.
    /// \param cfg Writer configuration.
    /// \param quiet_open Suppress OEChem's unknown-extension warning on open;
    /// see make_oechem_sink.
    OEChemMolSink(const std::string& path, const oechem::WriterConfig& cfg,
                  bool quiet_open) {
        // Check the format before opening, which creates the file:
        // oemolostream falls back to SMILES for a format it cannot write
        // (e.g. ".rdf") instead of failing.
        const unsigned int format = cfg.format;
        if (format != 0 ? !OEChem::OEIsWriteable(format) : !OEChem::OEIsWriteable(path)) {
            throw FormatError("oeio: OEChem cannot write the format of '" + path + "'");
        }
        if (!open_stream(ofs_, path, quiet_open)) {
            throw FileError("oeio: unable to open '" + path + "' for writing");
        }
        if (format != 0) {
            ofs_.SetFormat(format);
        }
        if (cfg.oflavor != 0) {
            unsigned int fmt = cfg.oflavor_format ? cfg.oflavor_format
                                                  : ofs_.GetFormat();
            ofs_.SetFlavor(fmt, cfg.oflavor);
        }
    }

    bool write(const OEChem::OEMolBase& mol) override {
        // OEWriteMolecule overloads resolve by static type, so dispatch on the
        // dynamic type. OEWriteConstMolecule preserves const-correctness (no
        // const_cast) and returns an OEWriteMolReturnCode, where Success is 0.
        std::optional<OEChem::OEMol> retitled;
        if (const auto* mc = detail::mcmol_for_write(mol, retitled)) {
            return succeeded(OEChem::OEWriteConstMolecule(ofs_, *mc));
        }
        if (auto* q = dynamic_cast<const OEChem::OEQMolBase*>(&mol)) {
            return succeeded(OEChem::OEWriteConstMolecule(ofs_, *q));
        }
        return succeeded(OEChem::OEWriteConstMolecule(ofs_, mol));
    }

    void close() override {
        ofs_.close();
    }

private:
    static bool succeeded(int code) {
        return code == OEChem::OEWriteMolReturnCode::Success;
    }

    OEChem::oemolostream ofs_;
};

// ============================================================================
// OEChemHandler — FormatHandler for OEChem native formats
// ============================================================================

/// \brief FormatHandler implementation for all OEChem-supported file formats.
class OEChemHandler : public FormatHandler {
public:
    FormatInfo info() const override {
        return {
            "OEChem",
            oechem_extensions(),
            "OpenEye OEChem native formats",
            true,   // supports_read
            true,   // supports_write
            false,  // supports_threaded_read  (oemolithread is separate)
            false   // supports_threaded_write (oemolothread is separate)
        };
    }

    std::unique_ptr<MolSource> make_reader(
        const std::string& path, const std::any& config) const override
    {
        oechem::ReaderConfig cfg;
        if (config.has_value()) {
            try {
                cfg = std::any_cast<oechem::ReaderConfig>(config);
            } catch (const std::bad_any_cast&) {
                OESystem::OEThrow.Warning(
                    "oeio: OEChem reader received unexpected config type; "
                    "using defaults");
            }
        }
        return std::make_unique<OEChemMolSource>(path, cfg, /*quiet_open=*/false);
    }

    std::unique_ptr<MolSink> make_writer(
        const std::string& path, const std::any& config) const override
    {
        oechem::WriterConfig cfg;
        if (config.has_value()) {
            try {
                cfg = std::any_cast<oechem::WriterConfig>(config);
            } catch (const std::bad_any_cast&) {
                OESystem::OEThrow.Warning(
                    "oeio: OEChem writer received unexpected config type; "
                    "using defaults");
            }
        }
        return std::make_unique<OEChemMolSink>(path, cfg, /*quiet_open=*/false);
    }
};

std::unique_ptr<MolSource> make_oechem_source(const std::string& path,
                                              const oechem::ReaderConfig& cfg) {
    return std::make_unique<OEChemMolSource>(path, cfg, /*quiet_open=*/cfg.format != 0);
}

std::unique_ptr<MolSink> make_oechem_sink(const std::string& path,
                                          const oechem::WriterConfig& cfg) {
    return std::make_unique<OEChemMolSink>(path, cfg, /*quiet_open=*/cfg.format != 0);
}

}  // namespace builtin

/// Force-link function to ensure OEChem handler gets registered
/// when linking statically.
void oeio_force_link_oechem_handler() {
    // This function exists solely to be referenced from tests
    // to prevent the linker from dropping oechem_handler.o
}

}  // namespace oeio

OEIO_REGISTER_FORMAT(oeio::builtin::OEChemHandler)
