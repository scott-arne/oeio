/// \file serialize.cpp
/// \brief Implementation of in-memory molecule serialization.

#include "oeio/serialize.h"

#include <oeplatform.h>
#include <oesystem.h>

#include <algorithm>
#include <cctype>
#include <optional>
#include <sstream>
#include <vector>

#include "oeio/exceptions.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"
#include "oeio/structure/structure.h"
#include "structure/gunzip.h"

namespace oeio {

namespace detail {
// Defined in oechem_handler.cpp, which documents it. OEChemMolSink::write uses
// it too, so files and byte payloads carry the same data.
const OEChem::OEMCMolBase* mcmol_for_write(const OEChem::OEMolBase& mol,
                                           std::optional<OEChem::OEMol>& retitled);
}  // namespace detail

namespace {

/// Resolve flavor 0 to the per-format default write flavor.
unsigned out_flavor(unsigned fmt, unsigned flavor) {
    return flavor != 0 ? flavor : OEChem::OEGetDefaultOFlavor(fmt);
}

/// Resolve flavor 0 to the per-format default read flavor.
unsigned in_flavor(unsigned fmt, unsigned flavor) {
    return flavor != 0 ? flavor : OEChem::OEGetDefaultIFlavor(fmt);
}

/// Write dispatch shared with OEChemMolSink::write through
/// detail::mcmol_for_write: an OEMCMolBase with conformers (single or multiple)
/// goes through the OEMCMolBase overload, so conformer-level SD data and the
/// title survive, with the molecule title winning for a single conformer.
/// Everything else, queries included, goes through the OEMolBase overload;
/// OEWriteMolToString has no OEQMolBase overload.
/// NOTE: the installed OpenEye 2025.2.3 flavor overload REQUIRES the gzip arg
/// (OEWriteMolToString(fmt, flavor, gzip, mol)); there is no (fmt, flavor, mol)
/// overload — so gzip is threaded through from the start (text callers pass
/// false).
std::string write_dispatch(const OEChem::OEMolBase& mol, unsigned fmt,
                           unsigned flavor, bool gzip) {
    const unsigned fl = out_flavor(fmt, flavor);
    std::optional<OEChem::OEMol> retitled;
    if (const auto* mc = detail::mcmol_for_write(mol, retitled)) {
        return OEChem::OEWriteMolToString(fmt, fl, gzip, *mc);
    }
    return OEChem::OEWriteMolToString(fmt, fl, gzip, mol);
}

/// Guarded read dispatch mirroring OEChemMolSource::next(OEMolBase&).
bool read_dispatch(OEChem::OEMolBase& mol, const std::string& data,
                   unsigned fmt, unsigned flavor, bool gzip) {
    const unsigned fl = in_flavor(fmt, flavor);
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
        return OEChem::OEReadMolFromString(*mc, fmt, fl, gzip, data);
    }
    return OEChem::OEReadMolFromString(mol, fmt, fl, gzip, data);
}

// The mmCIF route mirrors MmcifMolSink::write and MmcifMolSource
// (src/mmcif_handler.cpp), so a string and a one-record file carry the same
// data.

std::string mmcif_write(const OEChem::OEMolBase& mol, unsigned flavor, bool gzip) {
    if (flavor != 0) {
        OESystem::OEThrow.Warning("oeio: flavor is ignored when writing mmCIF");
    }
    structure::Structure s = structure::from_oemol(mol);
    structure::BlockNames used;
    s.block_name = structure::make_block_name(mol.GetTitle(), used);
    std::ostringstream block;
    structure::write_mmcif_block(s, block);
    if (!gzip) return block.str();
    OEPlatform::oeosstream raw;
    {
        OEPlatform::oeogzstream gz(&raw, false);
        gz.write(block.str());
        // close() pushes the remaining deflate data and the trailer into raw.
        gz.close();
    }
    return raw.str();
}

bool mmcif_read(OEChem::OEMolBase& mol, const std::string& data, unsigned flavor,
                bool gzip, const char* source) {
    try {
        // Not oeigzstream: it reads truncated gzip as a clean, shorter text.
        structure::MmcifDocument doc(gzip ? structure::gunzip(data, source) : data, source);
        if (doc.kind() == structure::DocumentKind::SMALL_MOLECULE) {
            // The gzip data has passed gunzip's checks, so OEChem's own
            // decompression sees an intact stream.
            return read_dispatch(mol, data, OEChem::OEFormat::CIF, flavor, gzip);
        }
        structure::to_oemol(doc.read_block(0), 0, mol, flavor);
    } catch (const Error& e) {
        mol.Clear();
        OESystem::OEThrow.Warning("%s; no molecule read", e.what());
        return false;
    }
    // A model whose atoms all sit at alternate locations other than ' ', 'A'
    // or '1' converts to nothing; the file reader skips it, and with one
    // record to return there is nothing to read.
    if (mol.NumAtoms() == 0) {
        OESystem::OEThrow.Warning(
            "oeio: mmCIF model 1 in %s has no atom outside alternate locations; no "
            "molecule read",
            source);
        return false;
    }
    return true;
}

}  // namespace

bool is_mmcif_token(const std::string& fmt) {
    std::string t = fmt;
    if (!t.empty() && t.front() == '.') t.erase(0, 1);
    std::transform(t.begin(), t.end(), t.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return t == "cif" || t == "mmcif";
}

unsigned resolve_format(const std::string& fmt) {
    std::string ext = fmt;
    if (!ext.empty() && ext.front() == '.') ext.erase(0, 1);
    const unsigned code = OEChem::OEGetFileType(ext.c_str());
    if (code == OEChem::OEFormat::UNDEFINED) {
        throw FormatError("oeio: unknown or unsupported format '" + fmt +
                          "' (not an OEChem string/bytes format)");
    }
    return code;
}

std::string mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                          unsigned flavor) {
    if (!OEChem::OEIsWriteable(fmt)) {
        throw FormatError("oeio: format is not writeable as a string");
    }
    return write_dispatch(mol, fmt, flavor, /*gzip=*/false);
}

std::string mol_to_string(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor) {
    if (is_mmcif_token(fmt)) return mmcif_write(mol, flavor, /*gzip=*/false);
    return mol_to_string(mol, resolve_format(fmt), flavor);
}

bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     unsigned fmt, unsigned flavor) {
    if (!OEChem::OEIsReadable(fmt)) {
        throw FormatError("oeio: format is not readable from a string");
    }
    return read_dispatch(mol, data, fmt, flavor, /*gzip=*/false);
}

bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     const std::string& fmt, unsigned flavor) {
    if (is_mmcif_token(fmt)) return mmcif_read(mol, data, flavor, /*gzip=*/false, "<string>");
    return mol_from_string(mol, data, resolve_format(fmt), flavor);
}

std::string mol_to_bytes(const OEChem::OEMolBase& mol, unsigned fmt,
                         unsigned flavor, bool gzip) {
    if (!OEChem::OEIsWriteable(fmt)) {
        throw FormatError("oeio: format is not writeable as bytes");
    }
    return write_dispatch(mol, fmt, flavor, gzip);
}

std::string mol_to_bytes(const OEChem::OEMolBase& mol, const std::string& fmt,
                         unsigned flavor, bool gzip) {
    if (is_mmcif_token(fmt)) return mmcif_write(mol, flavor, gzip);
    return mol_to_bytes(mol, resolve_format(fmt), flavor, gzip);
}

bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    unsigned fmt, unsigned flavor, bool gzip) {
    if (!OEChem::OEIsReadable(fmt)) {
        throw FormatError("oeio: format is not readable from bytes");
    }
    return read_dispatch(mol, data, fmt, flavor, gzip);
}

bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    const std::string& fmt, unsigned flavor, bool gzip) {
    if (is_mmcif_token(fmt)) return mmcif_read(mol, data, flavor, gzip, "<bytes>");
    return mol_from_bytes(mol, data, resolve_format(fmt), flavor, gzip);
}

}  // namespace oeio
