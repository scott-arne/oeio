#pragma once

/// \file oechem_internal.h
/// \brief OEChem-backed sources and sinks for handlers that delegate to
/// OEChem for files the registry routes to them (not installed).

#include <memory>
#include <string>

#include "oeio/format_handler.h"
#include "oeio/oechem_config.h"

namespace oeio {
namespace builtin {

/// \brief An OEChem-backed source for a handler that delegates a path whose
/// extension the registry maps to it (MmcifHandler is the only caller).
///
/// With a non-zero ReaderConfig::format, OEChem's warning about an extension
/// outside its table is suppressed, since the explicit format replaces the
/// one OEChem would pick. OEChemHandler builds its own sources without this,
/// so its callers still see that warning.
/// \throws FormatError when OEChem cannot read the format.
/// \throws FileError when the file cannot be opened.
std::unique_ptr<MolSource> make_oechem_source(const std::string& path,
                                              const oechem::ReaderConfig& cfg);

/// \brief The sink counterpart of make_oechem_source.
/// \throws FormatError when OEChem cannot write the format.
/// \throws FileError when the file cannot be opened.
std::unique_ptr<MolSink> make_oechem_sink(const std::string& path,
                                          const oechem::WriterConfig& cfg);

}  // namespace builtin
}  // namespace oeio
