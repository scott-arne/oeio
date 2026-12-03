#pragma once

/// \file serialize.h
/// \brief In-memory single-molecule serialization to/from bytes and strings.
///
/// Thin wrappers over OpenEye's OEReadMolFromString / OEWriteMolToString for
/// OEChem-native formats. "bytes" is a std::string holding binary data (e.g.
/// OEB). These read/write exactly one record; multi-record buffers are out of
/// scope (see the streaming capability). CUBE/FCHK are not OEChem string
/// formats and raise FormatError.
///
/// The string-format overloads send the tokens "cif" and "mmcif" (see
/// is_mmcif_token) to oeio's own mmCIF reader and writer, the converter the
/// ".cif"/".mmcif" file handler uses; the OEFormat-code overloads always use
/// OEChem, so OEChem::OEFormat::MMCIF still reaches OEChem's mmCIF support.
/// The mmCIF route writes one data block named after the title, ignores the
/// write flavor (with a warning), and reads model 0 of the first block with
/// `_atom_site` (the read flavor is an OEIFlavor::MMCIF mask). A document
/// without `_atom_site` is small-molecule CIF and goes to OEChem's CIF reader.

#include <string>

#include <oechem.h>

namespace oeio {

/// \brief Resolve a format token ("sdf", ".oeb", "smi") to an OEFormat code.
/// \param fmt Extension/format token, with or without a leading dot.
/// \returns The OEChem::OEFormat code.
/// \raises FormatError if the token is not a recognized OEChem format.
unsigned resolve_format(const std::string& fmt);

/// \brief Whether a format token selects oeio's mmCIF adapter.
/// \param fmt "cif" or "mmcif" in any case, with an optional leading dot.
bool is_mmcif_token(const std::string& fmt);

/// \brief Serialize a molecule to a text string in the given format.
/// \param mol The molecule (single- or multi-conformer; dispatch is internal).
/// \param fmt An OEFormat code.
/// \param flavor Output flavor; 0 uses the per-format default.
/// \returns The serialized text.
/// \raises FormatError if the format is not writeable.
std::string mol_to_string(const OEChem::OEMolBase& mol, unsigned fmt,
                          unsigned flavor = 0);

/// \brief String-format overload of mol_to_string.
/// \raises FormatError for an mmCIF token when the molecule cannot be written
/// as mmCIF (a value CIF cannot represent).
std::string mol_to_string(const OEChem::OEMolBase& mol, const std::string& fmt,
                          unsigned flavor = 0);

/// \brief Parse a molecule from a text string in the given format.
/// \param mol The molecule to populate (any OEMolBase subclass).
/// \param data The text to parse (first record only).
/// \param fmt An OEFormat code.
/// \param flavor Input flavor; 0 uses the per-format default.
/// \returns true if a molecule was read, false otherwise.
/// \raises FormatError if the format is not readable.
bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     unsigned fmt, unsigned flavor = 0);

/// \brief String-format overload of mol_from_string.
///
/// For an mmCIF token, text that cannot be read (a CIF syntax error, a block
/// that cannot be converted, or a model with no atom outside alternate
/// locations) returns false with a warning, as OEChem's readers do.
bool mol_from_string(OEChem::OEMolBase& mol, const std::string& data,
                     const std::string& fmt, unsigned flavor = 0);

/// \brief Serialize a molecule to binary bytes (default OEB).
/// \param mol The molecule (single- or multi-conformer; dispatch is internal).
/// \param fmt An OEFormat code (defaults to OEB).
/// \param flavor Output flavor; 0 uses the per-format default.
/// \param gzip Whether to gzip-compress the output.
/// \returns The serialized bytes as a std::string.
/// \raises FormatError if the format is not writeable.
std::string mol_to_bytes(const OEChem::OEMolBase& mol,
                         unsigned fmt = OEChem::OEFormat::OEB,
                         unsigned flavor = 0, bool gzip = false);

/// \brief String-format overload of mol_to_bytes.
/// \raises FormatError for an mmCIF token, as mol_to_string does.
std::string mol_to_bytes(const OEChem::OEMolBase& mol, const std::string& fmt,
                         unsigned flavor = 0, bool gzip = false);

/// \brief Parse a molecule from binary bytes (default OEB).
/// \returns true if a molecule was read, false otherwise.
/// \raises FormatError if the format is not readable.
bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    unsigned fmt = OEChem::OEFormat::OEB,
                    unsigned flavor = 0, bool gzip = false);

/// \brief String-format overload of mol_from_bytes.
///
/// For an mmCIF token, gzip input is decompressed with every member's CRC-32
/// and length checked, so truncated or corrupt data returns false (with a
/// warning) rather than a shorter record.
bool mol_from_bytes(OEChem::OEMolBase& mol, const std::string& data,
                    const std::string& fmt, unsigned flavor = 0,
                    bool gzip = false);

}  // namespace oeio
