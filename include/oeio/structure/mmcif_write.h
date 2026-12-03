#pragma once

/// \file mmcif_write.h
/// \brief mmCIF writing: format-neutral Structure -> CIF text (spec 7.2).
///
/// The inverse of mmcif.h: owned section 6.1 carriers are rebuilt from the
/// model plus Structure::extra_items / extra_rows, patched categories are
/// updated in place, and every other category passes through verbatim.

#include <map>
#include <ostream>
#include <set>
#include <string>

#include "oeio/exceptions.h"
#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief Quote one value per CIF 1.1.
/// \param value The value to write; an empty value becomes `''`.
/// \param item Item name used in the error message.
/// \throws FormatError naming \p item when the value cannot be represented
/// (a line after the first starts with ';', where `\n`, `\r\n` and a lone
/// `\r` all end a line, or the value ends with `\r`).
std::string cif_quote(const std::string& value, const std::string& item);

/// \brief Write one data block.
///
/// The block is built in memory and copied to \p out only when complete, so
/// a FormatError leaves \p out untouched.
/// \param include_atoms false omits the coordinate categories _atom_site and
/// _atom_type; used for the OEChem MMCIF block (spec 5.5: every
/// non-coordinate category).
void write_mmcif_block(const Structure& s, std::ostream& out, bool include_atoms = true);

/// \brief The block names a writer has handed out (make_block_name).
///
/// CIF block codes are case-insensitive, so names are compared ignoring
/// case. A next-suffix counter per base name keeps a stream of repeated
/// titles linear.
class BlockNames {
public:
    /// \brief Frees \p name, a name make_block_name returned, for reuse
    /// (a record that was not written after all).
    void release(const std::string& name);

private:
    friend std::string make_block_name(const std::string& title, BlockNames& names);
    std::set<std::string> used_;            ///< lower-cased names
    std::map<std::string, int> next_suffix_;  ///< lower-cased base -> next suffix to try
};

/// \brief CIF-safe block name from a title, unique ignoring case.
///
/// Characters outside [A-Za-z0-9_-] become '_', empty becomes "molecule",
/// and a name already in \p names (ignoring case) gets "_2", "_3", ... The
/// base is shortened so the name fits CIF 1.1's 75 characters. The result is
/// added to \p names.
std::string make_block_name(const std::string& title, BlockNames& names);

}  // namespace structure
}  // namespace oeio
