#pragma once

/// \file mmcif.h
/// \brief mmCIF document reading: CIF text -> format-neutral Structure.
///
/// No gemmi types appear here; the tokenizer is an implementation detail of
/// src/structure/mmcif_read.cpp.

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

#include "oeio/exceptions.h"
#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief A data block that parsed but cannot be converted (missing
/// coordinate columns, a bad number, duplicate items).
class BlockError : public oeio::Error {
public:
    using oeio::Error::Error;
};

enum class DocumentKind { MMCIF, SMALL_MOLECULE };

/// \brief Read a whole text file, decompressing gzip (detected by its magic
/// number) with every member's CRC-32 and length verified.
/// \throws FileError when the file cannot be opened.
/// \throws FormatError when gzip input is truncated or corrupt, or when a
/// path ending in ".gz" does not start with the gzip magic number.
std::string read_text_file(const std::string& path);

/// \brief A parsed CIF document. Construction parses with gemmi (check level 0).
class MmcifDocument {
public:
    /// \param text CIF text.
    /// \param source_name Name used in syntax-error messages.
    /// \throws FormatError on a CIF syntax error, with gemmi's line number.
    MmcifDocument(std::string text, const std::string& source_name);
    ~MmcifDocument();
    MmcifDocument(MmcifDocument&&) noexcept;
    MmcifDocument& operator=(MmcifDocument&&) noexcept;

    /// \brief MMCIF when any block has _atom_site.
    DocumentKind kind() const;
    /// \brief Number of coordinate-bearing blocks.
    std::size_t num_blocks() const;
    /// \brief Names of blocks without _atom_site.
    const std::vector<std::string>& skipped_blocks() const;
    std::string block_name(std::size_t i) const;
    /// \brief Convert coordinate block \p i.
    /// \throws BlockError when the block cannot be converted.
    Structure read_block(std::size_t i) const;
    /// \brief Every category of coordinate block \p i, unconverted: items as
    /// written, values unquoted with `?` and `.` kept, in file order. Lets
    /// tests compare a source and a written file value by value (spec 9.4.3).
    std::vector<RawCategory> raw_categories(std::size_t i) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

}  // namespace structure
}  // namespace oeio
