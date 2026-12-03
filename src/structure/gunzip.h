#pragma once

/// \file gunzip.h
/// \brief Internal gzip decoder shared by the mmCIF file reader and the
/// mmCIF string/bytes route (not installed).

#include <string>

namespace oeio {
namespace structure {

/// \brief Decompress every gzip member of \p bytes, verifying each member's
/// CRC-32 and length (zero padding after the last member is accepted).
/// \param bytes Gzip data.
/// \param path Name used in error messages.
/// \throws FormatError when the data is truncated or corrupt.
std::string gunzip(const std::string& bytes, const std::string& path);

}  // namespace structure
}  // namespace oeio
