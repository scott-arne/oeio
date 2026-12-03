#pragma once
/// \file gz_suffix.h
/// \brief Case-insensitive ".gz" suffix test shared by the mmCIF handler and reader (not installed).

#include <cctype>
#include <string>

namespace oeio::detail {

inline bool has_gz_suffix(const std::string& path) {
    if (path.size() < 3) return false;
    std::string tail = path.substr(path.size() - 3);
    for (char& ch : tail) ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    return tail == ".gz";
}

}  // namespace oeio::detail
