#pragma once

/// \file cif_table.h
/// \brief Internal read-only view of one CIF category (loop or tag-value
/// pairs) with typed, null-aware accessors.

#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utility>

#include "gemmi/cif.hpp"
#include "oeio/structure/mmcif.h"

namespace oeio {
namespace structure {

/// \brief True for the CIF null markers `?` and `.`.
bool is_null(const std::string& raw);

// Raw values (Table::raw, RawCategory, extra_items) follow the public "Raw
// values" contract in oeio/structure/structure.h; these are its internal
// spellings.

/// \brief raw_from_text: the raw value of the string \p text.
std::string literal_raw(const std::string& text);

/// \brief text_from_raw: the string raw value \p raw stands for, empty for
/// a null marker.
std::string raw_literal(const std::string& raw);

/// \brief A category of a data block; a tag-value category is one row.
struct Table {
    std::string category;   ///< "_atom_site"
    std::size_t row_count = 0;
    /// Lower-cased item name -> (CIF item, column within a loop item).
    std::map<std::string, std::pair<const gemmi::cif::Item*, std::size_t>> columns;

    bool has(const std::string& item) const;
    std::size_t rows() const { return row_count; }
    /// Raw value: unquoted, a bare `?` or `.` kept as the null marker, and a
    /// quoted one as the string (literal_raw); nullopt for a missing column.
    std::optional<std::string> raw(std::size_t row, const std::string& item) const;
    /// The string a value stands for (raw_literal), or \p dflt for a missing
    /// column or a null value.
    std::string str(std::size_t row, const std::string& item, const std::string& dflt) const;
    /// \throws BlockError when the value is present but not a number.
    std::optional<double> num(std::size_t row, const std::string& item) const;
    /// \throws BlockError when the value is present but not an integer.
    std::optional<int> integer(std::size_t row, const std::string& item) const;
    /// Like num() and integer(), but nullopt for a value that is not a
    /// number, for items whose text the reader keeps when it does not parse.
    std::optional<double> num_if(std::size_t row, const std::string& item) const;
    std::optional<int> integer_if(std::size_t row, const std::string& item) const;

    /// \brief A resolved column, so a loop over many rows looks the item
    /// up once.
    struct Column {
        const gemmi::cif::Item* item = nullptr;  ///< null for a missing column
        std::size_t col = 0;                     ///< column within a loop item
        std::string name;                        ///< item name as asked, for messages
    };
    Column column(const std::string& item) const;
    /// The item-name accessors above, for a resolved column; each returns
    /// what its item-name form returns for Column::name.
    std::optional<std::string> raw(std::size_t row, const Column& c) const;
    std::string str(std::size_t row, const Column& c, const std::string& dflt) const;
    std::optional<double> num(std::size_t row, const Column& c) const;
    std::optional<int> integer(std::size_t row, const Column& c) const;
};

/// \brief Collect every item of \p category (without trailing '.'); the table
/// has no columns when the category is absent.
Table find_table(const gemmi::cif::Block& block, const std::string& category);

}  // namespace structure
}  // namespace oeio
