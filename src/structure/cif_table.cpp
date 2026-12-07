#include "cif_table.h"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdlib>

#include "pdb_format.h"

namespace oeio {
namespace structure {

namespace {

const std::string& cell(const gemmi::cif::Item& item, std::size_t col, std::size_t row) {
    return item.type == gemmi::cif::ItemType::Loop ? item.loop.val(row, col) : item.pair[1];
}

/// The value of \p item in \p row as gemmi holds it (quoted or bare), or
/// null for a missing column or row.
const std::string* cell_of(const Table& t, std::size_t row, const std::string& item) {
    // Column names are lower case, as are nearly all callers' item names, so
    // an exact match spares lower()'s copy.
    auto it = t.columns.find(item);
    if (it == t.columns.end()) it = t.columns.find(lower(item));
    if (it == t.columns.end()) return nullptr;
    const gemmi::cif::Item& ci = *it->second.first;
    // A category split across a loop and a pair has columns of unequal length.
    const std::size_t column_rows =
        ci.type == gemmi::cif::ItemType::Loop ? ci.loop.length() : 1;
    if (row >= column_rows) return nullptr;
    return &cell(ci, it->second.second, row);
}

/// True when \p tag begins with \p prefix (lower case), comparing each of
/// the tag's characters through the transform lower() applies. Only the
/// tags of the requested category are copied, not every tag of the block.
bool starts_with_lower(const std::string& tag, const std::string& prefix) {
    if (tag.size() < prefix.size()) return false;
    for (std::size_t i = 0; i < prefix.size(); ++i) {
        if (static_cast<char>(std::tolower(static_cast<unsigned char>(tag[i]))) != prefix[i]) return false;
    }
    return true;
}

}  // namespace

bool is_null(const std::string& raw) { return raw_is_null(raw); }

std::string literal_raw(const std::string& text) { return raw_from_text(text); }

std::string raw_literal(const std::string& raw) { return text_from_raw(raw); }

bool Table::has(const std::string& item) const {
    return columns.count(lower(item)) != 0;
}

std::optional<std::string> Table::raw(std::size_t row, const std::string& item) const {
    const std::string* value = cell_of(*this, row, item);
    if (value == nullptr) return std::nullopt;
    // as_string maps '?' and '.' to "", which would lose the distinction
    // between a null and an empty quoted value, so keep nulls as written.
    // gemmi has already told a bare token from a quoted one here.
    return is_null(*value) ? *value : literal_raw(gemmi::cif::as_string(*value));
}

std::string Table::str(std::size_t row, const std::string& item, const std::string& dflt) const {
    // raw_literal(literal_raw(text)) is text, so the raw value is skipped.
    const std::string* value = cell_of(*this, row, item);
    return (value == nullptr || is_null(*value)) ? dflt : gemmi::cif::as_string(*value);
}

std::optional<double> Table::num(std::size_t row, const std::string& item) const {
    auto r = raw(row, item);
    if (!r || is_null(*r)) return std::nullopt;
    const std::optional<std::string> v = raw_literal(*r);
    const char* begin = v->c_str();
    char* end = nullptr;
    const double d = std::strtod(begin, &end);
    if (v->empty() || end != begin + v->size() || !std::isfinite(d)) {
        throw BlockError("oeio: " + category + "." + item + " row " + std::to_string(row + 1) +
                         ": not a number: " + *v);
    }
    return d;
}

std::optional<int> Table::integer(std::size_t row, const std::string& item) const {
    auto r = raw(row, item);
    if (!r || is_null(*r)) return std::nullopt;
    const std::optional<std::string> v = raw_literal(*r);
    const char* begin = v->c_str();
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(begin, &end, 10);
    if (v->empty() || end != begin + v->size() || errno == ERANGE || n > INT_MAX ||
        n < INT_MIN) {
        throw BlockError("oeio: " + category + "." + item + " row " + std::to_string(row + 1) +
                         ": not an integer: " + *v);
    }
    return static_cast<int>(n);
}

std::optional<double> Table::num_if(std::size_t row, const std::string& item) const {
    try {
        return num(row, item);
    } catch (const BlockError&) {
        return std::nullopt;
    }
}

std::optional<int> Table::integer_if(std::size_t row, const std::string& item) const {
    try {
        return integer(row, item);
    } catch (const BlockError&) {
        return std::nullopt;
    }
}

Table find_table(const gemmi::cif::Block& block, const std::string& category) {
    Table table;
    table.category = category;
    const std::string prefix = lower(category) + ".";
    auto add = [&](const gemmi::cif::Item& item, const std::string& tag, std::size_t col,
                   std::size_t rows) {
        if (!starts_with_lower(tag, prefix)) return;
        table.columns.emplace(lower(tag.substr(prefix.size())), std::make_pair(&item, col));
        table.row_count = std::max(table.row_count, rows);
    };
    for (const gemmi::cif::Item& item : block.items) {
        if (item.type == gemmi::cif::ItemType::Pair) {
            add(item, item.pair[0], 0, 1);
        } else if (item.type == gemmi::cif::ItemType::Loop) {
            for (std::size_t c = 0; c < item.loop.tags.size(); ++c)
                add(item, item.loop.tags[c], c, item.loop.length());
        }
    }
    return table;
}

}  // namespace structure
}  // namespace oeio
