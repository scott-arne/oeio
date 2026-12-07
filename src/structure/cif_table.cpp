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

/// The value of column \p c in \p row as gemmi holds it (quoted or bare), or
/// null for a missing column or row.
const std::string* cell_at(const Table::Column& c, std::size_t row) {
    if (c.item == nullptr) return nullptr;
    const gemmi::cif::Item& ci = *c.item;
    // A category split across a loop and a pair has columns of unequal length.
    const std::size_t column_rows = ci.type == gemmi::cif::ItemType::Loop ? ci.loop.length() : 1;
    if (row >= column_rows) return nullptr;
    return &cell(ci, c.col, row);
}

/// The text a non-null cell stands for. A cell that does not start with a
/// quote or ';' is its own text (gemmi's as_string returns it unchanged), so
/// it is used in place; any other goes through as_string into \p buffer.
const std::string& cell_text(const std::string& value, std::string& buffer) {
    if (!value.empty() && value[0] != '\'' && value[0] != '"' && value[0] != ';') return value;
    buffer = gemmi::cif::as_string(value);
    return buffer;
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

Table::Column Table::column(const std::string& item) const {
    Column c;
    c.name = item;
    // Column names are lower case, as are nearly all callers' item names, so
    // an exact match spares lower()'s copy.
    auto it = columns.find(item);
    if (it == columns.end()) it = columns.find(lower(item));
    if (it != columns.end()) {
        c.item = it->second.first;
        c.col = it->second.second;
    }
    return c;
}

std::optional<std::string> Table::raw(std::size_t row, const std::string& item) const {
    return raw(row, column(item));
}

std::optional<std::string> Table::raw(std::size_t row, const Column& c) const {
    const std::string* value = cell_at(c, row);
    if (value == nullptr) return std::nullopt;
    // as_string maps '?' and '.' to "", which would lose the distinction
    // between a null and an empty quoted value, so keep nulls as written.
    // gemmi has already told a bare token from a quoted one here.
    return is_null(*value) ? *value : literal_raw(gemmi::cif::as_string(*value));
}

std::string Table::str(std::size_t row, const std::string& item, const std::string& dflt) const {
    return str(row, column(item), dflt);
}

std::string Table::str(std::size_t row, const Column& c, const std::string& dflt) const {
    // raw_literal(literal_raw(text)) is text, so the raw value is skipped.
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return dflt;
    std::string buffer;
    return cell_text(*value, buffer);
}

std::optional<double> Table::num(std::size_t row, const std::string& item) const {
    return num(row, column(item));
}

std::optional<double> Table::num(std::size_t row, const Column& c) const {
    // A bare '?' or '.' is null; any other cell is parsed as the text it
    // stands for, which raw_literal(raw()) gave before (the round trip is
    // the identity), so a quoted '?' is still "not a number: ?".
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return std::nullopt;
    std::string buffer;
    const std::string& v = cell_text(*value, buffer);
    const char* begin = v.c_str();
    char* end = nullptr;
    const double d = std::strtod(begin, &end);
    if (v.empty() || end != begin + v.size() || !std::isfinite(d)) {
        throw BlockError("oeio: " + category + "." + c.name + " row " + std::to_string(row + 1) +
                         ": not a number: " + v);
    }
    return d;
}

std::optional<int> Table::integer(std::size_t row, const std::string& item) const {
    return integer(row, column(item));
}

std::optional<int> Table::integer(std::size_t row, const Column& c) const {
    const std::string* value = cell_at(c, row);
    if (value == nullptr || is_null(*value)) return std::nullopt;
    std::string buffer;
    const std::string& v = cell_text(*value, buffer);
    const char* begin = v.c_str();
    char* end = nullptr;
    errno = 0;
    const long n = std::strtol(begin, &end, 10);
    if (v.empty() || end != begin + v.size() || errno == ERANGE || n > INT_MAX || n < INT_MIN) {
        throw BlockError("oeio: " + category + "." + c.name + " row " + std::to_string(row + 1) +
                         ": not an integer: " + v);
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
