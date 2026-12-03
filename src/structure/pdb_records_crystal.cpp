/// \file pdb_records_crystal.cpp
/// \brief PDB-record codec: CRYST1, ORIGX, SCALE, MTRIX and REMARK 2.

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <optional>
#include <vector>
#include <string>

#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

/// Formats with snprintf into a line buffer large enough for any record here.
template <typename... Args>
std::string format_line(const char* fmt, Args... args) {
    char buffer[128];
    std::snprintf(buffer, sizeof(buffer), fmt, args...);
    return buffer;
}

/// \p text as a number, or \p fallback when it is empty or not wholly a
/// number; the re-render check then keeps a malformed line verbatim.
double to_double(const std::string& text, double fallback) {
    if (text.empty()) return fallback;
    char* end = nullptr;
    const double value = std::strtod(text.c_str(), &end);
    return end == text.c_str() + text.size() ? value : fallback;
}

int to_int(const std::string& text, int fallback) {
    if (text.empty()) return fallback;
    char* end = nullptr;
    const long value = std::strtol(text.c_str(), &end, 10);
    return end == text.c_str() + text.size() ? static_cast<int>(value) : fallback;
}

/// Appends the three ORIGX/SCALE rows of \p t.
void write_matrix_rows(const char* tag, const Transform& t, std::vector<PdbRecord>& out) {
    for (int row = 0; row < 3; ++row) {
        out.push_back(split_line(format_line("%s%d    %10.6f%10.6f%10.6f     %10.5f", tag, row + 1,
                                             t.m[row][0], t.m[row][1], t.m[row][2], t.t[row])));
    }
}

/// Reads matrix row \p row of an ORIGX/SCALE/MTRIX line into \p t.
void read_matrix_row(const std::string& line, int row, Transform& t) {
    for (int k = 0; k < 3; ++k) {
        t.m[row][k] = to_double(col(line, 11 + 10 * k, 20 + 10 * k), t.m[row][k]);
    }
    t.t[row] = to_double(col(line, 46, 55), 0.0);
}

void render_cell(const Crystal& c, std::vector<PdbRecord>& out) {
    std::string line = format_line("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f %-11s", c.a, c.b, c.c, c.alpha, c.beta,
                                   c.gamma, c.space_group.c_str());
    if (c.z) line += format_line("%4d", *c.z);
    out.push_back(split_line(line));
}

void render_ncs(const Crystal::Ncs& n, std::vector<PdbRecord>& out) {
    for (int row = 0; row < 3; ++row) {
        out.push_back(split_line(format_line("MTRIX%d %3d%10.6f%10.6f%10.6f     %10.5f    %c", row + 1,
                                             n.serial, n.op.m[row][0], n.op.m[row][1], n.op.m[row][2],
                                             n.op.t[row], n.given ? '1' : ' ')));
    }
}

/// Matrix rows 1-3 of one ORIGX/SCALE set or MTRIX serial, in source order.
Transform decode_matrix(const std::vector<PdbRecord>& rows) {
    Transform t;
    for (const PdbRecord& r : rows) read_matrix_row(join_line(r), col(r.first, 1, 6)[5] - '1', t);
    return t;
}

}  // namespace

void write_crystal(const Structure& s, std::vector<PdbRecord>& out) {
    const Crystal& c = s.crystal;
    if (c.has_cell) render_cell(c, out);
    if (c.has_origx) write_matrix_rows("ORIGX", c.origx, out);
    if (c.has_scale) write_matrix_rows("SCALE", c.scale, out);
    for (const Crystal::Ncs& n : c.ncs) render_ncs(n, out);
}

void read_crystal(const std::vector<PdbRecord>& records, Structure& s) {
    Crystal& c = s.crystal;
    c = Crystal();
    // A matrix family is mapped only when rows 1-3 each appear exactly once; anything else
    // passes through verbatim, because writing it back would invent the missing rows.
    struct Rows {
        std::vector<PdbRecord> all;
        int count[3] = {0, 0, 0};
        bool complete() const {
            return count[0] == 1 && count[1] == 1 && count[2] == 1;
        }
    };
    Rows origx_rows;
    Rows scale_rows;
    std::map<int, Rows> mtrix_rows;
    std::vector<int> mtrix_order;
    bool cell_seen = false;

    for (const PdbRecord& r : records) {
        const std::string tag = col(r.first, 1, 6);
        const std::string line = join_line(r);
        const bool is_matrix = tag.size() == 6 && (tag.compare(0, 5, "ORIGX") == 0 ||
                                                   tag.compare(0, 5, "SCALE") == 0 ||
                                                   tag.compare(0, 5, "MTRIX") == 0);
        const int row = is_matrix ? tag[5] - '1' : -1;
        if (tag == "CRYST1" && !cell_seen) {
            cell_seen = true;
            const auto decode = [](const std::vector<PdbRecord>& group) {
                const std::string text = join_line(group.front());
                Crystal cell;
                cell.has_cell = true;
                cell.a = to_double(col(text, 7, 15), cell.a);
                cell.b = to_double(col(text, 16, 24), cell.b);
                cell.c = to_double(col(text, 25, 33), cell.c);
                cell.alpha = to_double(col(text, 34, 40), cell.alpha);
                cell.beta = to_double(col(text, 41, 47), cell.beta);
                cell.gamma = to_double(col(text, 48, 54), cell.gamma);
                cell.space_group = col(text, 56, 66);
                const std::string z = col(text, 67, 70);
                cell.z = z.empty() ? std::nullopt : std::optional<int>(to_int(z, 1));
                return cell;
            };
            map_or_pass({r}, decode, render_cell, c, s);
        } else if (is_matrix && row >= 0 && row <= 2) {
            Rows* rows = nullptr;
            if (tag[0] == 'O') {
                rows = &origx_rows;
            } else if (tag[0] == 'S') {
                rows = &scale_rows;
            } else {
                const int serial = to_int(col(line, 8, 10), 0);
                if (mtrix_rows.find(serial) == mtrix_rows.end()) mtrix_order.push_back(serial);
                rows = &mtrix_rows[serial];
            }
            rows->all.push_back(r);
            ++rows->count[row];
        } else {
            // An unrecognised row such as ORIGX4, or a second CRYST1, is kept as-is.
            s.extra_pdb_records.push_back(r);
        }
    }

    const auto keep = [&s](const std::vector<PdbRecord>& rs) {
        s.extra_pdb_records.insert(s.extra_pdb_records.end(), rs.begin(), rs.end());
    };
    const auto map_matrix = [&s, &keep](const Rows& rows, const char* tag, Transform& t, bool& has) {
        if (rows.all.empty()) return;
        if (!rows.complete()) {
            keep(rows.all);
            return;
        }
        const auto render = [tag](const Transform& m, std::vector<PdbRecord>& out) { write_matrix_rows(tag, m, out); };
        has = map_or_pass(rows.all, decode_matrix, render, t, s);
    };
    map_matrix(origx_rows, "ORIGX", c.origx, c.has_origx);
    map_matrix(scale_rows, "SCALE", c.scale, c.has_scale);
    for (int serial : mtrix_order) {
        const Rows& rows = mtrix_rows[serial];
        if (!rows.complete()) {
            keep(rows.all);
            continue;
        }
        const auto decode = [serial](const std::vector<PdbRecord>& group) {
            Crystal::Ncs n;
            n.serial = serial;
            n.op = decode_matrix(group);
            n.given = col(join_line(group.front()), 60, 60) == "1";
            return n;
        };
        Crystal::Ncs n;
        if (map_or_pass(rows.all, decode, render_ncs, n, s)) c.ncs.push_back(n);
    }
}

void write_remark2(const Structure& s, std::vector<PdbRecord>& out) {
    const Metadata& m = s.meta;
    if (!m.resolution && !m.resolution_not_applicable) return;
    out.push_back(split_line("REMARK   2"));
    if (m.resolution) {
        out.push_back(split_line(format_line("REMARK   2 RESOLUTION.%8.2f ANGSTROMS.", *m.resolution)));
    } else {
        out.push_back(split_line("REMARK   2 RESOLUTION. NOT APPLICABLE."));
    }
}

void read_remark2(const std::vector<PdbRecord>& records, Structure& s) {
    s.meta.resolution.reset();
    s.meta.resolution_not_applicable = false;
    // Only the canonical pair (one blank line, one RESOLUTION line that the writer would
    // reproduce byte for byte) is mapped; everything else passes through unchanged.
    const PdbRecord blank = split_line("REMARK   2");
    std::size_t blank_count = 0;
    std::size_t resolution_count = 0;
    std::optional<double> resolution;
    bool not_applicable = false;
    for (const PdbRecord& r : records) {
        if (r == blank) {
            ++blank_count;
            continue;
        }
        const std::string text = col(join_line(r), 12, 80);
        if (text.compare(0, 11, "RESOLUTION.") != 0) continue;
        if (r == split_line("REMARK   2 RESOLUTION. NOT APPLICABLE.")) {
            ++resolution_count;
            not_applicable = true;
            continue;
        }
        const std::string value = col(text, 12, 80);
        if (value.empty() || !(std::isdigit(static_cast<unsigned char>(value[0])) || value[0] == '.')) {
            continue;
        }
        const double v = std::atof(value.c_str());
        if (r == split_line(format_line("REMARK   2 RESOLUTION.%8.2f ANGSTROMS.", v))) {
            ++resolution_count;
            resolution = v;
        }
    }
    const bool canonical = blank_count == 1 && resolution_count == 1;
    if (canonical) {
        s.meta.resolution = resolution;
        s.meta.resolution_not_applicable = not_applicable;
    }
    for (const PdbRecord& r : records) {
        if (canonical) {
            if (r == blank) continue;
            const std::string text = col(join_line(r), 12, 80);
            const bool is_res = (not_applicable && r == split_line("REMARK   2 RESOLUTION. NOT APPLICABLE.")) ||
                                (resolution && r == split_line(format_line("REMARK   2 RESOLUTION.%8.2f ANGSTROMS.", *resolution)));
            if (is_res) continue;
        }
        s.extra_pdb_records.push_back(r);
    }
}

}  // namespace structure
}  // namespace oeio
