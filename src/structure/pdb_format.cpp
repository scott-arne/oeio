/// \file pdb_format.cpp
/// \brief Fixed-column text helpers for the PDB-record codec.

#include "pdb_format.h"

#include <algorithm>
#include <cctype>
#include <cstdio>

namespace oeio {
namespace structure {

namespace {

const char* const MONTHS[12] = {"JAN", "FEB", "MAR", "APR", "MAY", "JUN",
                                "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"};

std::string rtrim(const std::string& s) {
    std::size_t end = s.find_last_not_of(" \t\r\n");
    return end == std::string::npos ? std::string() : s.substr(0, end + 1);
}

std::string trim(const std::string& s) {
    std::size_t begin = s.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return std::string();
    return s.substr(begin, s.find_last_not_of(" \t\r\n") - begin + 1);
}

std::string upper(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

bool all_digits(const std::string& s) {
    return !s.empty() && std::all_of(s.begin(), s.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

/// Days of \p month (1-12) in \p year, Gregorian.
int days_in_month(int year, int month) {
    static const int DAYS[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    return month == 2 && leap ? 29 : DAYS[month - 1];
}

}  // namespace

std::string lower(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

std::string trim_tag(const std::string& tag) {
    const std::size_t end = tag.find_last_not_of(' ');
    return end == std::string::npos ? std::string() : tag.substr(0, end + 1);
}

bool same_residue(const ResidueId& a, const ResidueId& b) {
    return a.chain == b.chain && a.seq_num == b.seq_num && a.icode == b.icode;
}

std::string fixed(const std::string& s, std::size_t width) {
    std::string out = s.substr(0, width);
    out.resize(width, ' ');
    return out;
}

std::string rjust(const std::string& s, std::size_t width) {
    if (s.size() >= width) return s.substr(s.size() - width);
    return std::string(width - s.size(), ' ') + s;
}

PdbRecord split_line(const std::string& line) {
    std::string tag = line.substr(0, 6);
    tag.resize(6, ' ');
    return {tag, line.size() > 6 ? rtrim(line.substr(6)) : std::string()};
}

std::string join_line(const PdbRecord& r) {
    return fixed(r.first, 6) + r.second;
}

std::vector<std::string> wrap_words(const std::string& text, std::size_t first_width,
                                    std::size_t next_width) {
    std::vector<std::string> lines;
    std::string current;
    auto width = [&]() { return lines.empty() ? first_width : next_width; };
    std::size_t pos = 0;
    while (pos < text.size()) {
        pos = text.find_first_not_of(' ', pos);
        if (pos == std::string::npos) break;
        std::size_t end = text.find(' ', pos);
        if (end == std::string::npos) end = text.size();
        std::string word = text.substr(pos, end - pos);
        pos = end;
        // A word wider than a whole line cannot be kept intact; split it.
        while (word.size() > width()) {
            if (!current.empty()) {
                lines.push_back(current);
                current.clear();
                continue;
            }
            lines.push_back(word.substr(0, width()));
            word = word.substr(lines.back().size());
        }
        if (word.empty()) continue;
        if (current.empty()) {
            current = word;
        } else if (current.size() + 1 + word.size() <= width()) {
            current += ' ' + word;
        } else {
            lines.push_back(current);
            current = word;
        }
    }
    if (!current.empty()) lines.push_back(current);
    return lines;
}

std::string pdb_date_to_iso(const std::string& date) {
    const std::string d = trim(date);
    if (d.size() != 9 || d[2] != '-' || d[6] != '-') return {};
    const std::string day = d.substr(0, 2), yy = d.substr(7, 2);
    if (!all_digits(day) || !all_digits(yy)) return {};
    const std::string mon = upper(d.substr(3, 3));
    int month = 0;
    for (int i = 0; i < 12; ++i) {
        if (mon == MONTHS[i]) month = i + 1;
    }
    if (month == 0) return {};
    const int y = std::stoi(yy);
    const int year = (y >= 70 ? 1900 : 2000) + y;
    const int d_num = std::stoi(day);
    if (d_num < 1 || d_num > days_in_month(year, month)) return {};
    char buf[16];
    std::snprintf(buf, sizeof buf, "%d-%02d-%s", year, month, day.c_str());
    return buf;
}

std::string iso_to_pdb_date(const std::string& iso) {
    const std::string d = trim(iso);
    if (d.size() != 10 || d[4] != '-' || d[7] != '-') return {};
    const std::string year = d.substr(0, 4), month = d.substr(5, 2), day = d.substr(8, 2);
    if (!all_digits(year) || !all_digits(month) || !all_digits(day)) return {};
    const int m = std::stoi(month);
    if (m < 1 || m > 12) return {};
    const int d_num = std::stoi(day);
    if (d_num < 1 || d_num > days_in_month(std::stoi(year), m)) return {};
    return day + "-" + MONTHS[m - 1] + "-" + year.substr(2);
}

std::string author_to_pdb(const std::string& name) {
    const std::size_t comma = name.find(',');
    if (comma == std::string::npos) return upper(trim(name));
    const std::string last = upper(trim(name.substr(0, comma)));
    std::string initials;
    bool inner_comma = false;
    for (char c : name.substr(comma + 1)) {
        if (c == ',') {
            inner_comma = true;
        } else if (c != ' ') {
            initials += c;
        }
    }
    // AUTHOR separates names by commas, so a second comma ("Smith, J., Jr.")
    // only comes from mmCIF and cannot be kept: such a name takes one fixed,
    // upper-case form, "J.JR.SMITH". Other initials keep their case, so a
    // name read from PDB renders as it was read.
    return (inner_comma ? upper(initials) : initials) + last;
}

std::string author_from_pdb(const std::string& name) {
    const std::size_t dot = name.rfind('.');
    if (dot == std::string::npos || dot + 1 >= name.size()) return name;
    return name.substr(dot + 1) + ", " + name.substr(0, dot + 1);
}

std::string col_raw(const std::string& line, int first, int last) {
    const std::size_t width = last >= first ? static_cast<std::size_t>(last - first + 1) : 0;
    std::string out;
    if (first >= 1 && static_cast<std::size_t>(first - 1) < line.size()) {
        out = line.substr(static_cast<std::size_t>(first - 1), width);
    }
    out.resize(width, ' ');
    return out;
}

std::string col(const std::string& line, int first, int last) {
    return trim(col_raw(line, first, last));
}

std::vector<std::string> compnd_chain_ids(const std::string& value) {
    std::vector<std::string> chains;
    std::size_t pos = 0;
    while (pos <= value.size()) {
        std::size_t end = value.find(',', pos);
        if (end == std::string::npos) end = value.size();
        const std::string chain = trim(value.substr(pos, end - pos));
        if (!chain.empty()) chains.push_back(chain);
        pos = end + 1;
    }
    return chains;
}

std::string pdb_free_text(const Metadata& meta, const std::string& text) {
    return meta.pdb_text_upper ? upper(text) : text;
}

std::string pdb_atom_name(const std::string& name, const std::string& element) {
    if (name.size() >= 4 || element.size() == 2) return fixed(name, 4);
    return fixed(" " + name, 4);
}

std::string element_from_pdb_field(const std::string& field4) {
    const std::string raw = fixed(field4, 4);
    const std::string name = trim(raw);
    if (name.empty()) return {};
    if (raw[0] == ' ') return upper(std::string(1, raw[1]));
    // A leading digit (1HG1) is a hydrogen numbering prefix, not the element.
    if (name.size() == 4) return upper(std::string(1, raw[0] >= '0' && raw[0] <= '9' ? raw[1] : raw[0]));
    return upper(raw.substr(0, 2));
}

}  // namespace structure
}  // namespace oeio
