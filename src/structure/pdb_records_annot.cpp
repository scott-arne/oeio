/// \file pdb_records_annot.cpp
/// \brief PDB-record codec: HELIX, SHEET, SSBOND, LINK, CISPEP and SITE.
///
/// The reader parses each tag group leniently, regenerates it with the writer
/// and maps it only when the result equals the input (right-trimmed). A group
/// that does not reproduce passes through unchanged, whole, so no record is
/// lost, invented, reordered or renumbered. Serial numbers are stored as read.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

const std::string TAG_HELIX = "HELIX ", TAG_SHEET = "SHEET ", TAG_SSBOND = "SSBOND",
                  TAG_LINK = "LINK  ", TAG_CISPEP = "CISPEP", TAG_SITE = "SITE  ";

constexpr std::size_t SITE_SLOTS = 4;
constexpr int SITE_FIRST_SLOT_COL = 18;
constexpr int SITE_SLOT_WIDTH = 11;

/// Element symbols that make a LINK a metal coordination ("metalc") bond:
/// every metallic element of the periodic table.
const std::set<std::string>& metals() {
    static const std::set<std::string> METALS = {
        // alkali and alkaline earth
        "LI", "NA", "K", "RB", "CS", "FR", "BE", "MG", "CA", "SR", "BA", "RA",
        // transition metals
        "SC", "TI", "V", "CR", "MN", "FE", "CO", "NI", "CU", "ZN", "Y", "ZR", "NB", "MO", "TC", "RU",
        "RH", "PD", "AG", "CD", "HF", "TA", "W", "RE", "OS", "IR", "PT", "AU", "HG", "RF", "DB", "SG",
        "BH", "HS", "MT", "DS", "RG", "CN",
        // lanthanides
        "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB", "DY", "HO", "ER", "TM", "YB", "LU",
        // actinides
        "AC", "TH", "PA", "U", "NP", "PU", "AM", "CM", "BK", "CF", "ES", "FM", "MD", "NO", "LR",
        // post-transition metals
        "AL", "GA", "IN", "SN", "TL", "PB", "BI", "PO", "NH", "FL", "MC", "LV"};
    return METALS;
}

std::string rtrim(const std::string& s) {
    const std::size_t end = s.find_last_not_of(' ');
    return end == std::string::npos ? std::string() : s.substr(0, end + 1);
}

std::string tag_of(const PdbRecord& r) { return fixed(rtrim(r.first), 6); }

std::string num(int value, std::size_t width) { return rjust(std::to_string(value), width); }

std::string chain_field(const std::string& chain) { return chain.empty() ? " " : chain.substr(0, 1); }

std::string distance_field(const std::optional<double>& distance) {
    if (!distance) return std::string();
    char buffer[32];
    std::snprintf(buffer, sizeof(buffer), "%5.2f", *distance);
    return buffer;
}

PdbRecord make_record(const std::string& tag, const std::string& rest) {
    return split_line(tag + rest);
}

// --- lenient field readers --------------------------------------------------
// A value that does not parse becomes 0 or empty; the regenerate-and-compare
// step then rejects the group, so these need no error handling of their own.

int int_at(const std::string& line, int first, int last) {
    return std::atoi(col(line, first, last).c_str());
}

char char_at(const std::string& line, int column) { return col_raw(line, column, column)[0]; }

std::string chain_at(const std::string& line, int column) {
    const char c = char_at(line, column);
    return c == ' ' ? std::string() : std::string(1, c);
}

ResidueId residue_at(const std::string& line, int name_first, int chain_col, int seq_first) {
    ResidueId id;
    id.name = col(line, name_first, name_first + 2);
    id.chain = chain_at(line, chain_col);
    id.seq_num = int_at(line, seq_first, seq_first + 3);
    id.icode = char_at(line, seq_first + 4);
    return id;
}

std::string residue_field(const ResidueId& id, const std::string& gap = "") {
    return chain_field(id.chain) + gap + num(id.seq_num, 4) + std::string(1, id.icode);
}

// --- HELIX ------------------------------------------------------------------

void emit_helices(const Metadata& meta, const std::vector<Helix>& helices,
                  std::vector<PdbRecord>& out) {
    for (const Helix& h : helices) {
        out.push_back(make_record(
            TAG_HELIX, " " + num(h.serial, 3) + " " + rjust(h.id, 3) + " " + rjust(h.begin.name, 3) +
                           " " + chain_field(h.begin.chain) + " " + num(h.begin.seq_num, 4) +
                           std::string(1, h.begin.icode) + " " + rjust(h.end.name, 3) + " " +
                           chain_field(h.end.chain) + " " + num(h.end.seq_num, 4) +
                           std::string(1, h.end.icode) + num(h.helix_class, 2) +
                           fixed(pdb_free_text(meta, h.comment), 30) + " " + num(h.length, 5)));
    }
}

std::vector<Helix> parse_helices(const std::vector<PdbRecord>& group) {
    std::vector<Helix> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        Helix h;
        h.serial = int_at(line, 8, 10);
        h.id = col(line, 12, 14);
        h.begin = residue_at(line, 16, 20, 22);
        h.end = residue_at(line, 28, 32, 34);
        h.helix_class = int_at(line, 39, 40);
        h.comment = col(line, 41, 70);
        h.length = int_at(line, 72, 76);
        out.push_back(h);
    }
    return out;
}

// --- SHEET ------------------------------------------------------------------

bool has_registration(const Strand& st) {
    return !st.cur_atom.empty() || !st.cur.name.empty() || !st.prev_atom.empty() ||
           !st.prev.name.empty();
}

void emit_sheets(const std::vector<Sheet>& sheets, std::vector<PdbRecord>& out) {
    for (const Sheet& sh : sheets) {
        const int declared = sh.num_strands > 0 ? sh.num_strands : static_cast<int>(sh.strands.size());
        for (const Strand& st : sh.strands) {
            std::string rest = " " + num(st.strand, 3) + " " + rjust(sh.id, 3) + num(declared, 2) +
                               " " + rjust(st.begin.name, 3) + " " + residue_field(st.begin) + " " +
                               rjust(st.end.name, 3) + " " + residue_field(st.end) + num(st.sense, 2);
            if (has_registration(st)) {
                rest += " " + pdb_atom_name(st.cur_atom, "") + rjust(st.cur.name, 3) + " " +
                        residue_field(st.cur) + " " + pdb_atom_name(st.prev_atom, "") +
                        rjust(st.prev.name, 3) + " " + residue_field(st.prev);
            }
            out.push_back(make_record(TAG_SHEET, rest));
        }
    }
}

std::vector<Sheet> parse_sheets(const std::vector<PdbRecord>& group) {
    std::vector<Sheet> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        const std::string id = col(line, 12, 14);
        // Consecutive records with one sheet id are the strands of one sheet.
        if (out.empty() || out.back().id != id) {
            Sheet sh;
            sh.id = id;
            sh.num_strands = int_at(line, 15, 16);
            out.push_back(sh);
        }
        Strand st;
        st.strand = int_at(line, 8, 10);
        st.begin = residue_at(line, 18, 22, 23);
        st.end = residue_at(line, 29, 33, 34);
        st.sense = int_at(line, 39, 40);
        if (!col(line, 41, 70).empty()) {
            st.cur_atom = col(line, 42, 45);
            st.cur = residue_at(line, 46, 50, 51);
            st.prev_atom = col(line, 57, 60);
            st.prev = residue_at(line, 61, 65, 66);
        }
        out.back().strands.push_back(st);
    }
    return out;
}

// --- SSBOND and LINK --------------------------------------------------------

void emit_ssbonds(const std::vector<Connection>& connections, std::vector<PdbRecord>& out) {
    for (std::size_t i = 0; i < connections.size(); ++i) {
        const Connection& c = connections[i];
        if (c.type != "disulf") continue;
        // mmCIF lists a bridge once per alternate location; SSBOND lists the
        // residue pair once, from its first row (1AHO).
        const auto end = connections.begin() + static_cast<std::ptrdiff_t>(i);
        const bool repeated = std::any_of(connections.begin(), end, [&c](const Connection& o) {
            return o.type == "disulf" && same_residue(o.p1.res, c.p1.res) &&
                   same_residue(o.p2.res, c.p2.res);
        });
        if (repeated) continue;
        out.push_back(make_record(
            TAG_SSBOND, " " + num(c.serial, 3) + " CYS " + residue_field(c.p1.res, " ") + "   CYS " +
                            residue_field(c.p2.res, " ") + std::string(23, ' ') + rjust(c.p1.symmetry, 6) +
                            " " + rjust(c.p2.symmetry, 6) + " " + distance_field(c.distance)));
    }
}

std::string link_partner(const ConnPartner& p) {
    return pdb_atom_name(p.atom, p.element) + std::string(1, p.alt_loc) + rjust(p.res.name, 3) + " " +
           residue_field(p.res);
}

void emit_links(const std::vector<Connection>& connections, std::vector<PdbRecord>& out) {
    for (const Connection& c : connections) {
        if (c.type != "covale" && c.type != "metalc") continue;
        out.push_back(make_record(
            TAG_LINK, std::string(6, ' ') + link_partner(c.p1) + std::string(15, ' ') +
                          link_partner(c.p2) + "  " + rjust(c.p1.symmetry, 6) + " " +
                          rjust(c.p2.symmetry, 6) + " " + distance_field(c.distance)));
    }
}

void read_distance(const std::string& line, Connection& c) {
    const std::string text = col(line, 74, 78);
    if (!text.empty()) c.distance = std::atof(text.c_str());
}

std::vector<Connection> parse_ssbonds(const std::vector<PdbRecord>& group) {
    std::vector<Connection> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        Connection c;
        c.type = "disulf";
        c.serial = int_at(line, 8, 10);
        c.p1.res = residue_at(line, 12, 16, 18);
        c.p2.res = residue_at(line, 26, 30, 32);
        c.p1.res.name = c.p2.res.name = "CYS";
        c.p1.atom = c.p2.atom = "SG";
        c.p1.element = c.p2.element = "S";
        c.p1.symmetry = col(line, 60, 65);
        c.p2.symmetry = col(line, 67, 72);
        read_distance(line, c);
        out.push_back(c);
    }
    return out;
}

ConnPartner parse_link_partner(const std::string& line, int atom_first, int res_first) {
    ConnPartner p;
    const std::string field = col_raw(line, atom_first, atom_first + 3);
    p.atom = col(line, atom_first, atom_first + 3);
    p.element = element_from_pdb_field(field);
    p.alt_loc = char_at(line, atom_first + 4);
    p.res = residue_at(line, res_first, res_first + 4, res_first + 5);
    return p;
}

std::vector<Connection> parse_links(const std::vector<PdbRecord>& group) {
    std::vector<Connection> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        Connection c;
        c.p1 = parse_link_partner(line, 13, 18);
        c.p2 = parse_link_partner(line, 43, 48);
        c.p1.symmetry = col(line, 60, 65);
        c.p2.symmetry = col(line, 67, 72);
        c.type = metals().count(c.p1.element) != 0 || metals().count(c.p2.element) != 0 ? "metalc"
                                                                                       : "covale";
        read_distance(line, c);
        out.push_back(c);
    }
    return out;
}

// --- CISPEP -----------------------------------------------------------------

void emit_cispeps(const std::vector<CisPep>& cispeps, std::vector<PdbRecord>& out) {
    for (const CisPep& c : cispeps) {
        char angle[32];
        std::snprintf(angle, sizeof(angle), "%6.2f", c.angle);
        out.push_back(make_record(
            TAG_CISPEP, " " + num(c.serial, 3) + " " + rjust(c.pep1.name, 3) + " " +
                            chain_field(c.pep1.chain) + " " + num(c.pep1.seq_num, 4) +
                            std::string(1, c.pep1.icode) + "   " + rjust(c.pep2.name, 3) + " " +
                            chain_field(c.pep2.chain) + " " + num(c.pep2.seq_num, 4) +
                            std::string(1, c.pep2.icode) + std::string(7, ' ') + num(c.model, 3) +
                            std::string(7, ' ') + angle));
    }
}

std::vector<CisPep> parse_cispeps(const std::vector<PdbRecord>& group) {
    std::vector<CisPep> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        CisPep c;
        c.serial = int_at(line, 8, 10);
        c.pep1 = residue_at(line, 12, 16, 18);
        c.pep2 = residue_at(line, 26, 30, 32);
        c.model = int_at(line, 44, 46);
        c.angle = std::atof(col(line, 54, 59).c_str());
        out.push_back(c);
    }
    return out;
}

// --- SITE -------------------------------------------------------------------

void emit_sites(const std::vector<Site>& sites, std::vector<PdbRecord>& out) {
    for (const Site& site : sites) {
        const std::size_t n = site.residues.size();
        const std::size_t lines = std::max<std::size_t>(1, (n + SITE_SLOTS - 1) / SITE_SLOTS);
        for (std::size_t i = 0; i < lines; ++i) {
            std::string rest = " " + num(static_cast<int>(i + 1), 3) + " " + rjust(site.id, 3) + " " +
                               num(static_cast<int>(n), 2);
            for (std::size_t k = i * SITE_SLOTS; k < std::min(n, (i + 1) * SITE_SLOTS); ++k) {
                const ResidueId& id = site.residues[k];
                rest += " " + rjust(id.name, 3) + " " + residue_field(id);
            }
            out.push_back(make_record(TAG_SITE, rest));
        }
    }
}

std::vector<Site> parse_sites(const std::vector<PdbRecord>& group) {
    std::vector<Site> out;
    for (const PdbRecord& r : group) {
        const std::string line = join_line(r);
        const std::string id = col(line, 12, 14);
        if (out.empty() || out.back().id != id || int_at(line, 8, 10) == 1) {
            Site site;
            site.id = id;
            out.push_back(site);
        }
        for (std::size_t k = 0; k < SITE_SLOTS; ++k) {
            const int start = SITE_FIRST_SLOT_COL + static_cast<int>(k) * SITE_SLOT_WIDTH;
            if (col(line, start, start + SITE_SLOT_WIDTH - 1).empty()) break;
            out.back().residues.push_back(residue_at(line, start + 1, start + 5, start + 6));
        }
    }
    return out;
}

// --- reading ----------------------------------------------------------------

bool same_partner(const ConnPartner& a, const ConnPartner& b) {
    // Residues sharing a number (microheterogeneity) differ by name; an
    // unnamed partner matches any.
    const bool same_name = a.res.name.empty() || b.res.name.empty() || a.res.name == b.res.name;
    return a.res.chain == b.res.chain && a.res.seq_num == b.res.seq_num && a.res.icode == b.res.icode &&
           same_name && a.atom == b.atom && a.alt_loc == b.alt_loc && a.symmetry == b.symmetry;
}

bool same_pair(const Connection& a, const Connection& b) {
    return (same_partner(a.p1, b.p1) && same_partner(a.p2, b.p2)) ||
           (same_partner(a.p1, b.p2) && same_partner(a.p2, b.p1));
}

bool is_link_type(const std::string& type) { return type == "covale" || type == "metalc"; }

/// Merges record-derived connections into \p s.connections. Only the first
/// \p existing connections (those present before this read) can be replaced,
/// each at most once, and only by a connection of the same record family and
/// the same atoms in either order. Connections added by this read never replace
/// each other, so an SSBOND and a LINK on one SG pair both survive; repeated
/// reads do not duplicate and unrelated connections survive.
void merge_connections(const std::vector<Connection>& parsed, Structure& s, std::size_t existing,
                       std::vector<bool>& replaced, bool disulfide) {
    for (const Connection& c : parsed) {
        bool done = false;
        for (std::size_t i = 0; i < existing && !done; ++i) {
            const Connection& old = s.connections[i];
            const bool type_ok = disulfide ? old.type == "disulf" : is_link_type(old.type);
            if (!replaced[i] && type_ok && same_pair(old, c)) {
                s.connections[i] = c;
                replaced[i] = true;
                done = true;
            }
        }
        if (!done) s.connections.push_back(c);
    }
}

}  // namespace

void write_annotations(const Structure& s, std::vector<PdbRecord>& out) {
    emit_helices(s.meta, s.helices, out);
    emit_sheets(s.sheets, out);
    emit_ssbonds(s.connections, out);
    emit_links(s.connections, out);
    emit_cispeps(s.cispeps, out);
    emit_sites(s.sites, out);
}

void read_annotations(const std::vector<PdbRecord>& records, Structure& s) {
    // The records are the authoritative set for these lists, so earlier values
    // must not survive next to the re-modelled (or passed-through) records.
    s.helices.clear();
    s.sheets.clear();
    s.cispeps.clear();
    s.sites.clear();

    const auto group_of = [&](const std::string& tag) {
        std::vector<PdbRecord> group;
        for (const PdbRecord& r : records) {
            if (tag_of(r) == tag) group.push_back(r);
        }
        return group;
    };
    // Each group is one tag, so a pass-through keeps its order under the stable sort.
    const auto map = [&s](const std::vector<PdbRecord>& group, auto parse, auto emit, auto& out) {
        return !group.empty() && map_or_pass(group, parse, emit, out, s);
    };
    // Records read are verbatim text, so they are regenerated without re-casing.
    const auto emit_verbatim_helices = [](const std::vector<Helix>& h, std::vector<PdbRecord>& out) {
        emit_helices(Metadata{}, h, out);
    };
    map(group_of(TAG_HELIX), parse_helices, emit_verbatim_helices, s.helices);
    map(group_of(TAG_SHEET), parse_sheets, emit_sheets, s.sheets);

    // A group kept verbatim stands for its whole family, so connections of
    // that family from an earlier read would be written next to it.
    const std::vector<PdbRecord> ssbond = group_of(TAG_SSBOND), link = group_of(TAG_LINK);
    std::vector<Connection> ssbonds, links;
    const bool ssbond_kept = !ssbond.empty() && !map(ssbond, parse_ssbonds, emit_ssbonds, ssbonds);
    const bool link_kept = !link.empty() && !map(link, parse_links, emit_links, links);
    s.connections.erase(std::remove_if(s.connections.begin(), s.connections.end(),
                                       [&](const Connection& c) {
                                           return (ssbond_kept && c.type == "disulf") ||
                                                  (link_kept && is_link_type(c.type));
                                       }),
                        s.connections.end());
    const std::size_t existing = s.connections.size();
    std::vector<bool> replaced(existing, false);
    merge_connections(ssbonds, s, existing, replaced, true);
    merge_connections(links, s, existing, replaced, false);
    map(group_of(TAG_CISPEP), parse_cispeps, emit_cispeps, s.cispeps);
    map(group_of(TAG_SITE), parse_sites, emit_sites, s.sites);
}

}  // namespace structure
}  // namespace oeio
