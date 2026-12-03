/// \file fixtures.cpp
/// \brief Test support: fixture paths, gzip reading, the lossless PDB
/// comparator and the molecule comparisons of the parity tests.

#include "support/fixtures.h"

#include <oechem.h>
#include <oeplatform.h>
#include <oesystem.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <sstream>

#include "../../../src/structure/pdb_format.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/pdb_records.h"

namespace oeio {
namespace test {

namespace {

using oeio::structure::PdbRecord;

std::string rtrim(const std::string& s) {
    const std::size_t end = s.find_last_not_of(" \t\r\n");
    return end == std::string::npos ? std::string() : s.substr(0, end + 1);
}

constexpr double COORD_TOL = 0.001;
/// Occupancy and B come from two-decimal text on both sides.
constexpr double VALUE_TOL = 1e-4;
/// Differences listed per category before the rest are only counted.
constexpr std::size_t MAX_LISTED = 25;

/// "idx NAME RES CHAIN NUM[ICODE]" so a difference points at a PDB line.
std::string describe(const OEChem::OEAtomBase* a, std::size_t idx) {
    const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
    std::ostringstream out;
    out << idx << " [" << a->GetName() << "] " << r.GetName() << " " << r.GetExtChainID() << " "
        << r.GetResidueNumber();
    if (r.GetInsertCode() != ' ') out << r.GetInsertCode();
    return out.str();
}

/// Differences of one kind, reported together so one failure shows them all.
class Diffs {
public:
    explicit Diffs(std::string what) : what_(std::move(what)) {}
    void add(const std::string& line) {
        if (count_++ < MAX_LISTED) text_ += "\n  " + line;
    }
    ::testing::AssertionResult result() const {
        if (count_ == 0) return ::testing::AssertionSuccess();
        auto failure = ::testing::AssertionFailure() << count_ << " " << what_ << " differ" << text_;
        if (count_ > MAX_LISTED) failure << "\n  ... " << (count_ - MAX_LISTED) << " more";
        return failure;
    }

private:
    std::string what_;
    std::string text_;
    std::size_t count_ = 0;
};

template <typename T>
std::string show(const T& v) {
    std::ostringstream out;
    out << v;
    return out.str();
}
std::string show(char c) { return std::string("'") + c + "'"; }

/// (lower position, higher position) -> order, positions in atom iteration order.
std::map<std::pair<std::size_t, std::size_t>, unsigned int> bond_set(
    const OEChem::OEMolBase& mol, const std::vector<const OEChem::OEAtomBase*>& atoms) {
    std::map<const OEChem::OEAtomBase*, std::size_t> pos;
    for (std::size_t i = 0; i < atoms.size(); ++i) pos[atoms[i]] = i;
    std::map<std::pair<std::size_t, std::size_t>, unsigned int> out;
    for (OESystem::OEIter<const OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        const std::size_t i = pos.at(b->GetBgn());
        const std::size_t j = pos.at(b->GetEnd());
        out[{std::min(i, j), std::max(i, j)}] = b->GetOrder();
    }
    return out;
}

}  // namespace

const char* const MINIMAL_ATOMS = R"(loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 N N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 5 GLY A N  1
ATOM   2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 5 GLY A CA 1
HETATM 3 O O  . HOH B 2 . ? 5.000 0.000 0.000 0.50 20.00 ? 101 HOH A O 1
)";

const char* const LABEL_ATOM_DISULFIDE = R"(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_symmetry
_struct_conn.pdbx_dist_value
disulf1 disulf A CYS 1 SG1 A CYS 3 1_555 A CYS 2 SG1 A CYS 40 1_555 2.050
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CB  . CYS A 1 1 ? -1.500 0.000 0.000 1.00 10.00 ? 3  CYS A CB 1
ATOM 2 S SG1 . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 ? 3  CYS A SG 1
ATOM 3 S SG1 . CYS A 1 2 ? 2.050  0.000 0.000 1.00 10.00 ? 40 CYS A SG 1
ATOM 4 C CB  . CYS A 1 2 ? 3.550  0.000 0.000 1.00 10.00 ? 40 CYS A CB 1
)";

std::string fixture_path(const std::string& name) {
    return std::string(OEIO_TEST_DATA_DIR) + "/mmcif/" + name;
}

std::string read_text_gz(const std::string& path) {
    // oeifstream hands back the raw gzip bytes; read_text_file decompresses.
    return oeio::structure::read_text_file(path);
}

std::size_t count_of(const std::string& text, const std::string& needle) {
    std::size_t n = 0;
    for (std::size_t at = text.find(needle); at != std::string::npos; at = text.find(needle, at + 1)) ++n;
    return n;
}

std::vector<std::string> logical_records(const std::string& pdb_text) {
    std::vector<PdbRecord> records;
    std::istringstream in(pdb_text);
    std::string line;
    while (std::getline(in, line)) {
        line = rtrim(line);
        if (!line.empty()) records.push_back(oeio::structure::split_line(line));
    }
    return oeio::structure::logical_pdb_records(records);
}

::testing::AssertionResult pdb_logically_equal(const std::string& expected,
                                               const std::string& actual) {
    const auto a = logical_records(expected);
    const auto b = logical_records(actual);
    const std::size_t n = std::min(a.size(), b.size());
    for (std::size_t i = 0; i < n; ++i) {
        if (a[i] != b[i]) {
            return ::testing::AssertionFailure()
                   << "record " << i << " differs\n  expected: [" << a[i] << "]\n  actual:   ["
                   << b[i] << "]";
        }
    }
    if (a.size() != b.size()) {
        return ::testing::AssertionFailure()
               << "record count differs: expected " << a.size() << ", actual " << b.size()
               << "; first extra record: ["
               << (a.size() > b.size() ? a[n] : b[n]) << "]";
    }
    return ::testing::AssertionSuccess();
}

std::vector<const OEChem::OEAtomBase*> atoms_of(const OEChem::OEMolBase& mol) {
    std::vector<const OEChem::OEAtomBase*> out;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) out.push_back(a);
    return out;
}

::testing::AssertionResult atoms_match(const std::vector<const OEChem::OEAtomBase*>& ours,
                                       const std::vector<const OEChem::OEAtomBase*>& theirs,
                                       const OEChem::OEMolBase& our_mol,
                                       const OEChem::OEMolBase& their_mol) {
    Diffs d("atom fields");
    for (std::size_t i = 0; i < ours.size(); ++i) {
        const OEChem::OEAtomBase* a = ours[i];
        const OEChem::OEAtomBase* b = theirs[i];
        const OEChem::OEResidue& ra = OEChem::OEAtomGetResidue(a);
        const OEChem::OEResidue& rb = OEChem::OEAtomGetResidue(b);
        std::string fields;
        auto cmp = [&fields](const char* name, const auto& x, const auto& y) {
            if (!(x == y)) fields += std::string(" ") + name + " ours=" + show(x) + " theirs=" + show(y);
        };
        auto near = [&fields](const char* name, double x, double y, double tol) {
            if (std::fabs(x - y) > tol) fields += std::string(" ") + name + " ours=" + show(x) + " theirs=" + show(y);
        };
        cmp("element", a->GetAtomicNum(), b->GetAtomicNum());
        cmp("name", std::string(a->GetName()), std::string(b->GetName()));
        double xa[3], xb[3];
        our_mol.GetCoords(a, xa);
        their_mol.GetCoords(b, xb);
        near("x", xa[0], xb[0], COORD_TOL);
        near("y", xa[1], xb[1], COORD_TOL);
        near("z", xa[2], xb[2], COORD_TOL);
        cmp("resname", std::string(ra.GetName()), std::string(rb.GetName()));
        cmp("chain", std::string(ra.GetExtChainID()), std::string(rb.GetExtChainID()));
        cmp("chainid", ra.GetChainID(), rb.GetChainID());
        cmp("resnum", ra.GetResidueNumber(), rb.GetResidueNumber());
        cmp("icode", ra.GetInsertCode(), rb.GetInsertCode());
        near("occupancy", ra.GetOccupancy(), rb.GetOccupancy(), VALUE_TOL);
        near("bfactor", ra.GetBFactor(), rb.GetBFactor(), VALUE_TOL);
        cmp("hetatm", ra.IsHetAtom(), rb.IsHetAtom());
        cmp("altloc", ra.GetAlternateLocation(), rb.GetAlternateLocation());
        cmp("model", ra.GetModelNumber(), rb.GetModelNumber());
        cmp("fragment", ra.GetFragmentNumber(), rb.GetFragmentNumber());
        cmp("secstruct", ra.GetSecondaryStructure(), rb.GetSecondaryStructure());
        if (!fields.empty()) d.add(describe(b, i) + ":" + fields);
    }
    return d.result();
}

::testing::AssertionResult charges_match(const std::vector<const OEChem::OEAtomBase*>& ours,
                                         const std::vector<const OEChem::OEAtomBase*>& theirs) {
    Diffs d("formal charges");
    for (std::size_t i = 0; i < ours.size(); ++i) {
        if (ours[i]->GetFormalCharge() != theirs[i]->GetFormalCharge()) {
            d.add(describe(theirs[i], i) + ": ours=" + show(ours[i]->GetFormalCharge()) +
                  " theirs=" + show(theirs[i]->GetFormalCharge()));
        }
    }
    return d.result();
}

::testing::AssertionResult bonds_match(const OEChem::OEMolBase& our_mol,
                                       const std::vector<const OEChem::OEAtomBase*>& ours,
                                       const OEChem::OEMolBase& their_mol,
                                       const std::vector<const OEChem::OEAtomBase*>& theirs) {
    const auto a = bond_set(our_mol, ours);
    const auto b = bond_set(their_mol, theirs);
    Diffs d("bonds");
    auto label = [&theirs](const std::pair<std::size_t, std::size_t>& k) {
        return describe(theirs[k.first], k.first) + " - " + describe(theirs[k.second], k.second);
    };
    for (const auto& [k, order] : a) {
        const auto it = b.find(k);
        if (it == b.end()) {
            d.add("only ours: " + label(k) + " order " + show(order));
        } else if (it->second != order) {
            d.add("order: " + label(k) + " ours=" + show(order) + " theirs=" + show(it->second));
        }
    }
    for (const auto& [k, order] : b) {
        if (a.count(k) == 0) d.add("only theirs: " + label(k) + " order " + show(order));
    }
    return d.result();
}

}  // namespace test
}  // namespace oeio
