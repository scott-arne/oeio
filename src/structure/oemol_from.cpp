/// \file oemol_from.cpp
/// \brief OEMol -> Structure (spec 7.1): atoms, residues and bonds from the
/// molecule, label ids from it or derived, chemical-component templates with
/// collision-free variants, and the header from the MMCIF block and the PDB
/// pairs.

#include "oeio/structure/oemol_bridge.h"

#include <oechem.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "mmcif_carriers.h"
#include "mmcif_write_internal.h"
#include "oeio/structure/pdb_records.h"
#include "oemol_internal.h"
#include "pdb_format.h"
#include "pdb_records_internal.h"

namespace oeio {
namespace structure {

namespace {

std::string trim(const std::string& s) {
    const std::size_t begin = s.find_first_not_of(" \t");
    if (begin == std::string::npos) return {};
    return s.substr(begin, s.find_last_not_of(" \t") - begin + 1);
}

std::string upper(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
    return s;
}

char blank_if_nul(char c) { return c == '\0' ? ' ' : c; }

bool is_water_name(const std::string& name) { return name == "HOH" || name == "DOD" || name == "WAT"; }

/// What a residue of models[0] is, for subchain and entity derivation.
enum class Kind { POLYMER, NON_POLYMER, WATER };

/// models[0] as read from the molecule, plus what the label-id, component and
/// connection steps need to know about it.
struct Built {
    /// [chain][residue][atom] -> molecule atom, and its inverse.
    std::vector<std::vector<std::vector<const OEChem::OEAtomBase*>>> by_ref;
    std::unordered_map<const OEChem::OEAtomBase*, AtomRef> ref_of;
    /// [chain][residue]: label ids came from the molecule (an oeio or OEChem
    /// mmCIF read), not from OEChem's PDB reader or a built molecule.
    std::vector<std::vector<bool>> labelled;
    std::vector<std::vector<Kind>> kind;
    bool any_model_number = false;
    int model_number = 0;
};

/// Builds models[0] from \p mol's atoms, with the active conformer's
/// coordinates. Atoms are grouped into residues by the full residue key
/// across the whole molecule, as OpenEye's hierarchy groups them, so an atom
/// appended to a residue after later residues still joins it. The key holds
/// the fragment number too: OEChem's PDB writer keeps residues of different
/// fragments apart, so two TER segments that repeat a residue id (docking
/// poses) stay two residues. Residues are ordered by first appearance and
/// keep their atoms in index order; a new Chain starts wherever the author
/// chain of consecutive residues changes.
Built build_first_model(const OEChem::OEMolBase& mol, Model& model) {
    Built out;
    // chain, name, subchain, sequence number, insertion code, fragment
    using Key = std::tuple<std::string, std::string, std::string, int, char, int>;
    struct Group {
        Key key;
        OEChem::OEResidue first;  ///< residue data of the group's first atom
        std::vector<const OEChem::OEAtomBase*> atoms;
    };
    std::vector<Group> groups;
    std::map<Key, std::size_t> group_of;
    std::size_t last = 0;  ///< group of the previous atom
    int min_fragment = 1;
    bool first = true;
    // Atoms without a serial take their index + 1 unless another atom
    // carries that serial, so `_atom_site.id` does not repeat.
    std::set<int> taken;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const int serial = OEChem::OEAtomGetResidue(a).GetSerialNumber();
        if (serial > 0) taken.insert(serial);
    }
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        if (first) {
            out.model_number = r.GetModelNumber();
            first = false;
        }
        out.any_model_number = out.any_model_number || r.GetModelNumber() != 0;

        std::string chain = trim(r.GetExtChainID());
        if (chain.empty()) chain = trim(std::string(1, blank_if_nul(r.GetChainID())));
        // OEChem's PDB reader and to_oemol keep columns 18-20 verbatim, so
        // wwPDB's right-justified short names arrive as " DC".
        Key key{chain, trim(r.GetName()), trim(r.GetSubChainID()), r.GetResidueNumber(),
                blank_if_nul(r.GetInsertCode()), r.GetFragmentNumber()};
        // Atoms of a residue are nearly always consecutive, so the previous
        // atom's group spares the map lookup.
        if (!groups.empty() && groups[last].key == key) {
            groups[last].atoms.push_back(&*a);
            continue;
        }
        const auto [it, added] = group_of.emplace(key, groups.size());
        if (added) {
            groups.push_back({std::move(key), r, {}});
            min_fragment = std::min(min_fragment, r.GetFragmentNumber());
        }
        last = it->second;
        groups[last].atoms.push_back(&*a);
    }
    // Segments are 1-based; OEChem's PDB reader and to_oemol number fragments
    // from 1, a fresh OEResidue has 0. Shifting the whole molecule keeps
    // distinct fragments distinct and leaves 1-based numbering unchanged.
    const int fragment_offset = 1 - min_fragment;

    std::size_t count = 0;
    for (const Group& g : groups) {
        const auto& [chain, name, subchain, seq, icode, fragment] = g.key;
        const OEChem::OEResidue& r = g.first;
        if (model.chains.empty() || model.chains.back().auth_id != chain) {
            Chain c;
            c.auth_id = chain;
            model.chains.push_back(std::move(c));
            out.labelled.emplace_back();
            out.by_ref.emplace_back();
        }
        Chain& c = model.chains.back();
        Residue res;
        res.name = name;
        res.seq_num = seq;
        res.icode = icode;
        res.het = r.IsHetAtom();
        res.segment = fragment + fragment_offset;
        // OEChem's PDB reader sets SubChainID to the chain and SequenceID to
        // the author number but leaves EntityID blank; only an mmCIF read
        // (oeio's or OEChem's) sets all three, so EntityID decides.
        const std::string entity = trim(r.GetEntityID());
        const bool labelled = !entity.empty() && !subchain.empty();
        if (labelled) {
            res.label_asym_id = subchain;
            res.entity_id = entity;
            if (r.GetSequenceID() > 0) res.label_seq_id = r.GetSequenceID();
        }
        out.labelled.back().push_back(labelled);
        out.by_ref.back().emplace_back();

        for (const OEChem::OEAtomBase* a : g.atoms) {
            const OEChem::OEResidue& ar = OEChem::OEAtomGetResidue(a);
            Atom atom;
            atom.name = trim(a->GetName());
            atom.element = upper(OEChem::OEGetAtomicSymbol(a->GetAtomicNum()));
            atom.alt_loc = blank_if_nul(ar.GetAlternateLocation());
            double xyz[3] = {0.0, 0.0, 0.0};
            mol.GetCoords(a, xyz);
            atom.xyz = {xyz[0], xyz[1], xyz[2]};
            atom.occupancy = ar.GetOccupancy();
            atom.b_iso = ar.GetBFactor();
            atom.charge = a->GetFormalCharge();
            atom.serial = ar.GetSerialNumber();
            if (atom.serial <= 0) {
                atom.serial = static_cast<int>(count) + 1;
                while (!taken.insert(atom.serial).second) ++atom.serial;
            }
            ++count;
            out.ref_of.emplace(a, AtomRef{model.chains.size() - 1, c.residues.size(), res.atoms.size()});
            out.by_ref.back().back().push_back(a);
            res.atoms.push_back(std::move(atom));
        }
        c.residues.push_back(std::move(res));
    }
    return out;
}

const Atom& atom_at(const Model& m, const AtomRef& r) {
    return m.chains[r.chain].residues[r.residue].atoms[r.atom];
}

/// Peptide C-N or nucleic O3'-P bond from a residue to the next one of its
/// chain: the backbone, which mmCIF and PDB leave implicit.
bool is_polymer_link(const Model& m, AtomRef a, AtomRef b) {
    if (a.chain != b.chain || a.residue == b.residue) return false;
    if (a.residue > b.residue) std::swap(a, b);
    if (b.residue != a.residue + 1) return false;
    const std::string& first = atom_at(m, a).name;
    const std::string& second = atom_at(m, b).name;
    return (first == "C" && second == "N") || ((first == "O3'" || first == "O3*") && second == "P");
}

/// Residue kinds: water by name; polymer for ATOM records and for HETATM
/// residues backbone-linked to a neighbour (MSE, caps); else non-polymer.
void classify(const Model& m, Built& b) {
    b.kind.resize(m.chains.size());
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (const Residue& r : m.chains[ci].residues) {
            b.kind[ci].push_back(is_water_name(r.name) ? Kind::WATER
                                 : r.het               ? Kind::NON_POLYMER
                                                       : Kind::POLYMER);
        }
    }
    for (const Bond& bond : m.bonds) {
        if (!is_polymer_link(m, bond.a, bond.b)) continue;
        for (const AtomRef& r : {bond.a, bond.b}) {
            Kind& k = b.kind[r.chain][r.residue];
            if (k == Kind::NON_POLYMER) k = Kind::POLYMER;
        }
    }
}


/// Every molecule bond, in models[0] atom references.
void add_bonds(const OEChem::OEMolBase& mol, const Built& b, Model& model) {
    for (OESystem::OEIter<const OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        const auto x = b.ref_of.find(bond->GetBgn());
        const auto y = b.ref_of.find(bond->GetEnd());
        if (x == b.ref_of.end() || y == b.ref_of.end()) continue;
        Bond out;
        out.a = x->second;
        out.b = y->second;
        out.order = static_cast<int>(bond->GetOrder());
        out.aromatic = bond->IsAromatic();
        out.source = BondSource::PERCEIVED;
        model.bonds.push_back(out);
    }
}

/// Later models: one per further conformer of a multi-conformer molecule, the
/// same atoms with that conformer's coordinates; models are numbered 1..n.
void add_conformer_models(const OEChem::OEMCMolBase& mc, const Built& b, Structure& s) {
    const Model first = s.models.front();
    s.models.clear();
    int number = 0;
    for (OESystem::OEIter<const OEChem::OEConfBase> conf = mc.GetConfs(); conf; ++conf) {
        Model m = first;
        m.number = ++number;
        for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
            for (std::size_t ri = 0; ri < m.chains[ci].residues.size(); ++ri) {
                std::vector<Atom>& atoms = m.chains[ci].residues[ri].atoms;
                for (std::size_t ai = 0; ai < atoms.size(); ++ai) {
                    double xyz[3] = {0.0, 0.0, 0.0};
                    conf->GetCoords(b.by_ref[ci][ri][ai], xyz);
                    atoms[ai].xyz = {xyz[0], xyz[1], xyz[2]};
                }
            }
        }
        s.models.push_back(std::move(m));
    }
}

// --- connections ------------------------------------------------------------------------------

ConnPartner partner_of(const Model& m, const AtomRef& r) {
    const Chain& c = m.chains[r.chain];
    const Residue& res = c.residues[r.residue];
    const Atom& a = res.atoms[r.atom];
    ConnPartner p;
    p.res = {c.auth_id, res.seq_num, res.icode, res.name};
    p.atom = a.name;
    p.element = a.element;
    p.alt_loc = a.alt_loc;
    p.symmetry = "1555";
    return p;
}

/// Inter-residue bonds that are not backbone links, as `_struct_conn` lists
/// them: disulf between two SG atoms, metalc with a metal partner, else covale.
std::vector<Connection> bond_connections(const Model& m, const Built& b) {
    const OEChem::OEIsMetal is_metal;
    std::vector<Connection> out;
    for (const Bond& bond : m.bonds) {
        if (bond.a.chain == bond.b.chain && bond.a.residue == bond.b.residue) continue;
        if (is_polymer_link(m, bond.a, bond.b)) continue;
        const Atom& x = atom_at(m, bond.a);
        const Atom& y = atom_at(m, bond.b);
        // Two different alternate locations never coexist; Connect perception
        // on a molecule read with every alternate still bonds them.
        if (x.alt_loc != ' ' && y.alt_loc != ' ' && x.alt_loc != y.alt_loc) continue;
        const OEChem::OEAtomBase* ox = b.by_ref[bond.a.chain][bond.a.residue][bond.a.atom];
        const OEChem::OEAtomBase* oy = b.by_ref[bond.b.chain][bond.b.residue][bond.b.atom];
        Connection c;
        if (x.name == "SG" && y.name == "SG") {
            c.type = "disulf";
        } else if (is_metal(*ox) || is_metal(*oy)) {
            c.type = "metalc";
        } else {
            c.type = "covale";
        }
        c.p1 = partner_of(m, bond.a);
        c.p2 = partner_of(m, bond.b);
        const double dx = x.xyz.x - y.xyz.x, dy = x.xyz.y - y.xyz.y, dz = x.xyz.z - y.xyz.z;
        // wwPDB gives pdbx_dist_value to three decimals.
        c.distance = std::round(std::sqrt(dx * dx + dy * dy + dz * dz) * 1000.0) / 1000.0;
        out.push_back(std::move(c));
    }
    return out;
}

/// The connections of a molecule with neither PDB pairs nor an MMCIF block:
/// one per bond_connections entry, disulfides numbered in order. A molecule
/// with a header keeps exactly the header's connections (the PDB pairs win):
/// a bond its file did not list (a disulfide without SSBOND, a cap bonded
/// through CONECT) stays a bond of the model, which `_oeio_bond` carries,
/// and the file gains no SSBOND or LINK record for it.
void add_bond_connections(const std::vector<Connection>& bonds, Structure& s) {
    int disulf_serial = 0;
    for (const Connection& bond : bonds) {
        s.connections.push_back(bond);
        if (bond.type == "disulf") s.connections.back().serial = ++disulf_serial;
    }
}

// --- metadata ---------------------------------------------------------------------------------

bool is_polymer_entity(const Entity& e) { return lower(e.type) == "polymer"; }

/// Clears every modelled field of the mapped record families, so that a
/// family without pairs ends up empty (spec 7.1 pass 2). Entity ids, types,
/// subchains and source carriers, and non-polymer descriptions (which no PDB
/// record carries) stay.
void clear_mapped_families(Structure& s) {
    const std::string entry_id = s.meta.entry_id;
    const bool explicit_models = s.meta.model_numbers_explicit;
    // SEQRES read in pass 2 still renders under the names the block
    // recorded (spec 10.5).
    std::map<std::string, std::string> seqres_names = std::move(s.meta.seqres_names);
    s.meta = Metadata();
    s.meta.entry_id = entry_id;
    s.meta.model_numbers_explicit = explicit_models;
    s.meta.seqres_names = std::move(seqres_names);
    s.crystal = Crystal();
    for (Entity& e : s.entities) {
        e.compnd.clear();
        e.source.clear();
        e.sequence.clear();
        e.strand_ids.clear();
        // A polymer's description is its COMPND MOLECULE token.
        if (is_polymer_entity(e)) e.description.clear();
    }
    s.dbrefs.clear();
    s.seqadvs.clear();
    s.modres.clear();
    s.het_text.clear();
    s.het_atom_counts.clear();
    for (Component& c : s.components) {
        c.name.clear();
        c.synonyms.clear();
        c.formula.clear();
        c.formul_number = 0;
    }
    s.helices.clear();
    s.sheets.clear();
    s.connections.clear();
    s.cispeps.clear();
    s.sites.clear();
    s.assemblies.clear();
    s.operators.clear();
    s.missing_residues.clear();
    s.missing_atoms.clear();
}

/// Author chains of models[0] holding residues of entity \p id, in order.
std::vector<std::string> atom_chains(const Structure& s, const std::string& id) {
    std::vector<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.entity_id == id && std::find(out.begin(), out.end(), c.auth_id) == out.end())
                out.push_back(c.auth_id);
        }
    }
    return out;
}

/// Entity id -> author chains.
using EntityChains = std::map<std::string, std::vector<std::string>>;

/// The strand ids of a tokenless unsequenced polymer entity whose atom chains
/// the block recorded (spec 10.3): each chain of \p listed (the block's
/// pdbx_strand_id) that held no atoms when the block was written (not in
/// \p recorded) or still holds them (in \p now), in listed order, then each
/// chain of \p now that neither the block listed nor held the atoms when it
/// was written. A chain whose atoms moved away is dropped; an atomless
/// strand stays.
std::vector<std::string> strands_after_move(const std::vector<std::string>& listed,
                                            const std::vector<std::string>& recorded,
                                            const std::vector<std::string>& now) {
    const auto has = [](const std::vector<std::string>& v, const std::string& c) {
        return std::find(v.begin(), v.end(), c) != v.end();
    };
    std::vector<std::string> out;
    for (const std::string& c : listed) {
        if (!has(recorded, c) || has(now, c)) out.push_back(c);
    }
    for (const std::string& c : now) {
        if (!has(listed, c) && !has(recorded, c)) out.push_back(c);
    }
    return out;
}

/// Chain identifiers of the SEQRES records in \p pairs (PDB column 12; the
/// pair's value starts at column 7).
std::set<std::string> seqres_chains(const std::vector<PdbRecord>& pairs) {
    std::set<std::string> out;
    for (const PdbRecord& p : pairs) {
        if (trim_tag(p.first) != "SEQRES" || p.second.size() < 6) continue;
        out.insert(std::string(1, p.second[5]));
    }
    return out;
}

/// Author chains of models[0] holding a residue of any polymer entity.
std::set<std::string> polymer_atom_chains(const Structure& s) {
    std::set<std::string> polymers;
    for (const Entity& e : s.entities) {
        if (is_polymer_entity(e)) polymers.insert(e.id);
    }
    std::set<std::string> out;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (polymers.count(r.entity_id) != 0) out.insert(c.auth_id);
        }
    }
    return out;
}

/// The records of \p records tagged \p tag (COMPND or SOURCE), as logical records.
std::vector<std::string> logical_family(const std::vector<PdbRecord>& records, const std::string& tag) {
    std::vector<PdbRecord> family;
    for (const PdbRecord& r : records) {
        if (trim_tag(r.first) == tag) family.push_back(r);
    }
    return logical_pdb_records(family);
}

/// Gives \p s back the values its COMPND (\p is_compnd) or SOURCE family
/// carries, as the Structure read from the MMCIF block had them (\p block:
/// its entities, extra_rows and passthrough records), after pass 2 parsed
/// the family from PDB records equal to the ones that Structure renders.
///
/// PDB text has no escape for "; TOKEN: " inside a value, nor for a SYNONYM
/// name ending in ';', so parsing an unedited family can split a value the
/// block holds whole, or pass the family through verbatim. The values are
/// exactly those read_compnd_source writes (tokens, CHAIN lists, the
/// `_entity_name_com` rows), plus the polymer descriptions pass 2 cleared
/// because MOLECULE carries them, plus the family's passthrough records.
/// Strand ids come back for an entity with COMPND tokens; for a tokenless
/// entity only under the conditions the comment in the body gives, or by
/// strands_after_move when the block recorded its atom chains.
///
/// Entities are matched by id. An entity the block lacks came from the other,
/// edited family and keeps what pass 2 gave it; the caller ensures this
/// family gave it no tokens, so the family renders no block for it.
void restore_family(Structure& s, const Structure& block, bool is_compnd, const EntityChains& listed,
                    const EntityChains& recorded, std::set<std::string>& ruled) {
    for (Entity& e : s.entities) {
        const auto it = std::find_if(block.entities.begin(), block.entities.end(),
                                     [&e](const Entity& b) { return b.id == e.id; });
        if (it == block.entities.end()) continue;
        const Entity& b = *it;
        if (!is_compnd) {
            e.source = b.source;
            continue;
        }
        // Pass 2 cleared the description and strand ids whether or not the
        // family carried them. The description comes back either way: a
        // passthrough-only family (no tokens) renders nothing from it. Strand
        // ids are another matter without tokens, since then no CHAIN list
        // vouches for them: pass 2 took them from the chains holding the
        // entity's atoms and, for a sequenced entity, the SEQRES blocks that
        // matched those chains exactly or the listed atomless chains seeded
        // for them. The block's come back only while they still name every
        // such chain and, when SEQRES named them all, no other; otherwise the
        // caller moved or dropped a chain, and the block's list would write
        // it back.
        e.compnd = b.compnd;
        e.description = b.description;
        const auto named = [&b](const std::string& chain) {
            return std::find(b.strand_ids.begin(), b.strand_ids.end(), chain) != b.strand_ids.end();
        };
        const bool agrees = std::all_of(e.strand_ids.begin(), e.strand_ids.end(), named) &&
                            (e.sequence.empty() || e.strand_ids.size() == b.strand_ids.size());
        // A tokenless entity the block recorded takes the rule instead, from
        // the block's own list (spec 10.3), when it is still unsequenced after
        // pass 2: a SEQRES the caller added names its strands.
        const auto row = recorded.find(e.id);
        const auto list = listed.find(e.id);
        if (b.compnd.empty() && e.sequence.empty() && row != recorded.end() && list != listed.end()) {
            e.strand_ids = strands_after_move(list->second, row->second, atom_chains(s, e.id));
            ruled.insert(e.id);
        } else if (!b.compnd.empty() || agrees) {
            e.strand_ids = b.strand_ids;
        }
    }
    if (is_compnd) {
        // Nothing else in pass 2 touches extra_rows, so the block's name
        // categories go back where they were among the others.
        const auto is_name_com = [](const RawCategory& raw) { return lower(raw.name) == "_entity_name_com"; };
        s.extra_rows.erase(std::remove_if(s.extra_rows.begin(), s.extra_rows.end(), is_name_com), s.extra_rows.end());
        for (std::size_t c = 0; c < block.extra_rows.size(); ++c) {
            if (!is_name_com(block.extra_rows[c])) continue;
            const std::size_t at = std::min(c, s.extra_rows.size());
            s.extra_rows.insert(s.extra_rows.begin() + static_cast<std::ptrdiff_t>(at), block.extra_rows[c]);
        }
        // from_pdb_records decided this from the parsed family; the block's
        // MOLECULE tokens now decide it.
        s.meta.pdb_title_without_molecule = title_without_molecule(s);
    }
    // A family the codec could not reproduce passed through verbatim, and
    // typed again it would be written twice; the block's own passthrough
    // records of the family (free text, or lines beside the typed ones) take
    // the place of pass 2's, with their positions, so the family renders as
    // it did before pass 2.
    const std::string tag = is_compnd ? "COMPND" : "SOURCE";
    const auto position = [](const Structure& from, std::size_t i) {
        return i < from.extra_pdb_positions.size() ? from.extra_pdb_positions[i] : -1;
    };
    std::vector<PdbRecord> records;
    std::vector<int> positions;
    for (std::size_t i = 0; i < s.extra_pdb_records.size(); ++i) {
        if (trim_tag(s.extra_pdb_records[i].first) == tag) continue;
        records.push_back(std::move(s.extra_pdb_records[i]));
        positions.push_back(position(s, i));
    }
    for (std::size_t i = 0; i < block.extra_pdb_records.size(); ++i) {
        if (trim_tag(block.extra_pdb_records[i].first) != tag) continue;
        records.push_back(block.extra_pdb_records[i]);
        positions.push_back(position(block, i));
    }
    s.extra_pdb_records = std::move(records);
    s.extra_pdb_positions = std::move(positions);
}

// --- label ids --------------------------------------------------------------------------------

/// gemmi's subchain naming: A..Z, then AA, BA, ..., ZA, AB, ... (first letter fastest).
std::string asym_name(std::size_t n) {
    std::string out;
    for (;;) {
        out += static_cast<char>('A' + n % 26);
        if (n < 26) break;
        n = n / 26 - 1;
    }
    return out;
}

/// Positions of \p res in \p seq (1-based), or empty when the author names do
/// not appear in order. Author numbering is tried first, as a constant
/// offset; otherwise each residue takes the next matching position.
std::vector<int> align_to_sequence(const std::vector<Residue*>& res, const std::vector<std::string>& seq) {
    const int n = static_cast<int>(seq.size());
    const bool icodes = std::any_of(res.begin(), res.end(), [](const Residue* r) { return r->icode != ' '; });
    if (!icodes) {
        for (int p = 0; p < n; ++p) {
            if (seq[static_cast<std::size_t>(p)] != res[0]->name) continue;
            const int offset = res[0]->seq_num - (p + 1);
            std::vector<int> out;
            for (const Residue* r : res) {
                const int label = r->seq_num - offset;
                if (label < 1 || label > n || seq[static_cast<std::size_t>(label - 1)] != r->name ||
                    (!out.empty() && label <= out.back())) {
                    break;
                }
                out.push_back(label);
            }
            if (out.size() == res.size()) return out;
        }
    }
    std::vector<int> out;
    int next = 0;
    for (const Residue* r : res) {
        while (next < n && seq[static_cast<std::size_t>(next)] != r->name) ++next;
        if (next == n) return {};
        out.push_back(++next);
    }
    return out;
}

Entity& find_or_add_entity(Structure& s, const std::string& id) {
    for (Entity& e : s.entities) {
        if (e.id == id) return e;
    }
    s.entities.emplace_back();
    s.entities.back().id = id;
    return s.entities.back();
}

const char* entity_type(Kind k) {
    switch (k) {
        case Kind::POLYMER: return "polymer";
        case Kind::WATER: return "water";
        case Kind::NON_POLYMER: break;
    }
    return "non-polymer";
}

void note_entity(Structure& s, const std::string& id, Kind kind, const std::string& chain,
                 const std::string& asym) {
    Entity& e = find_or_add_entity(s, id);
    if (e.type.empty()) e.type = entity_type(kind);
    if (kind == Kind::POLYMER && std::find(e.strand_ids.begin(), e.strand_ids.end(), chain) == e.strand_ids.end())
        e.strand_ids.push_back(chain);
    if (!asym.empty() && std::find(e.subchains.begin(), e.subchains.end(), asym) == e.subchains.end())
        e.subchains.push_back(asym);
}

/// Before label ids are derived again for a molecule whose MMCIF block came
/// from derived ones: the subchain lists, and the non-polymer and water
/// entities that hold nothing but what that derivation made (id, type,
/// subchains). Unedited residues then get the same label ids as before, and
/// edited ones the ids a fresh derivation gives, without stale entities.
void drop_derived_entity_records(Structure& s) {
    for (Entity& e : s.entities) e.subchains.clear();
    s.entities.erase(std::remove_if(s.entities.begin(), s.entities.end(),
                                    [](const Entity& e) {
                                        const std::string type = lower(e.type);
                                        return (type == "non-polymer" || type == "water") && e.description.empty() &&
                                               e.compnd.empty() && e.source.empty() && e.sequence.empty() &&
                                               e.polymer_type.empty() && e.strand_ids.empty();
                                    }),
                     s.entities.end());
}

/// One derived subchain: its residues, kind and author chain.
struct Unit {
    std::string asym;
    Kind kind = Kind::POLYMER;
    std::string chain;
    std::vector<Residue*> residues;
};

/// Spec 7.1 label ids for the residues of models[0] whose molecule carries
/// none: a new subchain at each change of author chain, segment or polymer
/// status, one per non-polymer residue, one for the waters of an author
/// chain; polymer entities from the header's chain lists, else by sequence
/// identity, non-polymers by name, waters together; label_seq_id aligned to
/// the entity sequence when it has one, else 1..n. Residues whose molecule
/// carries label ids, or every residue with \p keep, only get an entity
/// record when they lack one. A non-polymer residue whose name
/// \p component_entities maps to a non-polymer entity of \p s takes that
/// entity, so a ligand its MMCIF block names keeps its entity id. A derived
/// subchain that \p subchain_entities lists takes the entity it names
/// before any of those rules.
///
/// What it reads: models[0]'s chains (their author ids and boundaries) and
/// residues in order with name, number, insertion code and segment; the
/// residue kinds (HETATM flag, water names, backbone bonds); the entities
/// (ids, types, chain lists and sequences) already in \p s; and the two
/// maps.
void assign_label_ids(Structure& s, const Built& b, bool keep = false,
                      const std::map<std::string, std::string>& component_entities = {},
                      const std::map<std::string, std::string>& subchain_entities = {}) {
    Model& m = s.models[0];
    const auto labelled = [&](std::size_t ci, std::size_t ri) { return keep || b.labelled[ci][ri]; };
    std::set<std::string> used_asym, used_entity;
    for (const Entity& e : s.entities) used_entity.insert(e.id);
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < m.chains[ci].residues.size(); ++ri) {
            if (!labelled(ci, ri)) continue;
            used_asym.insert(m.chains[ci].residues[ri].label_asym_id);
            used_entity.insert(m.chains[ci].residues[ri].entity_id);
        }
    }
    std::size_t asym_counter = 0;
    const auto new_asym = [&]() {
        std::string name;
        do name = asym_name(asym_counter++);
        while (used_asym.count(name) != 0);
        used_asym.insert(name);
        return name;
    };
    int entity_counter = 1;
    const auto new_entity = [&]() {
        while (used_entity.count(std::to_string(entity_counter)) != 0) ++entity_counter;
        const std::string id = std::to_string(entity_counter);
        used_entity.insert(id);
        return id;
    };

    std::vector<Unit> units;
    std::map<std::string, std::size_t> water_unit;  // author chain -> unit
    bool polymer_open = false;                      // the previous residue continues a polymer unit
    std::size_t open_chain = 0;
    int open_segment = 0;
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        Chain& chain = m.chains[ci];
        for (std::size_t ri = 0; ri < chain.residues.size(); ++ri) {
            Residue& r = chain.residues[ri];
            const Kind kind = b.kind[ci][ri];
            if (labelled(ci, ri)) {
                polymer_open = false;
                continue;
            }
            if (kind == Kind::POLYMER) {
                if (!(polymer_open && open_chain == ci && open_segment == r.segment)) {
                    units.push_back({new_asym(), kind, chain.auth_id, {}});
                }
                units.back().residues.push_back(&r);
                polymer_open = true;
                open_chain = ci;
                open_segment = r.segment;
                continue;
            }
            polymer_open = false;
            if (kind == Kind::WATER) {
                const auto it = water_unit.find(chain.auth_id);
                if (it != water_unit.end()) {
                    units[it->second].residues.push_back(&r);
                    continue;
                }
                water_unit.emplace(chain.auth_id, units.size());
            }
            units.push_back({new_asym(), kind, chain.auth_id, {&r}});
        }
    }

    std::map<std::vector<std::string>, std::string> by_sequence;
    std::map<std::string, std::string> by_name;
    // The ids are in used_entity already (it holds every id of s.entities),
    // so new_entity() never hands them out again.
    for (const auto& [component, id] : component_entities) {
        const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                    [&id = id](const Entity& x) { return x.id == id; });
        if (e != s.entities.end() && lower(e->type) == "non-polymer") by_name.emplace(component, id);
    }
    std::string water_entity;
    for (const Entity& e : s.entities) {
        if (lower(e.type) == "water" && water_entity.empty()) water_entity = e.id;
    }
    for (Unit& u : units) {
        std::string id;
        const auto listed = subchain_entities.find(u.asym);
        if (listed != subchain_entities.end()) {
            id = listed->second;
        } else if (u.kind == Kind::POLYMER) {
            for (const Entity& e : s.entities) {
                const bool polymer = e.type.empty() || is_polymer_entity(e);
                if (polymer && std::find(e.strand_ids.begin(), e.strand_ids.end(), u.chain) != e.strand_ids.end()) {
                    id = e.id;
                    break;
                }
            }
            if (id.empty()) {
                std::vector<std::string> names;
                for (const Residue* r : u.residues) names.push_back(r->name);
                auto it = by_sequence.find(names);
                if (it == by_sequence.end()) it = by_sequence.emplace(names, new_entity()).first;
                id = it->second;
            }
        } else if (u.kind == Kind::WATER) {
            if (water_entity.empty()) water_entity = new_entity();
            id = water_entity;
        } else {
            auto it = by_name.find(u.residues.front()->name);
            if (it == by_name.end()) it = by_name.emplace(u.residues.front()->name, new_entity()).first;
            id = it->second;
        }
        note_entity(s, id, u.kind, u.chain, u.asym);
        for (Residue* r : u.residues) {
            r->label_asym_id = u.asym;
            r->entity_id = id;
            r->label_seq_id.reset();
        }
    }

    for (Unit& u : units) {
        if (u.kind != Kind::POLYMER) continue;
        std::vector<int> positions;
        for (const Entity& e : s.entities) {
            if (e.id == u.residues.front()->entity_id && !e.sequence.empty()) {
                positions = align_to_sequence(u.residues, e.sequence);
            }
        }
        for (std::size_t i = 0; i < u.residues.size(); ++i) {
            u.residues[i]->label_seq_id = positions.empty() ? static_cast<int>(i) + 1 : positions[i];
        }
    }

    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < m.chains[ci].residues.size(); ++ri) {
            if (!labelled(ci, ri)) continue;
            const Residue& r = m.chains[ci].residues[ri];
            note_entity(s, r.entity_id, b.kind[ci][ri], m.chains[ci].auth_id, r.label_asym_id);
        }
    }
}

void clear_label_ids(Model& m) {
    for (Chain& c : m.chains) {
        for (Residue& r : c.residues) {
            r.label_asym_id.clear();
            r.entity_id.clear();
            r.label_seq_id.reset();
        }
    }
}

/// Puts on the residues of \p models[0], which carry none, the label ids
/// from_oemol derives for a molecule without an MMCIF block, from its
/// residues, bonds and PDB \p pairs, and returns their label_fingerprint.
/// from_pdb_records reads only models[0], for the chains SEQRES belongs to
/// and the HET counts.
std::string label_from_pairs(const std::vector<PdbRecord>& pairs, const Built& b, std::vector<Model>& models) {
    Structure derived;
    derived.models = std::move(models);
    from_pdb_records(pairs, derived);
    assign_label_ids(derived, b);
    models = std::move(derived.models);
    return label_fingerprint(models[0]);
}

/// Puts on the residues of \p models[0], which carry none, the label ids
/// the molecule's MMCIF block holds for them, and returns their
/// label_fingerprint. \p entities are read from that block against those
/// residues. Subchains are derived as always; each takes the entity whose
/// `_struct_asym` rows list it, and label_seq_id follows that entity's
/// sequence. The entity ids are looked up rather than derived again: a
/// block written from derived label ids holds the entities they made, which
/// would reserve their own ids, and without label ids on the residues it
/// ties a derived polymer entity to its chain only through its subchains.
/// Unedited residues thus get their label ids back, while an edited
/// residue, bond or segment moves the subchains and an edited entity
/// sequence the sequence ids, either of which changes the fingerprint.
std::string label_from_block(const std::vector<Entity>& entities, const Built& b, std::vector<Model>& models) {
    std::map<std::string, std::string> subchain_entities;
    for (const Entity& e : entities) {
        for (const std::string& sc : e.subchains) subchain_entities.emplace(sc, e.id);
    }
    Structure derived;
    derived.entities = entities;
    derived.models = std::move(models);
    assign_label_ids(derived, b, false, {}, subchain_entities);
    models = std::move(derived.models);
    return label_fingerprint(models[0]);
}

/// Puts back on the residues of \p s.models[0], which carry none, the label
/// ids \p fingerprint records, with \p s read again from \p parsed against
/// them, when the molecule still derives them: label_from_block gives them,
/// and the molecule's PDB \p pairs say nothing that block does not, so pass 2
/// would not replace the entity metadata they were derived from. Otherwise
/// \p s keeps its metadata as read and its residues no label ids.
/// derives_label_ids and from_oemol share this one rule, so label ids stay
/// off a molecule exactly when from_oemol puts them back.
bool rederive_label_ids(const ParsedMetadata& parsed, const std::vector<PdbRecord>& pairs,
                        const std::string& fingerprint, const Built& b, Structure& s) {
    if (fingerprint.empty() || s.models[0].chains.empty()) return false;
    if (label_from_block(s.entities, b, s.models) == fingerprint) {
        Structure relabelled;
        relabelled.models = std::move(s.models);
        parsed.read_into(relabelled);
        // SEQRES or COMPND pairs edited after to_oemol: the block's
        // labels_derived no longer covers the metadata from_oemol installs.
        if (pairs.empty() || logical_pdb_records(pairs) == logical_pdb_records(to_pdb_records(relabelled))) {
            s = std::move(relabelled);
            return true;
        }
        s.models = std::move(relabelled.models);
    }
    clear_label_ids(s.models[0]);
    return false;
}

/// The entries of \p components whose entity \p s describes: the kept
/// non-polymer entities a fresh derivation reuses (spec 10.1).
std::map<std::string, std::string> described_components(const Structure& s,
                                                        const std::map<std::string, std::string>& components) {
    std::map<std::string, std::string> out;
    for (const auto& [component, id] : components) {
        const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                    [&id = id](const Entity& x) { return x.id == id; });
        if (e != s.entities.end() && !e->description.empty()) out.emplace(component, id);
    }
    return out;
}

/// The PDB pairs of \p mol, with the COMPND repair from_oemol applies.
std::vector<PdbRecord> molecule_pairs(const OEChem::OEMolBase& mol) {
    std::vector<PdbRecord> pairs;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        pairs.emplace_back(p->GetTag(), p->GetValue());
    return repair_oechem_compnd(std::move(pairs));
}

bool any_labelled(const Built& b) {
    return std::any_of(b.labelled.begin(), b.labelled.end(), [](const std::vector<bool>& c) {
        return std::find(c.begin(), c.end(), true) != c.end();
    });
}

/// True when no polymer residue lacks label ids. The strand rule and the
/// pass-2 seed need to know which polymer entity each polymer residue belongs
/// to; an unlabelled ligand or water never reaches the chains they read
/// (spec 10.4). classify decides each residue's kind before entity ids exist.
/// Vacuously true with no polymer residues.
bool polymer_labelled(const Built& b) {
    for (std::size_t ci = 0; ci < b.kind.size(); ++ci) {
        for (std::size_t ri = 0; ri < b.kind[ci].size(); ++ri) {
            if (b.kind[ci][ri] == Kind::POLYMER && !b.labelled[ci][ri]) return false;
        }
    }
    return true;
}

// --- components -------------------------------------------------------------------------------

/// A residue's chemistry: atoms with elements and charges, intra-residue bonds
/// with orders. `key` is the sorted form residues are compared by; the
/// template keeps the first instance's atom and bond order.
struct Signature {
    std::vector<std::tuple<std::string, std::string, int>> atoms;
    std::vector<std::tuple<std::string, std::string, int, bool>> bonds;
    bool operator==(const Signature& o) const { return atoms == o.atoms && bonds == o.bonds; }
};

struct Template {
    Signature key;
    std::vector<ComponentAtom> atoms;
    std::vector<ComponentBond> bonds;
};

/// Templates of every residue of models[0], [chain][residue].
std::vector<std::vector<Template>> residue_templates(const Model& m) {
    std::vector<std::vector<Template>> out(m.chains.size());
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (const Residue& r : m.chains[ci].residues) {
            Template t;
            std::set<std::string> seen;
            // Alternate locations repeat a name; the template holds it once.
            for (const Atom& a : r.atoms) {
                if (!seen.insert(a.name).second) continue;
                t.atoms.push_back({a.name, a.element, a.charge.value_or(0)});
                t.key.atoms.emplace_back(a.name, a.element, a.charge.value_or(0));
            }
            out[ci].push_back(std::move(t));
        }
    }
    std::vector<std::vector<std::set<std::pair<std::string, std::string>>>> seen(m.chains.size());
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) seen[ci].resize(m.chains[ci].residues.size());
    for (const Bond& bond : m.bonds) {
        if (bond.a.chain != bond.b.chain || bond.a.residue != bond.b.residue) continue;
        std::string x = atom_at(m, bond.a).name, y = atom_at(m, bond.b).name;
        if (x == y) continue;
        if (y < x) std::swap(x, y);
        if (!seen[bond.a.chain][bond.a.residue].insert({x, y}).second) continue;
        Template& t = out[bond.a.chain][bond.a.residue];
        t.bonds.push_back({atom_at(m, bond.a).name, atom_at(m, bond.b).name, bond.order, bond.aromatic});
        t.key.bonds.emplace_back(x, y, bond.order, bond.aromatic);
    }
    for (auto& chain : out) {
        for (Template& t : chain) {
            std::sort(t.key.atoms.begin(), t.key.atoms.end());
            std::sort(t.key.bonds.begin(), t.key.bonds.end());
        }
    }
    return out;
}

/// A residue that keeps its auth name: one of a polymer or branched (glycan)
/// entity, or, when its entity has no type, one that classify() found
/// polymer. OEChem's PDB reader gives no entity types and a glycan is HETATM
/// with no backbone link, so PDB-read glycans are non-polymers.
bool keeps_auth_name(const Structure& s, const Residue& r, Kind kind) {
    for (const Entity& e : s.entities) {
        if (e.id == r.entity_id && !e.type.empty()) return is_polymer_entity(e) || lower(e.type) == "branched";
    }
    return kind == Kind::POLYMER;
}

Component& find_or_add_component(Structure& s, const std::string& id) {
    for (Component& c : s.components) {
        if (c.id == id) return c;
    }
    s.components.emplace_back();
    s.components.back().id = id;
    return s.components.back();
}

/// The label id a polymer residue \p r keeps: the sequence entry at its label
/// position when the recorded SEQRES names map that entry to \p r's name, so
/// the residue was not renamed since the molecule was written and takes its
/// label variant back (ALA1, HIS; spec 10.6, Decision 32); \p r's name
/// otherwise, as Decision 10 has it (edited residues, molecules without
/// recorded names).
std::string restored_label_id(const Structure& s, const Residue& r) {
    if (s.meta.seqres_names.empty() || r.entity_id.empty() || !r.label_seq_id) return r.name;
    const auto e = std::find_if(s.entities.begin(), s.entities.end(),
                                [&r](const Entity& x) { return x.id == r.entity_id; });
    if (e == s.entities.end()) return r.name;
    const int n = *r.label_seq_id;
    if (n < 1 || n > static_cast<int>(e->sequence.size())) return r.name;
    const std::string& entry = e->sequence[static_cast<std::size_t>(n - 1)];
    if (entry == r.name) return r.name;
    const auto recorded = s.meta.seqres_names.find(entry);
    return recorded != s.meta.seqres_names.end() && recorded->second == r.name ? entry : r.name;
}

/// The sorted signature of a header component's template, or nothing when
/// it has none or an atom lacks a charge (a wwPDB template, never one that
/// from_oemol wrote).
std::optional<Signature> template_signature(const Component& c) {
    if (!c.has_template) return std::nullopt;
    Signature out;
    for (const ComponentAtom& a : c.atoms) {
        if (!a.charge) return std::nullopt;
        out.atoms.emplace_back(a.name, upper(a.element), *a.charge);
    }
    for (const ComponentBond& b : c.bonds) {
        std::string x = b.atom1, y = b.atom2;
        if (y < x) std::swap(x, y);
        out.bonds.emplace_back(x, y, b.order, b.aromatic);
    }
    std::sort(out.atoms.begin(), out.atoms.end());
    std::sort(out.bonds.begin(), out.bonds.end());
    return out;
}

/// Whether a variant with signature \p key may take \p id: no header
/// component has that id, or the one that does already holds this very
/// template (a variant from_oemol wrote earlier, back through the block), so
/// taking it overwrites nothing.
bool free_for(const Structure& s, const std::string& id, const Signature& key) {
    for (const Component& c : s.components) {
        if (c.id != id) continue;
        const std::optional<Signature> existing = template_signature(c);
        return existing && *existing == key;
    }
    return true;
}

/// Decision 10: polymer and branched residues keep their auth name as
/// label_comp_id, so termini and edited residues are not renamed, and their
/// components keep whatever template the header supplied (none from the
/// molecule, whose per-instance chemistry rides in Model::bonds and the atom
/// charges). A non-polymer residue whose name such a residue also uses (a
/// free GLU next to protein GLU) is treated the same way, so written files
/// keep the standard name other tools expect. The exception (spec 10.6,
/// Decision 32): a polymer residue that was not renamed since the molecule
/// was written takes its sequence entry back as label_comp_id when the
/// recorded SEQRES names vouch for it (restored_label_id), so the written
/// _atom_site agrees with _entity_poly_seq.
///
/// Other non-polymer residues get spec 7.1 component variants: per auth
/// name, each new signature in order of first appearance; the first keeps
/// the name, a later one the name plus the smallest k >= 1 giving neither a
/// residue's auth name, an allocated id, nor a header component id (unless
/// free_for finds that component already holds the same template). Their
/// templates replace those of
/// the header, since the molecule is their authority, and carry a charge on
/// every atom so they drive to_oemol.
void assign_components(Structure& s, const Built& b) {
    Model& m = s.models[0];
    const std::vector<std::vector<Template>> templates = residue_templates(m);
    std::set<std::string> auth_names, polymer_names, allocated;
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < m.chains[ci].residues.size(); ++ri) {
            const Residue& r = m.chains[ci].residues[ri];
            auth_names.insert(r.name);
            if (keeps_auth_name(s, r, b.kind[ci][ri])) polymer_names.insert(r.name);
        }
    }

    struct Allocation {
        std::string name, id;
        const Template* tmpl;
    };
    std::vector<Allocation> allocations;
    std::map<std::string, std::vector<std::size_t>> by_name;
    for (std::size_t ci = 0; ci < m.chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < m.chains[ci].residues.size(); ++ri) {
            Residue& r = m.chains[ci].residues[ri];
            if (polymer_names.count(r.name) != 0) {
                // Only a residue that itself keeps its name can take a label
                // variant back; one admitted by sharing a polymer's name keeps
                // the name (spec 10.6).
                r.label_comp_id =
                    keeps_auth_name(s, r, b.kind[ci][ri]) ? restored_label_id(s, r) : r.name;
                find_or_add_component(s, r.label_comp_id);
                continue;
            }
            const Template& t = templates[ci][ri];
            std::vector<std::size_t>& variants = by_name[r.name];
            const auto found = std::find_if(variants.begin(), variants.end(), [&](std::size_t i) {
                return allocations[i].tmpl->key == t.key;
            });
            if (found != variants.end()) {
                r.label_comp_id = allocations[*found].id;
                continue;
            }
            std::string id = r.name;
            if (!variants.empty()) {
                int k = 1;
                while (auth_names.count(r.name + std::to_string(k)) != 0 ||
                       allocated.count(r.name + std::to_string(k)) != 0 ||
                       !free_for(s, r.name + std::to_string(k), t.key)) {
                    ++k;
                }
                id = r.name + std::to_string(k);
            }
            allocated.insert(id);
            variants.push_back(allocations.size());
            allocations.push_back({r.name, id, &t});
            r.label_comp_id = id;
        }
    }

    for (const Allocation& a : allocations) {
        auto it = std::find_if(s.components.begin(), s.components.end(),
                               [&](const Component& c) { return c.id == a.id; });
        if (it == s.components.end()) {
            Component c;
            c.id = a.id;
            // A variant shares the chemical identity of its auth name. One the
            // block brought back keeps its own row, nameless or not.
            const auto base = std::find_if(s.components.begin(), s.components.end(),
                                           [&](const Component& x) { return x.id == a.name; });
            if (base != s.components.end()) {
                c.name = base->name;
                c.type = base->type;
                c.synonyms = base->synonyms;
            }
            s.components.push_back(std::move(c));
            it = s.components.end() - 1;
        }
        it->has_template = true;
        it->atoms = a.tmpl->atoms;
        it->bonds = a.tmpl->bonds;
    }
}

/// Later models share the residues of models[0], so they take its label ids.
void copy_labels_to_later_models(Structure& s) {
    const Model& first = s.models[0];
    for (std::size_t mi = 1; mi < s.models.size(); ++mi) {
        for (std::size_t ci = 0; ci < first.chains.size(); ++ci) {
            for (std::size_t ri = 0; ri < first.chains[ci].residues.size(); ++ri) {
                const Residue& from = first.chains[ci].residues[ri];
                Residue& to = s.models[mi].chains[ci].residues[ri];
                to.label_asym_id = from.label_asym_id;
                to.label_seq_id = from.label_seq_id;
                to.label_comp_id = from.label_comp_id;
                to.entity_id = from.entity_id;
            }
        }
    }
}

}  // namespace

bool derives_label_ids(const OEChem::OEMolBase& mol, const std::string& fingerprint) {
    Structure s;
    s.models.emplace_back();
    Built built = build_first_model(mol, s.models[0]);
    add_bonds(mol, built, s.models[0]);
    classify(s.models[0], built);
    if (any_labelled(built) || s.models[0].chains.empty()) return false;
    if (!OEChem::OEHasMMCIFData(mol)) return label_from_pairs(molecule_pairs(mol), built, s.models) == fingerprint;
    // The same decision as from_oemol's, from the block read against the
    // unlabelled residues. Of that read, rederive_label_ids uses only the
    // entities (the rest of s is dropped here), so they are read alone.
    const ParsedMetadata parsed(std::string(OEChem::OEGetMMCIFData(mol)));
    parsed.read_entities_into(s);
    return rederive_label_ids(parsed, molecule_pairs(mol), fingerprint, built, s);
}

Structure from_oemol(const OEChem::OEMolBase& mol) {
    Structure s;
    s.models.emplace_back();
    Built built = build_first_model(mol, s.models[0]);
    add_bonds(mol, built, s.models[0]);
    classify(s.models[0], built);
    const std::vector<Connection> bonded = bond_connections(s.models[0], built);
    s.models[0].number = std::max(built.model_number, 1);

    const auto* mc = dynamic_cast<const OEChem::OEMCMolBase*>(&mol);
    if (mc != nullptr && mc->NumConfs() > 1) add_conformer_models(*mc, built, s);

    // Pass 1: the MMCIF block. It resolves residues against models[0], so the
    // atoms and the molecule's own label ids are in place first. Parsed once:
    // the re-derive path below reads it a second time.
    const bool has_block = OEChem::OEHasMMCIFData(mol);
    std::optional<ParsedMetadata> parsed;
    if (has_block) parsed.emplace(std::string(OEChem::OEGetMMCIFData(mol)));
    if (parsed) parsed->read_into(s);
    // The block's strand lists of tokenless polymer entities, before anything
    // below changes them, and the atom chains the block recorded for the
    // unsequenced ones (spec 10.3). A recorded entity gets its strand ids from
    // the rule now, so the result does not depend on whether pass 2 runs,
    // unless pass 2 re-parses an edited COMPND family (the entity then keeps
    // the pass-2 seed).
    const bool unlabelled = !any_labelled(built);
    EntityChains listed;
    EntityChains recorded;
    // Entities whose strand ids the rule decided, in pass 1 or restore_family.
    std::set<std::string> ruled;
    // The rule counts an entity's atom chains, which needs every polymer
    // residue's entity membership: a molecule with any polymer residue lacking
    // label ids keeps the earlier behaviour, as a block without the category
    // does. The pass-2 seed below needs the same membership to tell atomless
    // chains apart.
    const bool polymers_labelled = polymer_labelled(built);
    if (parsed && polymers_labelled) recorded = parsed->entity_atom_chains();
    for (Entity& e : s.entities) {
        if (!is_polymer_entity(e) || !e.compnd.empty()) continue;
        listed[e.id] = e.strand_ids;
        const auto row = recorded.find(e.id);
        if (e.sequence.empty() && row != recorded.end()) {
            e.strand_ids = strands_after_move(e.strand_ids, row->second, atom_chains(s, e.id));
            ruled.insert(e.id);
        }
    }
    std::map<std::string, std::string> components;
    if (parsed) components = parsed->nonpoly_components();
    const std::vector<PdbRecord> pairs = molecule_pairs(mol);
    // to_oemol left off label ids from_oemol had derived, and the molecule
    // with its block still derives them (the block's labels_derived, which
    // only a block carries): they are the residues' label ids again, with
    // the block read again against them. Decided before pass 2, which clears
    // the flag with the rest of the metadata, and only when pass 2 would not
    // run (rederive_label_ids).
    const bool rederived = unlabelled && parsed && rederive_label_ids(*parsed, pairs, s.meta.labels_derived, built, s);
    // A block with labels_derived that the molecule no longer derives: its
    // residues or PDB pairs were edited after to_oemol, and get a fresh
    // derivation.
    const bool stale = unlabelled && !s.meta.labels_derived.empty() && !rederived;

    // The names the block's SEQRES pairs were rendered with, for SEQRES
    // rendering from here on (spec 10.5). Set after rederive_label_ids, which
    // can replace s.
    if (parsed) s.meta.seqres_names = parsed->seqres_names();

    // Pass 2: the PDB pairs win for every mapped family, but only when they
    // say something the block does not, so an unedited mmCIF -> OEMol ->
    // mmCIF keeps the block's letter case, row ids and extra items.
    // Rederived label ids already imply it does not run.
    std::vector<PdbRecord> block_records;
    if (!rederived && !pairs.empty() && has_block) block_records = to_pdb_records(s);
    const bool pass2 = !rederived && !pairs.empty() &&
                       (!has_block || logical_pdb_records(pairs) != logical_pdb_records(block_records));
    if (pass2) {
        // An unedited COMPND or SOURCE family keeps the block's values
        // (restore_family), decided against the Structure the block gave.
        const bool keep_compnd =
            has_block && logical_family(pairs, "COMPND") == logical_family(block_records, "COMPND");
        const bool keep_source =
            has_block && logical_family(pairs, "SOURCE") == logical_family(block_records, "SOURCE");
        // Only what restore_family reads, so the atoms are not copied.
        Structure block;
        if (keep_compnd || keep_source) {
            block.entities = s.entities;
            block.extra_rows = s.extra_rows;
            block.extra_pdb_records = s.extra_pdb_records;
            block.extra_pdb_positions = s.extra_pdb_positions;
        }
        // The block's sequences, which clear_mapped_families drops, let SEQRES
        // split a chain several entities list when it is unedited (spec 10.4).
        SequenceHints hints;
        for (const Entity& e : s.entities) {
            if (!e.sequence.empty()) hints.emplace(e.id, e.sequence);
        }
        clear_mapped_families(s);
        // Without COMPND CHAIN lists, SEQRES finds its entity through the
        // chains whose atoms belong to it and, for a tokenless entity, through
        // the chains the block listed for it that hold no polymer atoms but
        // still have a SEQRES block: without them a sequence on an atomless
        // strand would find no entity (spec 10.3). A chain dropped from SEQRES
        // is not seeded, so it stays dropped. The extra seed applies only to
        // a molecule whose polymer residues all carry label ids: until label
        // ids are derived again, atom_chains finds no atoms for unlabelled
        // residues, so every listed chain would look atomless.
        std::set<std::string> sequenced;
        std::set<std::string> occupied;
        // The seed replaces the strand ids pass 1 ruled.
        ruled.clear();
        if (polymers_labelled) {
            sequenced = seqres_chains(pairs);
            occupied = polymer_atom_chains(s);
        }
        for (Entity& e : s.entities) {
            if (!is_polymer_entity(e)) continue;
            std::vector<std::string> seed = atom_chains(s, e.id);
            const auto list = listed.find(e.id);
            if (polymers_labelled && list != listed.end()) {
                for (const std::string& c : list->second) {
                    if (occupied.count(c) == 0 && sequenced.count(c) != 0 &&
                        std::find(seed.begin(), seed.end(), c) == seed.end())
                        seed.push_back(c);
                }
            }
            e.strand_ids = seed;
        }
        from_pdb_records(pairs, s, hints);
        // Entities the block lacks come from what pass 2 edited (the other
        // family, SEQRES) and keep their values. An unedited family gives one
        // of them tokens only by decoding passthrough text the block held;
        // the block has no typed value to restore over that, and restoring
        // its passthrough as well would render the family twice, so such a
        // family keeps what pass 2 parsed.
        const auto restorable = [&s, &block](bool is_compnd) {
            return std::none_of(s.entities.begin(), s.entities.end(), [&block, is_compnd](const Entity& e) {
                return !(is_compnd ? e.compnd : e.source).empty() &&
                       std::none_of(block.entities.begin(), block.entities.end(),
                                    [&e](const Entity& b) { return b.id == e.id; });
            });
        };
        if (keep_compnd && restorable(true)) restore_family(s, block, true, listed, recorded, ruled);
        if (keep_source && restorable(false)) restore_family(s, block, false, listed, recorded, ruled);
    }

    if (stale) drop_derived_entity_records(s);
    // assign_label_ids adds every polymer chain with atoms to its entity's
    // strand ids; the snapshot covers exactly the entities the rule ran for
    // (pass 1 or restore_family), which must not regain a chain it left out.
    EntityChains decided;
    for (const Entity& e : s.entities) {
        if (ruled.count(e.id) != 0) decided[e.id] = e.strand_ids;
    }
    // Rederived label ids are final: deriving them again from the block's
    // entities could differ (a described derived entity reserves its id).
    assign_label_ids(s, built, rederived, described_components(s, components));
    for (Entity& e : s.entities) {
        const auto d = decided.find(e.id);
        if (d != decided.end()) e.strand_ids = d->second;
    }
    assign_components(s, built);
    copy_labels_to_later_models(s);
    if (pairs.empty() && !has_block) add_bond_connections(bonded, s);
    s.meta.model_numbers_explicit = built.any_model_number;
    // Decided from the molecule alone, so a caller who gives a headerless
    // record a title or pairs clears the flag on the next conversion.
    s.meta.headerless = std::string(mol.GetTitle()).empty() && pairs.empty() && !has_block;
    // The molecule's title wins over one its block carried; the writer
    // decides, with its block name, whether the reader would derive it.
    s.meta.molecule_title.reset();
    if (!s.meta.headerless) s.meta.molecule_title = std::string(mol.GetTitle());
    // Label ids the molecule carries (an mmCIF read, or ones to_oemol set
    // again after an edit) are the source's, and a fingerprint its MMCIF
    // block brought along no longer applies. Derived ones are vouched for,
    // with or without the block's entities: the block this Structure writes
    // derives them again (derives_label_ids).
    s.meta.labels_derived =
        unlabelled && !s.models[0].chains.empty() ? label_fingerprint(s.models[0]) : std::string();
    if (pass2) drop_unwritten_extra_items(s);
    return s;
}

}  // namespace structure
}  // namespace oeio
