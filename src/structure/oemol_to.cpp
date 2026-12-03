/// \file oemol_to.cpp
/// \brief Structure -> OEMol (spec 5.4 topology, 5.5 residue data and metadata).

#include "oeio/structure/oemol_bridge.h"

#include <oebio.h>
#include <oechem.h>

#include <algorithm>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "mmcif_carriers.h"
#include "oeio/exceptions.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/pdb_records.h"
#include "oemol_internal.h"
#include "pdb_format.h"

namespace oeio {
namespace structure {

namespace {

namespace F = OEChem::OEIFlavor::MMCIF;

/// Lookup key for a connection partner; '\x1f' cannot occur in CIF values.
std::string partner_key(const std::string& chain, int seq_num, char icode,
                        const std::string& res_name, const std::string& atom_name, char alt_loc) {
    std::string k = chain;
    k += '\x1f';
    k += std::to_string(seq_num);
    k += '\x1f';
    k += icode;
    k += '\x1f';
    k += res_name;
    k += '\x1f';
    k += atom_name;
    k += '\x1f';
    k += alt_loc;
    return k;
}

/// Alternate locations OEChem's PDB reader keeps without its ALTLOC flavor.
/// It filters on the character alone: file order and occupancy play no part,
/// and an atom whose only alternates are B, C, ... is dropped.
bool kept_by_default(char alt_loc) { return alt_loc == ' ' || alt_loc == 'A' || alt_loc == '1'; }

/// Alternate locations that may share a bond: the same one, or either blank.
bool alt_compatible(char a, char b) { return a == b || a == ' ' || b == ' '; }

/// Adds a bond unless the pair is already bonded: earlier sources win.
void add_bond(OEChem::OEMolBase& mol, OEChem::OEAtomBase* a, OEChem::OEAtomBase* b, int order,
              bool aromatic) {
    if (a == nullptr || b == nullptr || a == b || mol.GetBond(a, b) != nullptr) return;
    OEChem::OEBondBase* bond = mol.NewBond(a, b, static_cast<unsigned int>(std::max(order, 1)));
    if (bond != nullptr && aromatic) bond->SetAromatic(true);
}

std::pair<std::string, std::string> name_pair(const std::string& a, const std::string& b) {
    return a < b ? std::make_pair(a, b) : std::make_pair(b, a);
}

/// One created residue whose component carries a file template.
struct TemplateResidue {
    const Component* comp = nullptr;
    std::vector<std::pair<const Atom*, OEChem::OEAtomBase*>> atoms;
};

/// Atoms created for one model plus the indexes the bond steps resolve through.
struct CreatedAtoms {
    /// The residues got the values OEChem's PDB reader sets instead of their
    /// label ids (a model that still gives Metadata::labels_derived).
    bool reader_labels = false;
    /// [chain][residue][atom]; nullptr for an alternate location left out.
    std::vector<std::vector<std::vector<OEChem::OEAtomBase*>>> by_ref;
    std::unordered_map<std::string, OEChem::OEAtomBase*> by_partner;
    /// Same key with a blank alt loc, first atom of each name: a partner that
    /// names no alt loc still finds an atom that has one.
    std::unordered_map<std::string, OEChem::OEAtomBase*> by_partner_any_alt;
    /// Set for a model after the first whose connections become bonds; the
    /// three indexes below are filled only then. The reader resolves partner
    /// atom names through models[0], and another model may give the same
    /// label atom a different author name, or give the name to another atom.
    bool labels_indexed = false;
    /// The partner indexes keyed by label atom id instead of Atom::name.
    std::unordered_map<std::string, OEChem::OEAtomBase*> by_label;
    std::unordered_map<std::string, OEChem::OEAtomBase*> by_label_any_alt;
    /// models[0] Atom::name -> label atom id (blank alt loc key), every atom.
    std::unordered_map<std::string, std::string> first_model_label;
    std::vector<TemplateResidue> templates;
};

const std::string& label_atom_id(const Atom& a) { return a.label_name.empty() ? a.name : a.label_name; }

int model_number_for(const Structure& s, const Model& model) {
    if (s.meta.model_numbers_explicit) return model.number;
    return s.models.size() == 1 ? 0 : model.number;
}

/// Decision 8: only a template that charges every atom drives topology.
/// wwPDB entries copy CCD templates without charges, in one fixed protonation
/// state; applying them would undo the PDB-reader perception they must match.
bool charges_every_atom(const Component& c) {
    return !c.atoms.empty() && std::all_of(c.atoms.begin(), c.atoms.end(),
                                           [](const ComponentAtom& a) { return a.charge.has_value(); });
}

/// Connections that become bonds of a model without Model::bonds. metalc
/// links stay data only: OEChem's PDB reader leaves metals unbonded despite
/// LINK records, and bonding them would neutralize the metal and the
/// coordinating carboxylates during charge and bond-order perception.
bool bonds_through_connection(const Connection& c) { return c.type == "disulf" || c.type == "covale"; }

const Component* template_for(const Residue& res,
                              const std::unordered_map<std::string, const Component*>& comps) {
    auto it = comps.find(res.label_comp_id);
    if (it == comps.end()) it = comps.find(res.name);
    if (it == comps.end() || !it->second->has_template || !charges_every_atom(*it->second)) return nullptr;
    return it->second;
}

CreatedAtoms create_atoms(const Structure& s, const Model& model, bool all_alt_locs,
                          OEChem::OEMolBase& mol) {
    std::unordered_map<std::string, const Component*> comps;
    for (const Component& c : s.components) comps.emplace(c.id, &c);

    const int model_number = model_number_for(s, model);
    // OEChem's PDB writer orders a chain's residues by fragment, EntityID and
    // residue number. Label ids from_oemol derived for a molecule that had
    // none go back as OEChem's PDB reader set them, so the residues keep the
    // order that molecule had; once edited, they are the model's own. build
    // confirms the choice once the molecule is complete (derives_label_ids).
    const bool reader_labels =
        !s.meta.labels_derived.empty() && label_fingerprint(model) == s.meta.labels_derived;
    CreatedAtoms out;
    out.reader_labels = reader_labels;
    out.labels_indexed = needs_label_index(s, model);
    if (out.labels_indexed) {
        for (const Chain& c : s.models.front().chains) {
            for (const Residue& r : c.residues) {
                for (const Atom& a : r.atoms) {
                    out.first_model_label.emplace(
                        partner_key(c.auth_id, r.seq_num, r.icode, r.name, a.name, ' '), label_atom_id(a));
                }
            }
        }
    }
    out.by_ref.resize(model.chains.size());
    for (std::size_t ci = 0; ci < model.chains.size(); ++ci) {
        const Chain& chain = model.chains[ci];
        out.by_ref[ci].resize(chain.residues.size());
        for (std::size_t ri = 0; ri < chain.residues.size(); ++ri) {
            const Residue& res = chain.residues[ri];
            std::vector<OEChem::OEAtomBase*>& slots = out.by_ref[ci][ri];
            slots.assign(res.atoms.size(), nullptr);
            TemplateResidue tr;
            tr.comp = template_for(res, comps);
            for (std::size_t ai = 0; ai < res.atoms.size(); ++ai) {
                const Atom& atom = res.atoms[ai];
                if (!all_alt_locs && !kept_by_default(atom.alt_loc)) continue;

                OEChem::OEAtomBase* oa = mol.NewAtom(OEChem::OEGetAtomicNum(atom.element.c_str()));
                if (oa == nullptr) throw FormatError("oeio: to_oemol: failed to create atom");
                const double xyz[3] = {atom.xyz.x, atom.xyz.y, atom.xyz.z};
                mol.SetCoords(oa, xyz);
                oa->SetName(pdb_atom_name(atom.name, atom.element).c_str());

                OEChem::OEResidue r;
                // OEChem's PDB reader keeps columns 18-20 verbatim, where
                // wwPDB right-justifies short names (" DC", " CA").
                r.SetName(res.name.size() < 3 ? rjust(res.name, 3) : res.name);
                // SetChainID would truncate a multi-character author chain;
                // ChainID is the first character of ExtChainID anyway.
                const std::string ext_chain = chain.auth_id.empty() ? std::string(" ") : chain.auth_id;
                r.SetExtChainID(ext_chain);
                r.SetResidueNumber(res.seq_num);
                r.SetInsertCode(res.icode);
                r.SetSerialNumber(atom.serial);
                r.SetOccupancy(static_cast<float>(atom.occupancy));
                r.SetBFactor(static_cast<float>(atom.b_iso));
                r.SetHetAtom(res.het);
                r.SetAlternateLocation(atom.alt_loc);
                if (reader_labels) {
                    r.SetSubChainID(ext_chain);
                    r.SetEntityID(" ");
                    r.SetSequenceID(res.seq_num);
                } else {
                    r.SetSubChainID(res.label_asym_id);
                    r.SetEntityID(res.entity_id);
                    r.SetSequenceID(res.label_seq_id.value_or(0));
                }
                r.SetFragmentNumber(res.segment);
                r.SetModelNumber(model_number);
                OEChem::OEAtomSetResidue(oa, r);

                slots[ai] = oa;
                out.by_partner.emplace(partner_key(chain.auth_id, res.seq_num, res.icode, res.name,
                                                   atom.name, atom.alt_loc),
                                       oa);
                out.by_partner_any_alt.emplace(
                    partner_key(chain.auth_id, res.seq_num, res.icode, res.name, atom.name, ' '), oa);
                if (out.labels_indexed) {
                    const std::string& label = label_atom_id(atom);
                    out.by_label.emplace(partner_key(chain.auth_id, res.seq_num, res.icode, res.name,
                                                     label, atom.alt_loc),
                                         oa);
                    out.by_label_any_alt.emplace(
                        partner_key(chain.auth_id, res.seq_num, res.icode, res.name, label, ' '), oa);
                }
                if (tr.comp != nullptr) tr.atoms.emplace_back(&atom, oa);
            }
            if (tr.comp != nullptr && !tr.atoms.empty()) out.templates.push_back(std::move(tr));
        }
    }
    return out;
}

OEChem::OEAtomBase* find_in(const std::unordered_map<std::string, OEChem::OEAtomBase*>& exact,
                            const std::unordered_map<std::string, OEChem::OEAtomBase*>& any_alt,
                            const ConnPartner& p, const std::string& atom_name) {
    const std::string key =
        partner_key(p.res.chain, p.res.seq_num, p.res.icode, p.res.name, atom_name, p.alt_loc);
    auto it = exact.find(key);
    if (it != exact.end()) return it->second;
    if (p.alt_loc != ' ') return nullptr;
    it = any_alt.find(key);
    return it == any_alt.end() ? nullptr : it->second;
}

OEChem::OEAtomBase* find_partner(const CreatedAtoms& atoms, const ConnPartner& p) {
    if (!atoms.labels_indexed) return find_in(atoms.by_partner, atoms.by_partner_any_alt, p, p.atom);
    // p.atom names an atom of models[0]: its label atom id names the same
    // atom in every model, whatever author name this one gives it, and this
    // model's atom of that author name may be another one.
    const auto it = atoms.first_model_label.find(
        partner_key(p.res.chain, p.res.seq_num, p.res.icode, p.res.name, p.atom, ' '));
    if (it != atoms.first_model_label.end()) return find_in(atoms.by_label, atoms.by_label_any_alt, p, it->second);
    // An atom models[0] lacks: the reader took its author name from a later
    // model, else left the label atom id.
    if (OEChem::OEAtomBase* a = find_in(atoms.by_partner, atoms.by_partner_any_alt, p, p.atom)) return a;
    return find_in(atoms.by_label, atoms.by_label_any_alt, p, p.atom);
}

/// Model::bonds, the complete bond list of a model that has them. A bond to
/// an alternate location left out is dropped with it.
void add_model_bonds(const Model& model, const CreatedAtoms& atoms, OEChem::OEMolBase& mol) {
    const auto at = [&atoms](const AtomRef& r) -> OEChem::OEAtomBase* {
        if (r.chain >= atoms.by_ref.size() || r.residue >= atoms.by_ref[r.chain].size() ||
            r.atom >= atoms.by_ref[r.chain][r.residue].size()) {
            return nullptr;
        }
        return atoms.by_ref[r.chain][r.residue][r.atom];
    };
    for (const Bond& b : model.bonds) add_bond(mol, at(b.a), at(b.b), b.order, b.aromatic);
}

/// Explicit bonds of a model without Model::bonds, in source order
/// (connections, then templates) so that the first source of a pair decides
/// its order.
void add_explicit_bonds(const Structure& s, const CreatedAtoms& atoms, OEChem::OEMolBase& mol) {
    for (const Connection& c : s.connections) {
        if (!bonds_through_connection(c)) continue;
        add_bond(mol, find_partner(atoms, c.p1), find_partner(atoms, c.p2), 1, false);
    }

    for (const TemplateResidue& tr : atoms.templates) {
        std::unordered_map<std::string, std::vector<std::pair<char, OEChem::OEAtomBase*>>> by_name;
        for (const auto& [atom, oa] : tr.atoms) by_name[atom->name].emplace_back(atom->alt_loc, oa);
        for (const ComponentBond& tb : tr.comp->bonds) {
            const auto a = by_name.find(tb.atom1);
            const auto b = by_name.find(tb.atom2);
            if (a == by_name.end() || b == by_name.end()) continue;
            for (const auto& [alt_a, oa] : a->second) {
                for (const auto& [alt_b, ob] : b->second) {
                    if (alt_compatible(alt_a, alt_b)) add_bond(mol, oa, ob, tb.order, tb.aromatic);
                }
            }
        }
    }
}

/// Restores template bond orders and charges that perception overwrote.
void apply_template_overlay(const std::vector<TemplateResidue>& templates,
                            OEChem::OEMolBase& mol) {
    for (const TemplateResidue& tr : templates) {
        std::map<std::pair<std::string, std::string>, int> bond_order;
        std::unordered_set<std::string> template_atoms;
        std::unordered_map<std::string, int> template_charge;
        for (const ComponentAtom& ca : tr.comp->atoms) {
            template_atoms.insert(ca.name);
            template_charge.emplace(ca.name, *ca.charge);
        }
        for (const ComponentBond& tb : tr.comp->bonds) {
            bond_order[name_pair(tb.atom1, tb.atom2)] = tb.order;
            template_atoms.insert(tb.atom1);
            template_atoms.insert(tb.atom2);
        }

        std::unordered_map<const OEChem::OEAtomBase*, const std::string*> member_name;
        for (const auto& [atom, oa] : tr.atoms) member_name.emplace(oa, &atom->name);

        std::vector<OEChem::OEBondBase*> doomed;
        for (const auto& [atom, oa] : tr.atoms) {
            for (OESystem::OEIter<OEChem::OEBondBase> b = oa->GetBonds(); b; ++b) {
                const OEChem::OEAtomBase* other = b->GetNbr(oa);
                const auto m = member_name.find(other);
                // Visit each intra-residue bond once, from its lower-indexed end.
                if (m == member_name.end() || other->GetIdx() < oa->GetIdx()) continue;
                const std::string& other_name = *m->second;
                const auto order = bond_order.find(name_pair(atom->name, other_name));
                if (order != bond_order.end()) {
                    b->SetOrder(static_cast<unsigned int>(std::max(order->second, 1)));
                } else if (template_atoms.count(atom->name) != 0 &&
                           template_atoms.count(other_name) != 0) {
                    // An atom the template does not describe keeps its
                    // perceived bonds; deleting them would orphan it.
                    doomed.push_back(b);
                }
            }
        }
        for (OEChem::OEBondBase* b : doomed) mol.DeleteBond(b);

        for (const auto& [atom, oa] : tr.atoms) {
            if (atom->charge) {
                oa->SetFormalCharge(*atom->charge);
            } else {
                const auto c = template_charge.find(atom->name);
                if (c != template_charge.end()) oa->SetFormalCharge(c->second);
            }
        }
    }
}

/// Decision 8: a model with Model::bonds (from `_oeio_bond` or from_oemol)
/// carries its exact chemistry, so its bonds and atom charges are taken as
/// given and nothing that would rewrite them runs.
void apply_exact_chemistry(const Model& model, const CreatedAtoms& atoms, unsigned int flags,
                           OEChem::OEMolBase& mol) {
    for (std::size_t ci = 0; ci < model.chains.size(); ++ci) {
        const Chain& chain = model.chains[ci];
        for (std::size_t ri = 0; ri < chain.residues.size(); ++ri) {
            const std::vector<Atom>& source = chain.residues[ri].atoms;
            for (std::size_t ai = 0; ai < source.size(); ++ai) {
                if (OEChem::OEAtomBase* oa = atoms.by_ref[ci][ri][ai])
                    oa->SetFormalCharge(source[ai].charge.value_or(0));
            }
        }
    }
    // Without BondOrder the stored flags stand, and OEChem expects an atom of
    // an aromatic bond to be aromatic as well.
    if (!(flags & F::BondOrder)) {
        for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
            if (!bond->IsAromatic()) continue;
            bond->GetBgn()->SetAromatic(true);
            bond->GetEnd()->SetAromatic(true);
        }
    }
    if (flags & F::Rings) OEChem::OEFindRingAtomsAndBonds(mol);
    if (flags & F::ImplicitH) OEChem::OEAssignImplicitHydrogens(mol);
    if (flags & F::BondOrder) OEChem::OEAssignAromaticFlags(mol);
    if (flags & F::SecStruct) OEBio::OEPerceiveSecondaryStructure(mol);
}

bool drops_alternates(const Model& model) {
    for (const Chain& c : model.chains)
        for (const Residue& r : c.residues)
            for (const Atom& a : r.atoms)
                if (!kept_by_default(a.alt_loc)) return true;
    return false;
}

/// \p s with \p model as its only model, minus the alternates the default
/// flavor leaves out (and residues and chains left empty); no bonds, since
/// their atom references would no longer hold.
Structure with_kept_atoms(const Structure& s, const Model& model) {
    Structure out = s;
    Model m;
    m.number = model.number;
    for (const Chain& c : model.chains) {
        Chain chain;
        chain.auth_id = c.auth_id;
        for (const Residue& r : c.residues) {
            Residue res = r;
            res.atoms.clear();
            for (const Atom& a : r.atoms)
                if (kept_by_default(a.alt_loc)) res.atoms.push_back(a);
            if (!res.atoms.empty()) chain.residues.push_back(std::move(res));
        }
        if (!chain.residues.empty()) m.chains.push_back(std::move(chain));
    }
    out.models = {std::move(m)};
    return out;
}

/// Gives every created atom the label ids of its residue.
void set_label_ids(const Model& model, const CreatedAtoms& atoms) {
    for (std::size_t ci = 0; ci < model.chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < model.chains[ci].residues.size(); ++ri) {
            const Residue& res = model.chains[ci].residues[ri];
            for (OEChem::OEAtomBase* oa : atoms.by_ref[ci][ri]) {
                if (oa == nullptr) continue;
                OEChem::OEResidue r = OEChem::OEAtomGetResidue(oa);
                r.SetSubChainID(res.label_asym_id);
                r.SetEntityID(res.entity_id);
                r.SetSequenceID(res.label_seq_id.value_or(0));
                OEChem::OEAtomSetResidue(oa, r);
            }
        }
    }
}

/// The bonds, perception and header of the molecule create_atoms began.
void attach(const Structure& s, const Model& model, bool with_header, unsigned int flags,
            const CreatedAtoms& atoms, OEChem::OEMolBase& mol) {
    // OEDetermineConnectivity refuses a molecule not marked 3D.
    mol.SetDimension(3);
    if (!model.bonds.empty()) {
        add_model_bonds(model, atoms, mol);
        apply_exact_chemistry(model, atoms, flags, mol);
    } else {
        add_explicit_bonds(s, atoms, mol);

        if (flags & F::Connect) OEChem::OEDetermineConnectivity(mol);
        if (flags & F::Rings) OEChem::OEFindRingAtomsAndBonds(mol);
        if (flags & F::BondOrder) OEChem::OEPerceiveBondOrders(mol);
        if (flags & F::ImplicitH) OEChem::OEAssignImplicitHydrogens(mol);
        if (flags & F::FormalCrg) OEChem::OEAssignFormalCharges(mol);

        if (!atoms.templates.empty()) {
            apply_template_overlay(atoms.templates, mol);
            if (flags & F::Rings) OEChem::OEFindRingAtomsAndBonds(mol);
            if (flags & F::ImplicitH) OEChem::OEAssignImplicitHydrogens(mol);
        }

        if (flags & F::BondOrder) OEChem::OEAssignAromaticFlags(mol);
        if (flags & F::SecStruct) OEBio::OEPerceiveSecondaryStructure(mol);
    }

    // OEChem's PDB and mmCIF readers give the header to the first record of
    // a multi-model entry only; later records carry no title or metadata.
    // A record that had no header gets none either: no block-name title, and
    // no MMCIF block, from which OEChem's PDB writer would print a unit CRYST1.
    if (!with_header || s.meta.headerless) return;
    // The header describes this molecule. HET atom counts come from
    // models[0], so alternates left out must not be counted there, or
    // from_oemol would find pairs that disagree with the molecule and rebuild
    // an unedited block's metadata from them.
    const Structure* header = &s;
    Structure kept;
    if ((flags & F::ALTLOC) == 0 && drops_alternates(model)) {
        kept = with_kept_atoms(s, model);
        header = &kept;
    }
    const std::vector<PdbRecord> records = to_pdb_records(*header);
    mol.SetTitle(header->meta.molecule_title ? *header->meta.molecule_title
                                             : derived_title(*header, !records.empty()));
    for (const PdbRecord& r : records) OEChem::OEAddPDBData(mol, r.first, r.second);
    std::ostringstream block;
    write_mmcif_block(*header, block, /*include_atoms=*/false);
    OEChem::OESetMMCIFData(mol, block.str());
}

void build(const Structure& s, const Model& model, bool with_header, unsigned int flags,
           OEChem::OEMolBase& mol) {
    const CreatedAtoms atoms = create_atoms(s, model, (flags & F::ALTLOC) != 0, mol);
    attach(s, model, with_header, flags, atoms, mol);
    // The model's fingerprint covers what its residues hold. Whether
    // from_oemol derives the same label ids also rests on the bonds just
    // built and on the entity data in the MMCIF block, so it is checked on the
    // finished molecule, by the derivation from_oemol itself runs. If it
    // would not, the residues get their label ids.
    if (atoms.reader_labels && !derives_label_ids(mol, s.meta.labels_derived)) set_label_ids(model, atoms);
}

}  // namespace

bool needs_label_index(const Structure& s, const Model& model) {
    // Only add_explicit_bonds resolves partners, for a model without bonds.
    return &model != &s.models.front() && model.bonds.empty() &&
           std::any_of(s.connections.begin(), s.connections.end(), bonds_through_connection);
}

void to_oemol(const Structure& s, std::size_t model_index, OEChem::OEMolBase& mol,
              unsigned int iflavor) {
    // Cleared before validation: a caller that catches the error must not
    // keep the molecule's previous contents.
    mol.Clear();
    if (model_index >= s.models.size()) {
        throw FormatError("oeio: to_oemol: block " + s.block_name + " has no model " +
                          std::to_string(model_index));
    }
    const unsigned int flags = iflavor == 0 ? F::DEFAULT : iflavor;
    const Model& model = s.models[model_index];
    const bool with_header = model_index == 0;
    if (auto* mc = dynamic_cast<OEChem::OEMCMolBase*>(&mol)) {
        OEChem::OEGraphMol tmp;
        build(s, model, with_header, flags, tmp);
        OEChem::OECopyMol(*mc, tmp);
    } else {
        build(s, model, with_header, flags, mol);
    }
}

}  // namespace structure
}  // namespace oeio
