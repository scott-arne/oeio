/// \file test_oemol_from.cpp
/// \brief from_oemol (spec 7.1): OEMol -> Structure, label ids, metadata
/// precedence, component variants and connections.

#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"
#include "oeio/structure/pdb_records.h"
#include "support/fixtures.h"

namespace {
using namespace oeio::structure;

Structure read_cif(const std::string& id) {
    return MmcifDocument(read_text_file(oeio::test::fixture_path(id + ".cif.gz")), id).read_block(0);
}

void read_pdb(const std::string& id, OEChem::OEMolBase& mol) {
    OEChem::oemolistream ifs(oeio::test::fixture_path(id + ".pdb.gz"));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
}

OEChem::OEAtomBase* add_atom(OEChem::OEMolBase& mol, const char* name, unsigned int elem,
                             const char* res_name, int res_num, double x) {
    OEChem::OEAtomBase* a = mol.NewAtom(elem);
    const double xyz[3] = {x, 0.0, 0.0};
    mol.SetCoords(a, xyz);
    a->SetName(name);
    OEChem::OEResidue r;
    r.SetName(res_name);
    r.SetExtChainID("A");
    r.SetResidueNumber(res_num);
    r.SetFragmentNumber(1);
    OEChem::OEAtomSetResidue(a, r);
    return a;
}

/// ALA 1 (N CA C O), ALA 2 (N CA C O CB) and a residue named ALA1 (N CA C O).
OEChem::OEGraphMol make_variant_peptide() {
    OEChem::OEGraphMol mol;
    double x = 0.0;
    const auto residue = [&](const char* name, int num, bool cb) {
        std::vector<OEChem::OEAtomBase*> a;
        a.push_back(add_atom(mol, " N  ", OEChem::OEElemNo::N, name, num, x += 1.4));
        a.push_back(add_atom(mol, " CA ", OEChem::OEElemNo::C, name, num, x += 1.4));
        a.push_back(add_atom(mol, " C  ", OEChem::OEElemNo::C, name, num, x += 1.4));
        a.push_back(add_atom(mol, " O  ", OEChem::OEElemNo::O, name, num, x += 1.4));
        mol.NewBond(a[0], a[1], 1);
        mol.NewBond(a[1], a[2], 1);
        mol.NewBond(a[2], a[3], 2);
        if (cb) mol.NewBond(a[1], add_atom(mol, " CB ", OEChem::OEElemNo::C, name, num, x += 1.4), 1);
        return a;
    };
    const auto r1 = residue("ALA", 1, false);
    const auto r2 = residue("ALA", 2, true);
    const auto r3 = residue("ALA1", 3, false);
    mol.NewBond(r1[2], r2[0], 1);  // peptide links are polymer links, not connections
    mol.NewBond(r2[2], r3[0], 1);
    return mol;
}

/// Three HETATM residues with no links between them, so all are non-polymer:
/// ALA 1 (N CA C O), ALA 2 (N CA C O CB) and a residue named ALA1 (N CA C O).
OEChem::OEGraphMol make_variant_ligands() {
    OEChem::OEGraphMol mol;
    double x = 0.0;
    const auto residue = [&](const char* name, int num, bool cb) {
        std::vector<OEChem::OEAtomBase*> a;
        a.push_back(add_atom(mol, " N  ", OEChem::OEElemNo::N, name, num, x += 1.4));
        a.push_back(add_atom(mol, " CA ", OEChem::OEElemNo::C, name, num, x += 1.4));
        a.push_back(add_atom(mol, " C  ", OEChem::OEElemNo::C, name, num, x += 1.4));
        a.push_back(add_atom(mol, " O  ", OEChem::OEElemNo::O, name, num, x += 1.4));
        if (cb) a.push_back(add_atom(mol, " CB ", OEChem::OEElemNo::C, name, num, x += 1.4));
        mol.NewBond(a[0], a[1], 1);
        mol.NewBond(a[1], a[2], 1);
        mol.NewBond(a[2], a[3], 2);
        if (cb) mol.NewBond(a[1], a[4], 1);
        for (OEChem::OEAtomBase* atom : a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
            r.SetHetAtom(true);
            OEChem::OEAtomSetResidue(atom, r);
        }
    };
    residue("ALA", 1, false);
    residue("ALA", 2, true);
    residue("ALA1", 3, false);
    return mol;
}

/// Two HETATM NAG residues of chain A with different atom sets (the second
/// keeps its O1), joined C1-O4. With \p branched, both carry label ids of
/// entity 1, which an MMCIF block declares `branched`; without it they carry
/// no label ids and no block, as OEChem's PDB reader leaves a glycan.
OEChem::OEGraphMol make_nag_pair(bool branched) {
    OEChem::OEGraphMol mol;
    double x = 0.0;
    const auto residue = [&](int num, const char* extra) {
        std::vector<OEChem::OEAtomBase*> a;
        a.push_back(add_atom(mol, " C1 ", OEChem::OEElemNo::C, "NAG", num, x += 1.4));
        a.push_back(add_atom(mol, " C2 ", OEChem::OEElemNo::C, "NAG", num, x += 1.4));
        a.push_back(add_atom(mol, " N2 ", OEChem::OEElemNo::N, "NAG", num, x += 1.4));
        a.push_back(add_atom(mol, extra, OEChem::OEElemNo::O, "NAG", num, x += 1.4));
        mol.NewBond(a[0], a[1], 1);
        mol.NewBond(a[1], a[2], 1);
        mol.NewBond(a[0], a[3], 1);
        for (OEChem::OEAtomBase* atom : a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
            r.SetHetAtom(true);
            if (branched) {
                r.SetEntityID("1");
                r.SetSubChainID("B");
            }
            OEChem::OEAtomSetResidue(atom, r);
        }
        return a;
    };
    const auto first = residue(1, " O4 ");
    const auto second = residue(2, " O1 ");
    mol.NewBond(second[0], first[3], 1);
    if (branched) OEChem::OESetMMCIFData(mol, "data_glycan\n_entity.id 1\n_entity.type branched\n");
    return mol;
}

/// 1CRN read from mmCIF plus a free GLU ligand: a HETATM copy of GLU 23,
/// moved 30 A away, with its own bonds and charges and no label ids.
void crambin_with_free_glu(OEChem::OEGraphMol& mol) {
    to_oemol(read_cif("1crn"), 0, mol);
    std::vector<OEChem::OEAtomBase*> from;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (OEChem::OEAtomGetResidue(a).GetResidueNumber() == 23) from.push_back(a);
    }
    ASSERT_FALSE(from.empty());
    ASSERT_EQ(std::string(OEChem::OEAtomGetResidue(from[0]).GetName()), "GLU");
    std::map<const OEChem::OEAtomBase*, OEChem::OEAtomBase*> copy;
    for (OEChem::OEAtomBase* a : from) {
        double xyz[3];
        mol.GetCoords(a, xyz);
        OEChem::OEAtomBase* b = add_atom(mol, a->GetName(), a->GetAtomicNum(), "GLU", 101, xyz[0] + 30.0);
        b->SetFormalCharge(a->GetFormalCharge());
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(b);
        r.SetHetAtom(true);
        r.SetFragmentNumber(2);
        OEChem::OEAtomSetResidue(b, r);
        copy[a] = b;
    }
    std::vector<std::tuple<OEChem::OEAtomBase*, OEChem::OEAtomBase*, unsigned int>> bonds;
    for (OESystem::OEIter<OEChem::OEBondBase> bond = mol.GetBonds(); bond; ++bond) {
        const auto x = copy.find(bond->GetBgn()), y = copy.find(bond->GetEnd());
        if (x != copy.end() && y != copy.end()) bonds.emplace_back(x->second, y->second, bond->GetOrder());
    }
    for (const auto& [a, b, order] : bonds) mol.NewBond(a, b, order);
    OEChem::OEAssignImplicitHydrogens(mol);
}

void build_two_conformer_mol(OEChem::OEMol& mc) {
    OEChem::oemolistream ifs(oeio::test::fixture_path("1l2y.pdb.gz"));
    OEChem::OEGraphMol first, second;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, first));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, second));
    mc = OEChem::OEMol(first);
    std::vector<double> coords(3 * second.GetMaxAtomIdx());
    second.GetCoords(coords.data());
    mc.NewConf(coords.data());
}

std::vector<const Residue*> residues_of(const Structure& s) {
    std::vector<const Residue*> out;
    if (s.models.empty()) return out;
    for (const Chain& c : s.models[0].chains)
        for (const Residue& r : c.residues) out.push_back(&r);
    return out;
}

std::size_t count_type(const Structure& s, const std::string& type) {
    return static_cast<std::size_t>(std::count_if(s.connections.begin(), s.connections.end(),
                                                  [&](const Connection& c) { return c.type == type; }));
}

TEST(FromOEMol, PdbReadMoleculeDerivesLabelIds) {
    OEChem::oemolistream ifs(oeio::test::fixture_path("3htb.pdb.gz"));
    OEChem::OEGraphMol mol; ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    Structure s = from_oemol(mol);
    ASSERT_EQ(s.models.size(), 1u);
    std::set<std::string> subchains;
    for (const auto& c : s.models[0].chains) for (const auto& r : c.residues) subchains.insert(r.label_asym_id);
    EXPECT_GE(subchains.size(), 5u);  // protein, PO4 x2, JZ4, BME, waters
    EXPECT_EQ(s.meta.id_code, "3HTB");
    EXPECT_FALSE(s.meta.model_numbers_explicit);
}

TEST(FromOEMol, PdbReadLabelIdsMatchWwpdbAssignment) {
    // OEChem's PDB reader sets SequenceID to the author number on every
    // residue and leaves EntityID blank; neither is a label id.
    OEChem::OEGraphMol mol;
    read_pdb("3htb", mol);
    const Structure ours = from_oemol(mol);
    const Structure wwpdb = read_cif("3htb");
    const auto a = residues_of(ours);
    const auto b = residues_of(wwpdb);
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        SCOPED_TRACE(a[i]->name + " " + std::to_string(a[i]->seq_num));
        EXPECT_EQ(a[i]->label_asym_id, b[i]->label_asym_id);
        EXPECT_EQ(a[i]->entity_id, b[i]->entity_id);
        EXPECT_EQ(a[i]->label_seq_id, b[i]->label_seq_id);
    }
}

TEST(FromOEMol, PairsWinButBlockExtrasSurvive) {
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(read_text_file(oeio::test::fixture_path("3htb.cif.gz")), "h").read_block(0), 0, mol);
    OEChem::OEDeletePDBData(mol, "SEQRES");  // caller deletes SEQRES
    Structure s = from_oemol(mol);
    for (const auto& e : s.entities) EXPECT_TRUE(e.sequence.empty());
    bool refine_kept = false;
    for (const auto& c : s.extra_categories) if (c.name == "_refine") refine_kept = true;
    EXPECT_TRUE(refine_kept);
    EXPECT_TRUE(s.extra_items.count("_entity"));  // e.g. formula_weight
}

TEST(FromOEMol, UneditedMmcifMoleculeKeepsBlockMetadata) {
    // Pairs equal to the block's own PDB view leave the block in charge, so
    // mixed-case text and the block's label ids survive.
    const Structure src = read_cif("3htb");
    OEChem::OEGraphMol mol;
    to_oemol(src, 0, mol);
    const Structure s = from_oemol(mol);
    EXPECT_EQ(s.meta.title, src.meta.title);
    EXPECT_TRUE(s.meta.pdb_text_upper);
    ASSERT_EQ(s.entities.size(), src.entities.size());
    for (std::size_t i = 0; i < s.entities.size(); ++i) {
        EXPECT_EQ(s.entities[i].description, src.entities[i].description);
        EXPECT_EQ(s.entities[i].sequence, src.entities[i].sequence);
    }
    const auto a = residues_of(s);
    const auto b = residues_of(src);
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(a[i]->label_asym_id, b[i]->label_asym_id);
        EXPECT_EQ(a[i]->entity_id, b[i]->entity_id);
        EXPECT_EQ(a[i]->label_seq_id, b[i]->label_seq_id);
    }
}

TEST(FromOEMol, ComponentVariantsAvoidCollisions) {
    // Two non-polymer ALA residues with different atom sets plus an existing
    // residue named ALA1.
    OEChem::OEGraphMol mol = make_variant_ligands();
    Structure s = from_oemol(mol);
    std::vector<std::string> labels;
    for (const auto& r : s.models[0].chains[0].residues) labels.push_back(r.label_comp_id);
    // The second ALA signature skips the pre-existing auth name ALA1.
    EXPECT_EQ(labels, (std::vector<std::string>{"ALA", "ALA2", "ALA1"}));
    for (const auto& r : s.models[0].chains[0].residues) EXPECT_TRUE(r.name == "ALA" || r.name == "ALA1");
    for (const char* id : {"ALA", "ALA1", "ALA2"}) {
        const auto c = std::find_if(s.components.begin(), s.components.end(),
                                    [&](const Component& x) { return x.id == id; });
        ASSERT_NE(c, s.components.end()) << id;
        EXPECT_TRUE(c->has_template) << id;
    }
    EXPECT_TRUE(s.connections.empty());
}

TEST(FromOEMol, PolymerResiduesKeepTheirNamesAndGetNoTemplate) {
    // The same atom sets as ComponentVariantsAvoidCollisions, as a peptide:
    // polymer residues are never renamed, and the molecule alone supplies no
    // template for them.
    OEChem::OEGraphMol mol = make_variant_peptide();
    Structure s = from_oemol(mol);
    for (const auto& r : s.models[0].chains[0].residues) EXPECT_EQ(r.label_comp_id, r.name);
    std::set<std::string> ids;
    for (const Component& c : s.components) {
        ids.insert(c.id);
        EXPECT_FALSE(c.has_template) << c.id;
    }
    EXPECT_EQ(ids, (std::set<std::string>{"ALA", "ALA1"}));
}

/// Two non-polymer LIG residues with different atom sets (the second adds a
/// CL), plus whatever MMCIF block \p block names (none when empty).
OEChem::OEGraphMol make_two_lig_signatures(const std::string& block) {
    OEChem::OEGraphMol mol;
    double x = 0.0;
    const auto residue = [&](int num, bool cl) {
        std::vector<OEChem::OEAtomBase*> a;
        a.push_back(add_atom(mol, " C1 ", OEChem::OEElemNo::C, "LIG", num, x += 1.4));
        a.push_back(add_atom(mol, " O1 ", OEChem::OEElemNo::O, "LIG", num, x += 1.4));
        if (cl) a.push_back(add_atom(mol, " CL ", OEChem::OEElemNo::Cl, "LIG", num, x += 1.4));
        mol.NewBond(a[0], a[1], 2);
        if (cl) mol.NewBond(a[0], a[2], 1);
        for (OEChem::OEAtomBase* atom : a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
            r.SetHetAtom(true);
            OEChem::OEAtomSetResidue(atom, r);
        }
    };
    residue(1, false);
    residue(2, true);
    if (!block.empty()) OEChem::OESetMMCIFData(mol, block);
    return mol;
}

const Component* component(const Structure& s, const std::string& id) {
    const auto it = std::find_if(s.components.begin(), s.components.end(),
                                 [&](const Component& c) { return c.id == id; });
    return it == s.components.end() ? nullptr : &*it;
}

TEST(FromOEMol, VariantSkipsComponentIdsOfTheHeader) {
    // The block lists an unrelated, unused LIG1; the second LIG signature
    // must not take over its row.
    const Structure s = from_oemol(make_two_lig_signatures(
        "data_x\n_chem_comp.id LIG1\n_chem_comp.name 'UNRELATED THING'\n_chem_comp.type non-polymer\n"
        "_chem_comp.formula 'C9 H9'\n"));
    std::vector<std::string> labels;
    for (const Residue* r : residues_of(s)) labels.push_back(r->label_comp_id);
    EXPECT_EQ(labels, (std::vector<std::string>{"LIG", "LIG2"}));
    const Component* lig1 = component(s, "LIG1");
    ASSERT_NE(lig1, nullptr);
    EXPECT_EQ(lig1->name, "UNRELATED THING");
    EXPECT_EQ(lig1->formula, "C9 H9");
    EXPECT_FALSE(lig1->has_template);
    const Component* lig2 = component(s, "LIG2");
    ASSERT_NE(lig2, nullptr);
    EXPECT_TRUE(lig2->has_template);
    EXPECT_EQ(lig2->atoms.size(), 3u);
}

TEST(FromOEMol, VariantRoundTripKeepsItsId) {
    // A variant written by from_oemol comes back through the block with the
    // same template, so its id is the molecule's own and is reused, not
    // skipped.
    const Structure first = from_oemol(make_two_lig_signatures(""));
    std::vector<std::string> labels;
    for (const Residue* r : residues_of(first)) labels.push_back(r->label_comp_id);
    ASSERT_EQ(labels, (std::vector<std::string>{"LIG", "LIG1"}));
    std::ostringstream text;
    write_mmcif_block(first, text);
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(text.str(), "w").read_block(0), 0, mol);
    const Structure again = from_oemol(mol);
    labels.clear();
    for (const Residue* r : residues_of(again)) labels.push_back(r->label_comp_id);
    EXPECT_EQ(labels, (std::vector<std::string>{"LIG", "LIG1"}));
    std::set<std::string> ids;
    for (const Component& c : again.components) ids.insert(c.id);
    EXPECT_EQ(ids, (std::set<std::string>{"LIG", "LIG1"}));
}

/// A four-residue ALA peptide of chain A, ATOM records, C-N linked; residues
/// 1-2 carry FragmentNumber \p first, residues 3-4 \p second.
OEChem::OEGraphMol make_two_fragment_peptide(int first, int second) {
    OEChem::OEGraphMol mol;
    double x = 0.0;
    std::vector<std::vector<OEChem::OEAtomBase*>> res;
    for (int num = 1; num <= 4; ++num) {
        std::vector<OEChem::OEAtomBase*> a;
        a.push_back(add_atom(mol, " N  ", OEChem::OEElemNo::N, "ALA", num, x += 1.4));
        a.push_back(add_atom(mol, " CA ", OEChem::OEElemNo::C, "ALA", num, x += 1.4));
        a.push_back(add_atom(mol, " C  ", OEChem::OEElemNo::C, "ALA", num, x += 1.4));
        mol.NewBond(a[0], a[1], 1);
        mol.NewBond(a[1], a[2], 1);
        if (!res.empty()) mol.NewBond(res.back()[2], a[0], 1);
        for (OEChem::OEAtomBase* atom : a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(atom);
            r.SetFragmentNumber(num <= 2 ? first : second);
            OEChem::OEAtomSetResidue(atom, r);
        }
        res.push_back(a);
    }
    return mol;
}

TEST(FromOEMol, FragmentZeroAndOneStaySeparateSegments) {
    const Structure s = from_oemol(make_two_fragment_peptide(0, 1));
    const auto r = residues_of(s);
    ASSERT_EQ(r.size(), 4u);
    EXPECT_GE(r[0]->segment, 1);
    EXPECT_EQ(r[0]->segment, r[1]->segment);
    EXPECT_EQ(r[2]->segment, r[3]->segment);
    EXPECT_NE(r[1]->segment, r[2]->segment);
    // The segment change starts a new subchain.
    EXPECT_EQ(r[0]->label_asym_id, r[1]->label_asym_id);
    EXPECT_NE(r[1]->label_asym_id, r[2]->label_asym_id);
}

TEST(FromOEMol, FragmentNumbersKeepTheirValuesWhenOneBased) {
    // to_oemol writes the 1-based segment as FragmentNumber, and a fresh
    // OEResidue has 0; both map to 1-based segments.
    const Structure ones = from_oemol(make_two_fragment_peptide(1, 2));
    const auto r = residues_of(ones);
    ASSERT_EQ(r.size(), 4u);
    EXPECT_EQ(r[0]->segment, 1);
    EXPECT_EQ(r[2]->segment, 2);
    const Structure zeros = from_oemol(make_two_fragment_peptide(0, 0));
    for (const Residue* z : residues_of(zeros)) EXPECT_EQ(z->segment, 1);
}

TEST(FromOEMol, SameKeyResiduesInOtherFragmentsStaySeparate) {
    // Docking output: two ligands both named LIG A 101, each after its own
    // TER, with an EDO between them. OEChem keeps them apart by fragment.
    OEChem::OEGraphMol mol;
    const auto ligand = [&](const char* name, int num, int fragment, double x) {
        for (const char* atom : {" C1 ", " O1 "}) {
            OEChem::OEAtomBase* a =
                add_atom(mol, atom, atom[1] == 'C' ? OEChem::OEElemNo::C : OEChem::OEElemNo::O, name, num, x += 1.4);
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
            r.SetHetAtom(true);
            r.SetFragmentNumber(fragment);
            OEChem::OEAtomSetResidue(a, r);
        }
    };
    ligand("LIG", 101, 2, 10.0);
    ligand("EDO", 102, 3, 20.0);
    ligand("LIG", 101, 4, 30.0);
    const Structure s = from_oemol(mol);
    const auto r = residues_of(s);
    ASSERT_EQ(r.size(), 3u);
    EXPECT_EQ(r[0]->name, "LIG");
    EXPECT_EQ(r[1]->name, "EDO");
    EXPECT_EQ(r[2]->name, "LIG");
    EXPECT_EQ(r[0]->atoms.size(), 2u);
    EXPECT_EQ(r[2]->atoms.size(), 2u);
    EXPECT_NE(r[0]->segment, r[2]->segment);
}

TEST(FromOEMol, SerialsGivenAndMissingStayDistinct) {
    // Atoms 1 and 3 carry no serial, atom 2 carries serial 1: the fallback
    // for atom 1 must not repeat it.
    OEChem::OEGraphMol mol;
    std::vector<OEChem::OEAtomBase*> atoms;
    for (int i = 0; i < 3; ++i) atoms.push_back(add_atom(mol, " C  ", OEChem::OEElemNo::C, "LIG", 1 + i, 1.4 * i));
    OEChem::OEResidue r = OEChem::OEAtomGetResidue(atoms[1]);
    r.SetSerialNumber(1);
    OEChem::OEAtomSetResidue(atoms[1], r);
    const Structure s = from_oemol(mol);
    std::set<int> serials;
    for (const Residue* res : residues_of(s))
        for (const Atom& a : res->atoms) EXPECT_TRUE(serials.insert(a.serial).second) << "serial " << a.serial;
    EXPECT_EQ(residues_of(s)[1]->atoms[0].serial, 1);
}

/// (residue number, atom name) of an atom, the key interleaved residues are
/// checked by.
std::pair<int, std::string> res_atom(const OEChem::OEAtomBase* a) {
    std::string name = a->GetName();
    name.erase(0, name.find_first_not_of(' '));
    name.erase(name.find_last_not_of(' ') + 1);
    return {OEChem::OEAtomGetResidue(a).GetResidueNumber(), name};
}

TEST(FromOEMol, InterleavedAtomsGroupByResidue) {
    // ALA 1 and ALA 2 with their atoms interleaved in index order, as an
    // atom appended to residue 1 after residue 2 leaves them; two conformers.
    OEChem::OEMol mol;
    OEChem::OEAtomBase* n1 = add_atom(mol, " N  ", OEChem::OEElemNo::N, "ALA", 1, 1.0);
    OEChem::OEAtomBase* n2 = add_atom(mol, " N  ", OEChem::OEElemNo::N, "ALA", 2, 2.0);
    OEChem::OEAtomBase* ca1 = add_atom(mol, " CA ", OEChem::OEElemNo::C, "ALA", 1, 3.0);
    OEChem::OEAtomBase* c1 = add_atom(mol, " C  ", OEChem::OEElemNo::C, "ALA", 1, 4.0);
    OEChem::OEAtomBase* ca2 = add_atom(mol, " CA ", OEChem::OEElemNo::C, "ALA", 2, 5.0);
    OEChem::OEAtomBase* c2 = add_atom(mol, " C  ", OEChem::OEElemNo::C, "ALA", 2, 6.0);
    OEChem::OEAtomBase* o1 = add_atom(mol, " O  ", OEChem::OEElemNo::O, "ALA", 1, 7.0);
    mol.NewBond(n1, ca1, 1);
    mol.NewBond(ca1, c1, 1);
    mol.NewBond(c1, o1, 2);
    mol.NewBond(c1, n2, 1);
    mol.NewBond(n2, ca2, 1);
    mol.NewBond(ca2, c2, 1);
    std::vector<double> coords(3 * mol.GetMaxAtomIdx());
    mol.GetCoords(coords.data());
    for (std::size_t i = 1; i < coords.size(); i += 3) coords[i] += 10.0;
    mol.NewConf(coords.data());

    const Structure s = from_oemol(mol);
    ASSERT_EQ(s.models.size(), 2u);
    ASSERT_EQ(s.models[0].chains.size(), 1u);
    const Chain& chain = s.models[0].chains[0];
    ASSERT_EQ(chain.residues.size(), 2u);
    const auto names = [](const Residue& r) {
        std::vector<std::string> out;
        for (const Atom& a : r.atoms) out.push_back(a.name);
        return out;
    };
    EXPECT_EQ(chain.residues[0].seq_num, 1);
    EXPECT_EQ(names(chain.residues[0]), (std::vector<std::string>{"N", "CA", "C", "O"}));
    EXPECT_EQ(chain.residues[1].seq_num, 2);
    EXPECT_EQ(names(chain.residues[1]), (std::vector<std::string>{"N", "CA", "C"}));
    EXPECT_EQ(chain.residues[0].label_asym_id, chain.residues[1].label_asym_id);
    EXPECT_TRUE(s.connections.empty());  // C1-N2 is a polymer link

    // Each model's coordinates follow the regrouped atoms.
    std::map<std::pair<int, std::string>, const OEChem::OEAtomBase*> by_key;
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) by_key[res_atom(&*a)] = &*a;
    int conf_index = 0;
    for (OESystem::OEIter<const OEChem::OEConfBase> conf = mol.GetConfs(); conf; ++conf, ++conf_index) {
        const Model& m = s.models[static_cast<std::size_t>(conf_index)];
        for (const Residue& r : m.chains[0].residues) {
            for (const Atom& a : r.atoms) {
                double xyz[3];
                conf->GetCoords(by_key.at({r.seq_num, a.name}), xyz);
                EXPECT_DOUBLE_EQ(a.xyz.x, xyz[0]) << r.seq_num << a.name;
                EXPECT_DOUBLE_EQ(a.xyz.y, xyz[1]) << r.seq_num << a.name;
            }
        }
    }

    // Bonds name the right atoms, before and after an mmCIF round trip.
    std::set<std::tuple<std::pair<int, std::string>, std::pair<int, std::string>, int>> want;
    for (OESystem::OEIter<const OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        auto x = res_atom(b->GetBgn()), y = res_atom(b->GetEnd());
        if (y < x) std::swap(x, y);
        want.emplace(x, y, static_cast<int>(b->GetOrder()));
    }
    const auto model_bonds = [](const Model& m) {
        std::set<std::tuple<std::pair<int, std::string>, std::pair<int, std::string>, int>> out;
        for (const Bond& b : m.bonds) {
            const Residue& rx = m.chains[b.a.chain].residues[b.a.residue];
            const Residue& ry = m.chains[b.b.chain].residues[b.b.residue];
            std::pair<int, std::string> x{rx.seq_num, rx.atoms[b.a.atom].name};
            std::pair<int, std::string> y{ry.seq_num, ry.atoms[b.b.atom].name};
            if (y < x) std::swap(x, y);
            out.emplace(x, y, b.order);
        }
        return out;
    };
    EXPECT_EQ(model_bonds(s.models[0]), want);
    EXPECT_EQ(model_bonds(s.models[1]), want);

    std::ostringstream text;
    write_mmcif_block(s, text);
    const Structure read = MmcifDocument(text.str(), "w").read_block(0);
    ASSERT_EQ(read.models.size(), 2u);
    EXPECT_EQ(model_bonds(read.models[0]), want);
    OEChem::OEGraphMol back;
    to_oemol(read, 0, back);
    std::set<std::tuple<std::pair<int, std::string>, std::pair<int, std::string>, int>> got;
    for (OESystem::OEIter<const OEChem::OEBondBase> b = back.GetBonds(); b; ++b) {
        auto x = res_atom(b->GetBgn()), y = res_atom(b->GetEnd());
        if (y < x) std::swap(x, y);
        got.emplace(x, y, static_cast<int>(b->GetOrder()));
    }
    EXPECT_EQ(got, want);
}

TEST(FromOEMol, LigandSharingAPolymerNameKeepsIt) {
    // A free GLU next to protein GLU keeps the standard name: no GLU1, no
    // template built from either instance. Its chemistry rides in
    // _oeio_bond and the atom charges.
    const Structure src = read_cif("1crn");
    OEChem::OEGraphMol mol;
    crambin_with_free_glu(mol);
    const Structure s = from_oemol(mol);
    std::size_t glu = 0;
    for (const Residue* r : residues_of(s)) {
        EXPECT_EQ(r->label_comp_id, r->name);
        if (r->name == "GLU") ++glu;
    }
    EXPECT_EQ(glu, 2u);
    EXPECT_EQ(s.components.size(), src.components.size());
    const auto find = [](const Structure& x, const std::string& id) {
        return std::find_if(x.components.begin(), x.components.end(),
                            [&](const Component& c) { return c.id == id; });
    };
    ASSERT_NE(find(s, "GLU"), s.components.end());
    ASSERT_NE(find(src, "GLU"), src.components.end());
    EXPECT_EQ(find(s, "GLU")->has_template, find(src, "GLU")->has_template);

    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure read = MmcifDocument(out.str(), "w").read_block(0);
    for (const Residue* r : residues_of(read)) EXPECT_EQ(r->label_comp_id, r->name);
    OEChem::OEGraphMol back;
    to_oemol(read, 0, back);
    ASSERT_EQ(back.NumAtoms(), mol.NumAtoms());
    const auto ours = oeio::test::atoms_of(back);
    const auto theirs = oeio::test::atoms_of(mol);
    EXPECT_TRUE(oeio::test::bonds_match(back, ours, mol, theirs));
    EXPECT_TRUE(oeio::test::charges_match(ours, theirs));
}

/// A GLY dipeptide of entity 1 and a HEM of entity 2, described as HEME,
/// with \p nonpoly naming HEM's entity: a whole block, data_ line included.
std::string heme_block(const std::string& nonpoly) {
    return "data_heme\n"
           "loop_\n_entity.id\n_entity.type\n_entity.pdbx_description\n"
           "1 polymer PEPTIDE\n2 non-polymer HEME\n"
           "_entity_poly.entity_id 1\n_entity_poly.type 'polypeptide(L)'\n_entity_poly.pdbx_strand_id A\n" +
           nonpoly +
           "loop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n"
           "_atom_site.label_alt_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
           "_atom_site.label_entity_id\n_atom_site.label_seq_id\n_atom_site.pdbx_PDB_ins_code\n"
           "_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n"
           "_atom_site.B_iso_or_equiv\n_atom_site.pdbx_formal_charge\n_atom_site.auth_seq_id\n"
           "_atom_site.auth_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n"
           "_atom_site.pdbx_PDB_model_num\n"
           "ATOM   1 N  N  . GLY A 1 1 ? 0.000 0.000 0.000 1.00 10.00 ? 1 GLY A N  1\n"
           "ATOM   2 C  CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 10.00 ? 1 GLY A CA 1\n"
           "ATOM   3 C  C  . GLY A 1 1 ? 2.009 1.420 0.000 1.00 10.00 ? 1 GLY A C  1\n"
           "ATOM   4 O  O  . GLY A 1 1 ? 1.251 2.390 0.000 1.00 10.00 ? 1 GLY A O  1\n"
           "ATOM   5 N  N  . GLY A 1 2 ? 3.332 1.536 0.000 1.00 10.00 ? 2 GLY A N  1\n"
           "ATOM   6 C  CA . GLY A 1 2 ? 3.988 2.839 0.000 1.00 10.00 ? 2 GLY A CA 1\n"
           "ATOM   7 C  C  . GLY A 1 2 ? 5.504 2.693 0.000 1.00 10.00 ? 2 GLY A C  1\n"
           "ATOM   8 O  O  . GLY A 1 2 ? 6.030 1.580 0.000 1.00 10.00 ? 2 GLY A O  1\n"
           "HETATM 9 FE FE . HEM B 2 . ? 20.000 0.000 0.000 1.00 10.00 ? 101 HEM A FE 1\n"
           "HETATM 10 N NA . HEM B 2 . ? 22.000 0.000 0.000 1.00 10.00 ? 101 HEM A NA 1\n";
}

TEST(FromOEMol, KeptDescribedLigandKeepsItsEntity) {
    // Label ids derived again for a molecule that lost them: HEM keeps the
    // described entity its block names it under, through either category.
    const std::string scheme_only =
        "loop_\n_pdbx_nonpoly_scheme.asym_id\n_pdbx_nonpoly_scheme.entity_id\n_pdbx_nonpoly_scheme.mon_id\n"
        "_pdbx_nonpoly_scheme.ndb_seq_num\n_pdbx_nonpoly_scheme.pdb_seq_num\n_pdbx_nonpoly_scheme.auth_seq_num\n"
        "_pdbx_nonpoly_scheme.pdb_mon_id\n_pdbx_nonpoly_scheme.auth_mon_id\n_pdbx_nonpoly_scheme.pdb_strand_id\n"
        "_pdbx_nonpoly_scheme.pdb_ins_code\nB 2 HEM 1 101 101 HEM HEM A .\n";
    const std::string entity_nonpoly =
        "_pdbx_entity_nonpoly.entity_id 2\n_pdbx_entity_nonpoly.name HEME\n_pdbx_entity_nonpoly.comp_id HEM\n";
    for (const std::string& nonpoly : {entity_nonpoly, scheme_only}) {
        const Structure src = MmcifDocument(heme_block(nonpoly), "heme").read_block(0);
        OEChem::OEGraphMol mol;
        to_oemol(src, 0, mol);
        for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
            OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
            r.SetEntityID("");
            r.SetSubChainID("");
            r.SetSequenceID(0);
            OEChem::OEAtomSetResidue(a, r);
        }
        const Structure s = from_oemol(mol);
        std::size_t hem = 0;
        for (const Residue* r : residues_of(s)) {
            if (r->name != "HEM") continue;
            ++hem;
            EXPECT_EQ(r->entity_id, "2") << nonpoly;
        }
        EXPECT_EQ(hem, 1u);
        ASSERT_EQ(s.entities.size(), 2u) << nonpoly;
        const auto heme = std::find_if(s.entities.begin(), s.entities.end(),
                                       [](const Entity& e) { return e.id == "2"; });
        ASSERT_NE(heme, s.entities.end());
        EXPECT_EQ(heme->description, "HEME");
    }
}

TEST(FromOEMol, BranchedEntityResiduesKeepTheirNames) {
    // Glycans of a branched entity are treated like polymer residues.
    const Structure s = from_oemol(make_nag_pair(true));
    std::vector<std::string> labels;
    for (const Residue* r : residues_of(s)) labels.push_back(r->label_comp_id);
    EXPECT_EQ(labels, (std::vector<std::string>{"NAG", "NAG"}));
    ASSERT_EQ(s.components.size(), 1u);
    EXPECT_EQ(s.components[0].id, "NAG");
    EXPECT_FALSE(s.components[0].has_template);
}

TEST(FromOEMol, GlycanWithoutEntityTypesIsNonPolymer) {
    // OEChem's PDB reader gives no entity types, and a glycan is HETATM with
    // no backbone link, so the non-polymer variant rule applies.
    const Structure s = from_oemol(make_nag_pair(false));
    std::vector<std::string> labels;
    for (const Residue* r : residues_of(s)) labels.push_back(r->label_comp_id);
    EXPECT_EQ(labels, (std::vector<std::string>{"NAG", "NAG1"}));
}

TEST(FromOEMol, RoundTripKeepsTheFileComponents) {
    // Termini (NH3+, OXT, 5' ends) differ in chemistry from inner residues,
    // but polymer residues keep their standard names.
    for (const char* id : {"1crn", "1bna"}) {
        SCOPED_TRACE(id);
        const Structure src = read_cif(id);
        OEChem::OEGraphMol mol;
        to_oemol(src, 0, mol);
        const Structure s = from_oemol(mol);
        std::set<std::string> want, got;
        for (const Component& c : src.components) want.insert(c.id);
        for (const Component& c : s.components) got.insert(c.id);
        EXPECT_EQ(s.components.size(), src.components.size());
        EXPECT_EQ(got, want);
        for (const Chain& c : s.models[0].chains) {
            ASSERT_FALSE(c.residues.empty());
            EXPECT_EQ(c.residues.front().label_comp_id, c.residues.front().name);
            EXPECT_EQ(c.residues.back().label_comp_id, c.residues.back().name);
            for (const Residue& r : c.residues) EXPECT_EQ(r.label_comp_id, r.name);
        }
    }
}

TEST(FromOEMol, TemplatesAreChargedAndReproduceTheMolecule) {
    OEChem::OEGraphMol mol;
    read_pdb("3htb", mol);
    const Structure s = from_oemol(mol);
    for (const Component& c : s.components) {
        if (!c.has_template) continue;
        for (const ComponentAtom& a : c.atoms) EXPECT_TRUE(a.charge.has_value()) << c.id << " " << a.name;
    }
    OEChem::OEGraphMol back;
    to_oemol(s, 0, back);
    ASSERT_EQ(back.NumAtoms(), mol.NumAtoms());
    EXPECT_EQ(back.NumBonds(), mol.NumBonds());
    std::vector<const OEChem::OEAtomBase*> x, y;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) x.push_back(a);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = back.GetAtoms(); a; ++a) y.push_back(a);
    std::size_t charge_diffs = 0, order_diffs = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (x[i]->GetFormalCharge() != y[i]->GetFormalCharge()) ++charge_diffs;
    }
    for (OESystem::OEIter<OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        const OEChem::OEBondBase* other = back.GetBond(y[b->GetBgn()->GetIdx()], y[b->GetEnd()->GetIdx()]);
        if (other == nullptr || other->GetOrder() != b->GetOrder()) ++order_diffs;
    }
    EXPECT_EQ(charge_diffs, 0u);
    EXPECT_EQ(order_diffs, 0u);
}

TEST(FromOEMol, ResidueNamesAreTrimmed) {
    OEChem::OEGraphMol mol;
    read_pdb("1bna", mol);
    const Structure s = from_oemol(mol);
    std::set<std::string> names;
    for (const Residue* r : residues_of(s)) names.insert(r->name);
    EXPECT_TRUE(names.count("DC"));
    EXPECT_FALSE(names.count(" DC"));
    for (const Residue* r : residues_of(s))
        for (const Atom& a : r->atoms) EXPECT_EQ(a.name.find(' '), std::string::npos) << a.name;
}

TEST(FromOEMol, MultiConformerBecomesModels) {
    OEChem::OEMol mc;
    // read 1l2y models 1 and 2 as two conformers of one OEMol
    build_two_conformer_mol(mc);  // helper: OEReadMolecule twice, add the second's coords as a conformer
    Structure s = from_oemol(mc);
    ASSERT_EQ(s.models.size(), 2u);
    EXPECT_EQ(s.models[1].number, 2);
    EXPECT_EQ(s.models[0].number, 1);
    ASSERT_EQ(s.models[1].chains.size(), s.models[0].chains.size());
    const Atom& a0 = s.models[0].chains[0].residues[0].atoms[0];
    const Atom& a1 = s.models[1].chains[0].residues[0].atoms[0];
    EXPECT_EQ(a0.name, a1.name);
    EXPECT_NE(a0.xyz.x, a1.xyz.x);
}

/// `_oeio_bond` data rows of \p text, counted by their model_num.
std::map<std::string, std::size_t> oeio_bond_rows_per_model(const std::string& text) {
    std::map<std::string, std::size_t> out;
    std::istringstream in(text);
    std::string line;
    bool rows = false;
    while (std::getline(in, line)) {
        if (line.rfind("_oeio_bond.pdbx_aromatic_flag", 0) == 0) {
            rows = true;
            continue;
        }
        if (!rows) continue;
        if (line.empty() || line[0] == '#' || line[0] == '_' || line.rfind("loop_", 0) == 0) break;
        ++out[line.substr(0, line.find(' '))];
    }
    return out;
}

TEST(FromOEMol, ConformerBondsSurviveMmcifPerModel) {
    OEChem::OEMol mc;
    build_two_conformer_mol(mc);
    const Structure s = from_oemol(mc);
    ASSERT_EQ(s.models.size(), 2u);
    std::ostringstream out;
    write_mmcif_block(s, out);
    const std::map<std::string, std::size_t> want{{"1", mc.NumBonds()}, {"2", mc.NumBonds()}};
    EXPECT_EQ(oeio_bond_rows_per_model(out.str()), want);

    const Structure read = MmcifDocument(out.str(), "w").read_block(0);
    ASSERT_EQ(read.models.size(), 2u);
    const auto as_tuples = [](const std::vector<Bond>& bonds) {
        std::vector<std::tuple<std::size_t, std::size_t, std::size_t, std::size_t, std::size_t, std::size_t, int,
                               bool>>
            out;
        for (const Bond& b : bonds)
            out.emplace_back(b.a.chain, b.a.residue, b.a.atom, b.b.chain, b.b.residue, b.b.atom, b.order, b.aromatic);
        return out;
    };
    for (std::size_t mi = 0; mi < 2; ++mi) {
        SCOPED_TRACE(mi);
        EXPECT_EQ(read.models[mi].number, static_cast<int>(mi) + 1);
        ASSERT_EQ(read.models[mi].bonds.size(), mc.NumBonds());
        EXPECT_EQ(as_tuples(read.models[mi].bonds), as_tuples(s.models[mi].bonds));
        OEChem::OEGraphMol back;
        to_oemol(read, mi, back);
        ASSERT_EQ(back.NumAtoms(), mc.NumAtoms());
        const auto ours = oeio::test::atoms_of(back);
        const auto theirs = oeio::test::atoms_of(mc);
        EXPECT_TRUE(oeio::test::bonds_match(back, ours, mc, theirs));
        EXPECT_TRUE(oeio::test::charges_match(ours, theirs));
    }
}

TEST(FromOEMol, LaterModelWithoutHeader) {
    // OEChem gives title and PDB pairs to the first model only.
    OEChem::oemolistream ifs(oeio::test::fixture_path("1l2y.pdb.gz"));
    OEChem::OEGraphMol first, second;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, first));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, second));
    const Structure s = from_oemol(second);
    ASSERT_EQ(s.models.size(), 1u);
    EXPECT_EQ(s.models[0].number, 2);
    EXPECT_TRUE(s.meta.model_numbers_explicit);
    EXPECT_TRUE(s.meta.id_code.empty());
    EXPECT_FALSE(residues_of(s).empty());
}

TEST(FromOEMol, HeaderlessOnlyWithoutTitlePairsAndBlock) {
    // Records 2..N of a multi-model PDB file come from OEChem with no title,
    // no pairs and no MMCIF block; any one of them gives the record a header.
    OEChem::oemolistream ifs(oeio::test::fixture_path("1l2y.pdb.gz"));
    OEChem::OEGraphMol first, second;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, first));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, second));
    EXPECT_FALSE(from_oemol(first).meta.headerless);
    EXPECT_TRUE(from_oemol(second).meta.headerless);

    OEChem::OEGraphMol titled(second);
    titled.SetTitle("docked pose");
    EXPECT_FALSE(from_oemol(titled).meta.headerless);

    OEChem::OEGraphMol paired(second);
    OEChem::OEAddPDBData(paired, "REMARK", "   1 POSE 1");
    EXPECT_FALSE(from_oemol(paired).meta.headerless);

    OEChem::OEGraphMol blocked(second);
    OEChem::OESetMMCIFData(blocked, "data_x\n_entry.id X\n");
    EXPECT_FALSE(from_oemol(blocked).meta.headerless);
}

TEST(FromOEMol, MetalLinksSurviveTheBridge) {
    // to_oemol does not bond metalc partners, so the links live only in the
    // metadata; the connections derived from bonds must not replace them.
    const Structure src = read_cif("2buk");
    ASSERT_EQ(count_type(src, "metalc"), 9u);
    OEChem::OEGraphMol mol;
    to_oemol(src, 0, mol);
    const Structure s = from_oemol(mol);
    EXPECT_EQ(count_type(s, "metalc"), 9u);
    EXPECT_EQ(s.connections.size(), src.connections.size());

    // The same after an edit forces the PDB pairs to win.
    OEChem::OEDeletePDBData(mol, "SEQRES");
    const Structure edited = from_oemol(mol);
    EXPECT_EQ(count_type(edited, "metalc"), 9u);
    EXPECT_EQ(edited.connections.size(), src.connections.size());
}

TEST(FromOEMol, DisulfideBondsBecomeConnectionsOnce) {
    OEChem::OEGraphMol mol;
    read_pdb("1crn", mol);
    const Structure with_records = from_oemol(mol);
    EXPECT_EQ(count_type(with_records, "disulf"), 3u);
    EXPECT_EQ(with_records.connections.size(), 3u);

    OEChem::OEClearPDBData(mol);
    const Structure bare = from_oemol(mol);
    ASSERT_EQ(count_type(bare, "disulf"), 3u);
    const Connection& c = bare.connections[0];
    EXPECT_EQ(c.p1.atom, "SG");
    EXPECT_EQ(c.p1.element, "S");
    EXPECT_EQ(c.p1.res.name, "CYS");
    ASSERT_TRUE(c.distance.has_value());
    EXPECT_NEAR(*c.distance, 2.0, 0.1);
}

TEST(FromOEMol, NoPairsStillDerivesConnections) {
    // 1CRN without its three SSBOND records: the PDB pairs win, so the
    // perceived disulfide bonds give no connections.
    OEChem::OEGraphMol mol;
    read_pdb("1crn", mol);
    ASSERT_TRUE(OEChem::OEDeletePDBData(mol, "SSBOND"));
    const Structure paired = from_oemol(mol);
    EXPECT_EQ(paired.connections.size(), 0u);
    EXPECT_FALSE(paired.models[0].bonds.empty());

    // An MMCIF block without `_struct_conn` wins the same way.
    OEChem::OEClearPDBData(mol);
    OEChem::OESetMMCIFData(mol, "data_1CRN\n_entry.id 1CRN\n");
    EXPECT_EQ(from_oemol(mol).connections.size(), 0u);

    // A molecule with neither still derives them from its bonds.
    OEChem::OEClearMMCIFData(mol);
    const Structure bare = from_oemol(mol);
    EXPECT_EQ(count_type(bare, "disulf"), 3u);
    EXPECT_EQ(bare.connections.size(), 3u);
}

TEST(FromOEMol, BondsBetweenDifferentAlternatesAreNotConnections) {
    // With ALTLOC, OEChem's Connect bonds CYS 12 SG of one alternate to CYS 63
    // SG of the other; the two never coexist, so no disulfide joins them.
    const Structure src = read_cif("1aho");
    ASSERT_EQ(count_type(src, "disulf"), 5u);
    OEChem::OEGraphMol mol;
    to_oemol(src, 0, mol, OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC);
    const Structure s = from_oemol(mol);
    EXPECT_EQ(count_type(s, "disulf"), 5u);
    for (const Connection& c : s.connections) {
        EXPECT_TRUE(c.p1.alt_loc == ' ' || c.p2.alt_loc == ' ' || c.p1.alt_loc == c.p2.alt_loc)
            << c.p1.res.seq_num << c.p1.alt_loc << " - " << c.p2.res.seq_num << c.p2.alt_loc;
    }
    // Without the header connections, the bonds alone give the same answer.
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    const Structure bare = from_oemol(mol);
    EXPECT_EQ(count_type(bare, "disulf"), 5u);
}

TEST(FromOEMol, PdbReadRepairsCompndAndAlignsWithoutIt) {
    OEChem::OEGraphMol mol;
    read_pdb("3htb", mol);
    const Structure s = from_oemol(mol);
    for (const auto& r : s.extra_pdb_records) EXPECT_NE(r.first, "COMPND") << r.second;
    ASSERT_FALSE(s.entities.empty());
    EXPECT_FALSE(s.entities[0].compnd.empty());

    // Without COMPND, SEQRES makes its own entity, which the chain's residues join.
    OEChem::OEDeletePDBData(mol, "COMPND");
    const Structure t = from_oemol(mol);
    const Residue& first = t.models[0].chains[0].residues[0];
    ASSERT_FALSE(first.entity_id.empty());
    const auto e = std::find_if(t.entities.begin(), t.entities.end(),
                                [&](const Entity& x) { return x.id == first.entity_id; });
    ASSERT_NE(e, t.entities.end());
    EXPECT_FALSE(e->sequence.empty());
    EXPECT_EQ(first.label_seq_id, 1);
    std::set<std::string> ids;
    for (const Entity& x : t.entities) EXPECT_TRUE(ids.insert(x.id).second) << "duplicate entity " << x.id;
}

TEST(FromOEMol, PairsWinDropsExtraItemsOfRemovedRows) {
    const Structure src = read_cif("3htb");
    ASSERT_FALSE(src.helices.empty());
    ASSERT_TRUE(src.extra_items.count("_struct_conf"));
    OEChem::OEGraphMol mol;
    to_oemol(src, 0, mol);
    ASSERT_TRUE(OEChem::OEDeletePDBData(mol, "HELIX "));  // tags are padded to six
    const Structure s = from_oemol(mol);
    EXPECT_TRUE(s.helices.empty());
    EXPECT_FALSE(s.extra_items.count("_struct_conf"));
    EXPECT_FALSE(s.meta.pdb_text_upper);  // the pairs' verbatim text now leads
}

TEST(FromOEMol, NonBackboneBondsBecomeCovaleAndMetalc) {
    OEChem::OEGraphMol mol = make_variant_peptide();
    OEChem::OEAtomBase* cb = nullptr;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        if (std::string(a->GetName()) == " CB ") cb = a;
    ASSERT_NE(cb, nullptr);
    OEChem::OEAtomBase* lig = add_atom(mol, " C1 ", OEChem::OEElemNo::C, "LIG", 10, 40.0);
    OEChem::OEAtomBase* zn = add_atom(mol, "ZN  ", OEChem::OEElemNo::Zn, "ZN", 11, 50.0);
    for (OEChem::OEAtomBase* a : {lig, zn}) {
        OEChem::OEResidue r = OEChem::OEAtomGetResidue(a);
        r.SetHetAtom(true);
        OEChem::OEAtomSetResidue(a, r);
    }
    mol.NewBond(cb, lig, 1);
    mol.NewBond(lig, zn, 1);
    const Structure s = from_oemol(mol);
    ASSERT_EQ(s.connections.size(), 2u);
    EXPECT_EQ(s.connections[0].type, "covale");
    EXPECT_EQ(s.connections[0].p1.res.name, "ALA");
    EXPECT_EQ(s.connections[0].p2.res.name, "LIG");
    EXPECT_EQ(s.connections[1].type, "metalc");
    EXPECT_EQ(s.connections[1].p2.element, "ZN");
    std::set<std::string> subchains;
    for (const Residue* r : residues_of(s)) subchains.insert(r->label_asym_id);
    EXPECT_EQ(subchains.size(), 3u);  // the peptide, LIG, ZN
}

TEST(FromOEMol, BondsComeFromTheMolecule) {
    OEChem::OEGraphMol mol = make_variant_peptide();
    const Structure s = from_oemol(mol);
    ASSERT_EQ(s.models[0].bonds.size(), mol.NumBonds());
    std::size_t doubles = 0;
    for (const Bond& b : s.models[0].bonds) {
        EXPECT_EQ(b.source, BondSource::PERCEIVED);
        if (b.order == 2) ++doubles;
    }
    EXPECT_EQ(doubles, 3u);
}

OEChem::OEAtomBase* atom_in(OEChem::OEMolBase& mol, int res_num, const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        std::string n = a->GetName();
        n.erase(std::remove(n.begin(), n.end(), ' '), n.end());
        if (OEChem::OEAtomGetResidue(a).GetResidueNumber() == res_num && n == name) return a;
    }
    return nullptr;
}

TEST(FromOEMol, EditedChemistrySurvivesMmcif) {
    // Hand-edited polymer chemistry, which no residue template can express
    // per instance, rides in _oeio_bond and the atom charges.
    const Structure src = read_cif("1crn");
    OEChem::OEGraphMol edited;
    to_oemol(src, 0, edited);

    // Neutral N terminus.
    OEChem::OEAtomBase* n1 = atom_in(edited, 1, "N");
    ASSERT_NE(n1, nullptr);
    ASSERT_EQ(n1->GetFormalCharge(), 1);
    n1->SetFormalCharge(0);
    // ARG 10: the guanidinium double bond and charge move to the other NH.
    OEChem::OEAtomBase* cz = atom_in(edited, 10, "CZ");
    OEChem::OEAtomBase* nh1 = atom_in(edited, 10, "NH1");
    OEChem::OEAtomBase* nh2 = atom_in(edited, 10, "NH2");
    ASSERT_TRUE(cz && nh1 && nh2);
    OEChem::OEBondBase* b1 = edited.GetBond(cz, nh1);
    OEChem::OEBondBase* b2 = edited.GetBond(cz, nh2);
    ASSERT_TRUE(b1 && b2);
    ASSERT_NE(b1->GetOrder(), b2->GetOrder());
    const unsigned int o1 = b1->GetOrder();
    b1->SetOrder(b2->GetOrder());
    b2->SetOrder(o1);
    const int q1 = nh1->GetFormalCharge();
    nh1->SetFormalCharge(nh2->GetFormalCharge());
    nh2->SetFormalCharge(q1);
    // Protonated ASP 43.
    OEChem::OEAtomBase* od1 = atom_in(edited, 43, "OD1");
    OEChem::OEAtomBase* od2 = atom_in(edited, 43, "OD2");
    ASSERT_TRUE(od1 && od2);
    ASSERT_EQ(od1->GetFormalCharge() + od2->GetFormalCharge(), -1);
    od1->SetFormalCharge(0);
    od2->SetFormalCharge(0);
    OEChem::OEAssignImplicitHydrogens(edited);

    const Structure s = from_oemol(edited);
    for (const Residue* r : residues_of(s))
        for (const Atom& a : r->atoms) EXPECT_TRUE(a.charge.has_value()) << r->name << r->seq_num << " " << a.name;
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure read = MmcifDocument(out.str(), "w").read_block(0);
    OEChem::OEGraphMol back;
    to_oemol(read, 0, back);

    ASSERT_EQ(back.NumAtoms(), edited.NumAtoms());
    const auto ours = oeio::test::atoms_of(back);
    const auto theirs = oeio::test::atoms_of(edited);
    EXPECT_TRUE(oeio::test::atoms_match(ours, theirs, back, edited));
    EXPECT_TRUE(oeio::test::bonds_match(back, ours, edited, theirs));
    EXPECT_TRUE(oeio::test::charges_match(ours, theirs));
    for (std::size_t i = 0; i < ours.size(); ++i)
        EXPECT_EQ(ours[i]->GetImplicitHCount(), theirs[i]->GetImplicitHCount()) << i;

    // The written file names residues as wwPDB does.
    for (const Residue* r : residues_of(read)) EXPECT_EQ(r->label_comp_id, r->name);
    std::set<std::string> want, got;
    for (const Component& c : src.components) want.insert(c.id);
    for (const Component& c : read.components) got.insert(c.id);
    EXPECT_EQ(got, want);
}


/// spec 10.1, end to end: pass 2 keeps the MMCIF block's _entry.id, and the
/// pairs' non-re-renderable HEADER holds another 4-character id. The HEADER's
/// id is the one written, so the verbatim line survives mmCIF.
TEST(FromOEMol, LooseHeaderIdReplacesTheBlockEntryId) {
    OEChem::OEGraphMol mol;
    add_atom(mol, "N", OEChem::OEElemNo::N, "GLY", 1, 0.0);
    add_atom(mol, "CA", OEChem::OEElemNo::C, "GLY", 1, 1.458);
    add_atom(mol, "C", OEChem::OEElemNo::C, "GLY", 1, 2.009);
    add_atom(mol, "O", OEChem::OEElemNo::O, "GLY", 1, 3.0);
    const std::string header = "    TRANSFERASE                             2007-08-20  1ABC";
    OEChem::OEAddPDBData(mol, "HEADER", header);
    OEChem::OESetMMCIFData(mol, "data_OLD1\n_entry.id OLD1\n");
    const Structure s = from_oemol(mol);
    std::ostringstream written;
    write_mmcif_block(s, written);
    // The block name stays data_OLD1; only the entry id follows the HEADER.
    EXPECT_NE(written.str().find("_entry.id 1ABC\n"), std::string::npos) << written.str();
    const Structure back = MmcifDocument(written.str(), "w").read_block(0);
    std::vector<std::string> headers;
    for (const PdbRecord& r : to_pdb_records(back)) if (r.first == "HEADER") headers.push_back(r.second);
    EXPECT_EQ(headers, (std::vector<std::string>{header}));
}

/// An mmCIF-origin molecule (block with _entry.id 1ABC) whose HEADER pair is
/// edited to idCode 2XYZ, in the form that re-renders as wwPDB's: the
/// written _entry.id follows the edit, not the block.
TEST(FromOEMol, RenderedHeaderIdReplacesTheBlockEntryId) {
    OEChem::OEGraphMol mol;
    add_atom(mol, "N", OEChem::OEElemNo::N, "GLY", 1, 0.0);
    add_atom(mol, "CA", OEChem::OEElemNo::C, "GLY", 1, 1.458);
    add_atom(mol, "C", OEChem::OEElemNo::C, "GLY", 1, 2.009);
    add_atom(mol, "O", OEChem::OEElemNo::O, "GLY", 1, 3.0);
    OEChem::OEAddPDBData(mol, "HEADER", "    TRANSFERASE                             20-AUG-07   2XYZ");
    OEChem::OESetMMCIFData(mol, "data_1ABC\n_entry.id 1ABC\n");
    const Structure s = from_oemol(mol);
    EXPECT_TRUE(s.meta.header_verbatim.empty());
    std::ostringstream written;
    write_mmcif_block(s, written);
    EXPECT_NE(written.str().find("_entry.id 2XYZ\n"), std::string::npos) << written.str();
    EXPECT_EQ(written.str().find("_entry.id 1ABC"), std::string::npos) << written.str();
}

/// Median of five from_oemol runs on the PDB file named by OEIO_TIMING_PDB
/// (spec 10.1 timing gate). Skipped when the variable is unset, so ctest
/// stays independent of the download.
TEST(Timing, FromOemolMedianOfFive) {
    const char* path = std::getenv("OEIO_TIMING_PDB");
    if (path == nullptr) GTEST_SKIP() << "OEIO_TIMING_PDB not set";
    OEChem::oemolistream ifs(path);
    OEChem::OEGraphMol mol;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol)) << path;
    std::vector<double> seconds;
    for (int i = 0; i < 5; ++i) {
        const auto start = std::chrono::steady_clock::now();
        const Structure s = from_oemol(mol);
        ASSERT_FALSE(s.models.empty());
        seconds.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    std::sort(seconds.begin(), seconds.end());
    std::cout << "from_oemol median " << seconds[2] << " s\n";
}

}  // namespace
