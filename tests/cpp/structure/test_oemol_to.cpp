#include <gtest/gtest.h>
#include <oechem.h>

#include <algorithm>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "oeio/exceptions.h"
#include "oeio/structure/mmcif.h"
#include "oeio/structure/mmcif_write.h"
#include "oeio/structure/oemol_bridge.h"
#include "oeio/structure/pdb_records.h"
#include "../support/fixtures.h"
#include "../../../src/structure/mmcif_carriers.h"
#include "../../../src/structure/oemol_internal.h"

namespace {
using namespace oeio::structure;

Structure schrodinger() {
    return MmcifDocument(read_text_file(oeio::test::fixture_path("schrodinger_style.cif")), "s").read_block(0);
}

TEST(ToOEMol, SchrodingerReadsEveryResidueWithTemplateChemistry) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    std::set<std::pair<std::string, int>> residues;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        residues.insert({r.GetName(), r.GetResidueNumber()});
        EXPECT_EQ(r.GetExtChainID(), "R");
    }
    EXPECT_EQ(residues.size(), 7u);
    // acetate C=O double bond and O- charge come from the template/file
    bool found_double = false; int lig_charge = 0;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        if (std::string(OEChem::OEAtomGetResidue(a).GetName()) != "LIG") continue;
        lig_charge += a->GetFormalCharge();
        for (OESystem::OEIter<OEChem::OEBondBase> b = a->GetBonds(); b; ++b)
            if (b->GetOrder() == 2) found_double = true;
    }
    EXPECT_TRUE(found_double);
    EXPECT_EQ(lig_charge, -1);
    // peptide bonds exist between consecutive residues of each segment
    EXPECT_GT(mol.NumBonds(), mol.NumAtoms() - 3);
}

TEST(ToOEMol, SingleModelGetsModelZeroAndFragmentsFromSegments) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    std::set<int> frags;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        EXPECT_EQ(OEChem::OEAtomGetResidue(a).GetModelNumber(), 0);
        frags.insert(OEChem::OEAtomGetResidue(a).GetFragmentNumber());
    }
    EXPECT_EQ(frags, (std::set<int>{1, 2, 3}));
}

TEST(ToOEMol, PdbPairsAndMmcifBlockAttached) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    bool seqres = false;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p)
        if (std::string(p->GetTag()) == "SEQRES") seqres = true;
    EXPECT_TRUE(seqres);
    EXPECT_TRUE(OEChem::OEHasMMCIFData(mol));
    EXPECT_NE(OEChem::OEGetMMCIFData(mol).find("_entity_poly_seq"), std::string::npos);
    EXPECT_EQ(OEChem::OEGetMMCIFData(mol).find("_atom_site."), std::string::npos);
}

/// A tokenless unsequenced entity listed on A,C with atoms on A (spec 10.3).
std::string tokenless_unsequenced(const std::string& strands) {
    return std::string(R"(data_t
_entity.id 1
_entity.type polymer
_entity.pdbx_description 'TEST PROTEIN'
_entity_poly.entity_id 1
_entity_poly.type 'polypeptide(L)'
_entity_poly.pdbx_strand_id )") + strands + R"(
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)" + oeio::test::MINIMAL_ATOMS;
}

TEST(ToOEMol, BlockRecordsAtomChainsOfTokenlessUnsequencedEntities) {
    const Structure s = MmcifDocument(tokenless_unsequenced("A,C"), "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_TRUE(s.entities[0].compnd.empty());
    ASSERT_TRUE(s.entities[0].sequence.empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = OEChem::OEGetMMCIFData(mol);
    EXPECT_EQ(ParsedMetadata(block).entity_atom_chains(),
              (std::map<std::string, std::vector<std::string>>{{"1", {"A"}}}))
        << block;
    // mmCIF files never carry it.
    std::ostringstream file;
    write_mmcif_block(s, file);
    EXPECT_EQ(file.str().find("_oeio_entity_atom_chains"), std::string::npos) << file.str();
}

TEST(ToOEMol, BlockRecordsNoAtomChainsForSequencedEntities) {
    // The same tokenless entity with a sequence: SEQRES names its strands.
    std::string cif = tokenless_unsequenced("A,C");
    const std::string poly = "_entity_poly.pdbx_strand_id A,C\n";
    cif.replace(cif.find(poly), poly.size(),
                poly + "_entity_poly_seq.entity_id 1\n_entity_poly_seq.num 1\n_entity_poly_seq.mon_id GLY\n");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_EQ(s.entities[0].sequence, (std::vector<std::string>{"GLY"}));
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(OEChem::OEGetMMCIFData(mol).find("_oeio_entity_atom_chains"), std::string::npos);
}

TEST(ToOEMol, BlockRecordsNullAtomChainsForAnAtomlessEntity) {
    // Entity 3 is a tokenless unsequenced polymer listed on D with no atoms.
    const std::string cif = std::string(R"(data_t
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer 'TEST PROTEIN'
3 polymer OTHER
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_strand_id
1 'polypeptide(L)' A
3 'polypeptide(L)' D
_oeio_structure.compnd_absent yes
loop_
_oeio_pdb_record.ordinal
_oeio_pdb_record.tag
_oeio_pdb_record.value
1 COMPND '    LYSOZYME FROM AN OLDER PROGRAM'
)") + oeio::test::MINIMAL_ATOMS;
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    const auto atomless = std::find_if(s.entities.begin(), s.entities.end(),
                                       [](const Entity& e) { return e.id == "3"; });
    ASSERT_NE(atomless, s.entities.end());
    ASSERT_TRUE(atomless->compnd.empty());
    ASSERT_TRUE(atomless->sequence.empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = OEChem::OEGetMMCIFData(mol);
    EXPECT_EQ(ParsedMetadata(block).entity_atom_chains(),
              (std::map<std::string, std::vector<std::string>>{{"1", {"A"}}, {"3", {}}}))
        << block;
    EXPECT_NE(block.find("\n3 ?\n"), std::string::npos) << block;
}

TEST(ToOEMol, BlockRecordsNoAtomChainsForEntitiesWithCompndTokens) {
    // Without compnd_absent the reader derives COMPND tokens for the entity.
    std::string cif = tokenless_unsequenced("A,C");
    const std::string absent = "_oeio_structure.compnd_absent yes\n";
    ASSERT_NE(cif.find(absent), std::string::npos);
    cif.replace(cif.find(absent), absent.size(), "");
    const Structure s = MmcifDocument(cif, "t").read_block(0);
    ASSERT_FALSE(s.entities.empty());
    ASSERT_FALSE(s.entities[0].compnd.empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(OEChem::OEGetMMCIFData(mol).find("_oeio_entity_atom_chains"), std::string::npos);
}

/// The block records the name the SEQRES pairs used for every sequence id,
/// unmapped ones included (spec 10.5); an mmCIF file never carries it.
TEST(ToOEMol, BlockRecordsSeqresNames) {
    const Structure s = schrodinger();
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    const std::string block = OEChem::OEGetMMCIFData(mol);
    EXPECT_EQ(ParsedMetadata(block).seqres_names(),
              (std::map<std::string, std::string>{{"ALA1", "ALA"}, {"CYS", "CYS"}, {"GLY", "GLY"}, {"SER1", "SER"}}))
        << block;
    std::ostringstream file;
    write_mmcif_block(s, file);
    EXPECT_EQ(file.str().find("_oeio_seqres_names"), std::string::npos) << file.str();
}

TEST(ToOEMol, FlagMatrixEachFlagGatesOnlyItsStep) {
    // 1CRN's wwPDB templates carry no charges, so they add no bonds and only
    // perception decides orders and charges.
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("1crn.cif.gz")), "c").read_block(0);
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol all; to_oemol(s, 0, all, F::DEFAULT);
    OEChem::OEGraphMol noconn; to_oemol(s, 0, noconn, F::DEFAULT & ~F::Connect);
    EXPECT_LT(noconn.NumBonds(), all.NumBonds());
    OEChem::OEGraphMol noorder; to_oemol(s, 0, noorder, F::DEFAULT & ~F::BondOrder);
    for (OESystem::OEIter<OEChem::OEBondBase> b = noorder.GetBonds(); b; ++b) EXPECT_EQ(b->GetOrder(), 1u);
    OEChem::OEGraphMol nocharge; to_oemol(s, 0, nocharge, F::DEFAULT & ~F::FormalCrg);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = nocharge.GetAtoms(); a; ++a) EXPECT_EQ(a->GetFormalCharge(), 0);
    OEChem::OEGraphMol nosec; to_oemol(s, 0, nosec, F::DEFAULT & ~F::SecStruct);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = nosec.GetAtoms(); a; ++a)
        EXPECT_EQ(OEChem::OEAtomGetResidue(a).GetSecondaryStructure(), 0);
    // The defaults find 1CRN's rings and hydrogens, so their absence below is
    // the gate at work.
    bool ring = false, hydrogen = false;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = all.GetAtoms(); a; ++a) {
        ring = ring || a->IsInRing();
        hydrogen = hydrogen || a->GetImplicitHCount() > 0;
    }
    EXPECT_TRUE(ring && hydrogen);
    // Bond-order perception finds rings itself, so the Rings step shows only
    // with BondOrder off: noorder (above) has rings, norings has none.
    bool noorder_ring = false;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = noorder.GetAtoms(); a; ++a) noorder_ring = noorder_ring || a->IsInRing();
    EXPECT_TRUE(noorder_ring);
    OEChem::OEGraphMol norings; to_oemol(s, 0, norings, F::DEFAULT & ~F::Rings & ~F::BondOrder);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = norings.GetAtoms(); a; ++a) EXPECT_FALSE(a->IsInRing());
    for (OESystem::OEIter<OEChem::OEBondBase> b = norings.GetBonds(); b; ++b) EXPECT_FALSE(b->IsInRing());
    OEChem::OEGraphMol noh; to_oemol(s, 0, noh, F::DEFAULT & ~F::ImplicitH);
    for (OESystem::OEIter<OEChem::OEAtomBase> a = noh.GetAtoms(); a; ++a) EXPECT_EQ(a->GetImplicitHCount(), 0u);
}

std::string trimmed(const std::string& s) {
    const auto b = s.find_first_not_of(' ');
    return b == std::string::npos ? std::string() : s.substr(b, s.find_last_not_of(' ') - b + 1);
}

OEChem::OEAtomBase* atom_named(OEChem::OEMolBase& mol, int res_num, const std::string& name) {
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        if (OEChem::OEAtomGetResidue(a).GetResidueNumber() == res_num && trimmed(a->GetName()) == name) return a;
    return nullptr;
}

Residue& lig(Structure& s) {
    for (Chain& c : s.models[0].chains)
        for (Residue& r : c.residues)
            if (r.name == "LIG") return r;
    throw std::runtime_error("no LIG");
}

TEST(ToOEMol, FileTemplatesSurvivePerception) {
    // Spec 5.4 assumption: perception does not damage template bonds in ways
    // the overlay cannot repair.
    Structure s = schrodinger();
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::map<std::string, const Component*> comps;
    for (const Component& c : s.components) comps[c.id] = &c;
    int checked = 0;
    for (const Chain& ch : s.models[0].chains) {
        for (const Residue& r : ch.residues) {
            const Component& c = *comps.at(r.label_comp_id);
            for (const ComponentBond& b : c.bonds) {
                OEChem::OEAtomBase* a1 = atom_named(mol, r.seq_num, b.atom1);
                OEChem::OEAtomBase* a2 = atom_named(mol, r.seq_num, b.atom2);
                ASSERT_TRUE(a1 && a2) << r.name << r.seq_num << " " << b.atom1 << "-" << b.atom2;
                OEChem::OEBondBase* bond = mol.GetBond(a1, a2);
                ASSERT_NE(bond, nullptr) << r.name << r.seq_num << " " << b.atom1 << "-" << b.atom2;
                EXPECT_EQ(bond->GetOrder(), static_cast<unsigned int>(b.order))
                    << r.name << r.seq_num << " " << b.atom1 << "-" << b.atom2;
                ++checked;
            }
            for (const Atom& at : r.atoms)
                EXPECT_EQ(atom_named(mol, r.seq_num, at.name)->GetFormalCharge(), at.charge.value())
                    << r.name << r.seq_num << " " << at.name;
        }
    }
    EXPECT_EQ(checked, 59);  // every template bond of the seven residues
}

TEST(ToOEMol, ReadTemplatesSupplyOrdersAndChargesWithoutPerception) {
    // With bond-order and charge perception off, only the templates the
    // reader filled can make C1=O1 double and O2 -1.
    Structure s = schrodinger();
    for (Atom& a : lig(s).atoms) a.charge.reset();
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::BondOrder & ~F::FormalCrg);
    OEChem::OEAtomBase* c1 = atom_named(mol, 401, "C1");
    EXPECT_EQ(mol.GetBond(c1, atom_named(mol, 401, "O1"))->GetOrder(), 2u);
    EXPECT_EQ(mol.GetBond(c1, atom_named(mol, 401, "O2"))->GetOrder(), 1u);
    EXPECT_EQ(atom_named(mol, 401, "O2")->GetFormalCharge(), -1);
    EXPECT_EQ(atom_named(mol, 401, "O1")->GetFormalCharge(), 0);
}

/// Atom charges, implicit H and aromaticity in creation order, and every bond
/// as (lower index, higher index) -> (order, aromatic).
struct Topology {
    std::vector<std::tuple<int, unsigned int, bool>> atoms;
    std::map<std::pair<unsigned int, unsigned int>, std::pair<unsigned int, bool>> bonds;
};

Topology topology_of(OEChem::OEMolBase& mol) {
    Topology t;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        t.atoms.emplace_back(a->GetFormalCharge(), a->GetImplicitHCount(), a->IsAromatic());
    for (OESystem::OEIter<OEChem::OEBondBase> b = mol.GetBonds(); b; ++b) {
        const unsigned int i = b->GetBgnIdx(), j = b->GetEndIdx();
        t.bonds[{std::min(i, j), std::max(i, j)}] = {b->GetOrder(), b->IsAromatic()};
    }
    return t;
}

TEST(ToOEMol, ChargelessWwpdbTemplatesLeaveTopologyToPerception) {
    // Decision 8: wwPDB templates have no charges, so they are data only and
    // to_oemol gives what the same Structure without templates gives.
    for (const char* name : {"1crn.cif.gz", "3htb.cif.gz", "1l2y.cif.gz", "1bna.cif.gz", "1aho.cif.gz",
                             "2buk.cif.gz"}) {
        const Structure with = MmcifDocument(read_text_file(oeio::test::fixture_path(name)), name).read_block(0);
        Structure without = with;
        std::size_t cleared = 0;
        for (Component& c : without.components) {
            cleared += c.has_template ? 1 : 0;
            c.has_template = false;
            c.atoms.clear();
            c.bonds.clear();
        }
        ASSERT_GT(cleared, 0u) << name;
        for (const unsigned int flags :
             {OEChem::OEIFlavor::MMCIF::DEFAULT,
              OEChem::OEIFlavor::MMCIF::DEFAULT & ~OEChem::OEIFlavor::MMCIF::BondOrder}) {
            OEChem::OEGraphMol a, b;
            to_oemol(with, 0, a, flags);
            to_oemol(without, 0, b, flags);
            const Topology ta = topology_of(a), tb = topology_of(b);
            EXPECT_EQ(ta.atoms, tb.atoms) << name << " flags " << flags;
            EXPECT_EQ(ta.bonds, tb.bonds) << name << " flags " << flags;
        }
    }
}

Component& lig_component(Structure& s) {
    return *std::find_if(s.components.begin(), s.components.end(),
                         [](const Component& x) { return x.id == "LIG"; });
}

TEST(ToOEMol, TemplateMissingOneChargeIsNotApplied) {
    // Same setup as ReadTemplatesSupplyOrdersAndChargesWithoutPerception, but
    // one template atom has no charge: neither the template bonds nor the
    // overlay may act, so C1-O1 stays single, O2 uncharged and C2-H21 kept.
    Structure s = schrodinger();
    for (Atom& a : lig(s).atoms) a.charge.reset();
    Component& c = lig_component(s);
    c.atoms.back().charge.reset();  // H23
    c.bonds.erase(std::remove_if(c.bonds.begin(), c.bonds.end(),
                                 [](const ComponentBond& b) { return b.atom2 == "H21"; }),
                  c.bonds.end());
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::BondOrder & ~F::FormalCrg);
    OEChem::OEAtomBase* c1 = atom_named(mol, 401, "C1");
    EXPECT_EQ(mol.GetBond(c1, atom_named(mol, 401, "O1"))->GetOrder(), 1u);
    EXPECT_EQ(atom_named(mol, 401, "O2")->GetFormalCharge(), 0);
    EXPECT_NE(mol.GetBond(atom_named(mol, 401, "C2"), atom_named(mol, 401, "H21")), nullptr);
}

TEST(ToOEMol, TemplateWithoutAtomsIsNotApplied) {
    // A bonds-only template supplies no charges, so it is data only too.
    Structure s = schrodinger();
    for (Atom& a : lig(s).atoms) a.charge.reset();
    lig_component(s).atoms.clear();
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::BondOrder & ~F::FormalCrg);
    EXPECT_EQ(mol.GetBond(atom_named(mol, 401, "C1"), atom_named(mol, 401, "O1"))->GetOrder(), 1u);
}

TEST(ToOEMol, TemplateOverlayOverridesPerceivedOrdersAndCharges) {
    Structure s = schrodinger();
    Component& c = *std::find_if(s.components.begin(), s.components.end(),
                                 [](const Component& x) { return x.id == "LIG"; });
    c.has_template = true;
    c.atoms = {{"C1", "C", 0}, {"C2", "C", 0}, {"O1", "O", -1}, {"O2", "O", 0},
               {"H21", "H", 0}, {"H22", "H", 0}, {"H23", "H", 0}};
    c.bonds = {{"C1", "C2", 1, false}, {"C1", "O1", 1, false}, {"C1", "O2", 2, false},
               {"C2", "H21", 1, false}, {"C2", "H22", 1, false}, {"C2", "H23", 1, false}};
    for (Atom& a : lig(s).atoms) a.charge.reset();  // template charges apply
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    OEChem::OEAtomBase* c1 = atom_named(mol, 401, "C1");
    OEChem::OEAtomBase* o1 = atom_named(mol, 401, "O1");
    OEChem::OEAtomBase* o2 = atom_named(mol, 401, "O2");
    EXPECT_EQ(mol.GetBond(c1, o1)->GetOrder(), 1u);
    EXPECT_EQ(mol.GetBond(c1, o2)->GetOrder(), 2u);
    EXPECT_EQ(o1->GetFormalCharge(), -1);
    EXPECT_EQ(o2->GetFormalCharge(), 0);
}

TEST(ToOEMol, TemplateOverlayDeletesUnlistedBondsAndPrefersFileCharges) {
    Structure s = schrodinger();
    Component& c = *std::find_if(s.components.begin(), s.components.end(),
                                 [](const Component& x) { return x.id == "LIG"; });
    c.bonds.erase(std::remove_if(c.bonds.begin(), c.bonds.end(),
                                 [](const ComponentBond& b) { return b.atom2 == "H21"; }),
                  c.bonds.end());
    for (ComponentAtom& a : c.atoms) a.charge = 0;  // the file's O2 -1 must win
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_EQ(mol.GetBond(atom_named(mol, 401, "C2"), atom_named(mol, 401, "H21")), nullptr);
    EXPECT_EQ(atom_named(mol, 401, "O2")->GetFormalCharge(), -1);
}

TEST(ToOEMol, ExplicitBondsAddedWithoutConnect) {
    Structure s = schrodinger();
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, OEChem::OEIFlavor::MMCIF::DEFAULT & ~OEChem::OEIFlavor::MMCIF::Connect);
    EXPECT_EQ(atom_named(mol, 401, "C1")->GetDegree(), 3u);
    // the _struct_conn disulfide
    EXPECT_NE(mol.GetBond(atom_named(mol, 47, "SG"), atom_named(mol, 60, "SG")), nullptr);
}

/// Index of atom \p name of the residue numbered \p seq_num in model 0.
AtomRef ref_of(const Structure& s, int seq_num, const std::string& name) {
    const Model& m = s.models[0];
    for (std::size_t c = 0; c < m.chains.size(); ++c)
        for (std::size_t r = 0; r < m.chains[c].residues.size(); ++r) {
            const Residue& res = m.chains[c].residues[r];
            if (res.seq_num != seq_num) continue;
            for (std::size_t a = 0; a < res.atoms.size(); ++a)
                if (res.atoms[a].name == name) return {c, r, a};
        }
    throw std::runtime_error("no atom " + name);
}

TEST(ToOEMol, ModelBondsAreTheCompleteBondList) {
    // Non-empty Model::bonds are every bond of the model (decision 8, the
    // _oeio_bond correction): no Connect, no _struct_conn disulfide, no
    // template bonds or overlay, no perceived orders or charges. Charges come
    // from Atom::charge, unset meaning 0. Connect and FormalCrg are on here
    // to show they are skipped; BondOrder is off, so the aromatic flag stays.
    Structure s = schrodinger();
    Bond ss;
    ss.a = ref_of(s, 47, "SG");
    ss.b = ref_of(s, 60, "SG");
    ss.order = 2;
    Bond co1;  // the template says doub
    co1.a = ref_of(s, 401, "C1");
    co1.b = ref_of(s, 401, "O1");
    co1.aromatic = true;
    Bond co2;  // the template says sing
    co2.a = ref_of(s, 401, "C1");
    co2.b = ref_of(s, 401, "O2");
    co2.order = 2;
    s.models[0].bonds = {ss, co1, co2};
    for (Atom& a : lig(s).atoms) {
        if (a.name == "O1") a.charge = -1;
        if (a.name == "O2") a.charge.reset();  // -1 in the file and the template
    }
    namespace F = OEChem::OEIFlavor::MMCIF;
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::BondOrder);
    EXPECT_EQ(mol.NumBonds(), 3u);
    const OEChem::OEBondBase* disulfide = mol.GetBond(atom_named(mol, 47, "SG"), atom_named(mol, 60, "SG"));
    ASSERT_NE(disulfide, nullptr);
    EXPECT_EQ(disulfide->GetOrder(), 2u);
    OEChem::OEAtomBase* c1 = atom_named(mol, 401, "C1");
    const OEChem::OEBondBase* carbonyl = mol.GetBond(c1, atom_named(mol, 401, "O1"));
    ASSERT_NE(carbonyl, nullptr);
    EXPECT_EQ(carbonyl->GetOrder(), 1u);
    EXPECT_TRUE(carbonyl->IsAromatic());
    ASSERT_NE(mol.GetBond(c1, atom_named(mol, 401, "O2")), nullptr);
    EXPECT_EQ(mol.GetBond(c1, atom_named(mol, 401, "O2"))->GetOrder(), 2u);
    // An atom of a stored aromatic bond is aromatic too.
    EXPECT_TRUE(c1->IsAromatic());
    EXPECT_TRUE(atom_named(mol, 401, "O1")->IsAromatic());
    EXPECT_FALSE(atom_named(mol, 401, "O2")->IsAromatic());
    EXPECT_FALSE(atom_named(mol, 47, "SG")->IsAromatic());
    EXPECT_EQ(atom_named(mol, 401, "O1")->GetFormalCharge(), -1);
    EXPECT_EQ(atom_named(mol, 401, "O2")->GetFormalCharge(), 0);
    // ImplicitH still runs, on the given chemistry: O1 is -1 with one
    // single bond, so it gets no hydrogen.
    EXPECT_EQ(atom_named(mol, 401, "O1")->GetImplicitHCount(), 0u);

    // The _struct_conn disulfide is not added on top of the list.
    s.models[0].bonds = {co1};
    OEChem::OEGraphMol only;
    to_oemol(s, 0, only);
    EXPECT_EQ(only.NumBonds(), 1u);
    EXPECT_EQ(only.GetBond(atom_named(only, 47, "SG"), atom_named(only, 60, "SG")), nullptr);
    // With BondOrder, aromaticity is perceived from the bonds as given.
    EXPECT_FALSE(only.GetBond(atom_named(only, 401, "C1"), atom_named(only, 401, "O1"))->IsAromatic());
    EXPECT_FALSE(atom_named(only, 401, "C1")->IsAromatic());
}

TEST(ToOEMol, ConnectionPartnerNamedByLabelAtomIdIsBondedWithoutConnect) {
    // _struct_conn names partner atoms by label_atom_id; the atoms carry their
    // auth_atom_id. Only the connection can bond the two SG atoms here.
    namespace F = OEChem::OEIFlavor::MMCIF;
    const Structure s =
        MmcifDocument(std::string("data_t\n") + oeio::test::LABEL_ATOM_DISULFIDE, "t").read_block(0);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::Connect);
    OEChem::OEAtomBase* sg3 = atom_named(mol, 3, "SG");
    OEChem::OEAtomBase* sg40 = atom_named(mol, 40, "SG");
    ASSERT_TRUE(sg3 && sg40);
    EXPECT_NE(mol.GetBond(sg3, sg40), nullptr);
    // A written and re-read copy still bonds them.
    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure again = MmcifDocument(out.str(), "w").read_block(0);
    OEChem::OEGraphMol mol2;
    to_oemol(again, 0, mol2, F::DEFAULT & ~F::Connect);
    sg3 = atom_named(mol2, 3, "SG");
    sg40 = atom_named(mol2, 40, "SG");
    ASSERT_TRUE(sg3 && sg40);
    EXPECT_NE(mol2.GetBond(sg3, sg40), nullptr) << out.str();
}

TEST(ToOEMol, ConnectionPartnerResolvesInEveryModelThroughItsLabelAtomId) {
    // The reader resolves partner atoms through model 1's author names (SG);
    // model 2 gives the same label atom (SG1) another author name (SX).
    namespace F = OEChem::OEIFlavor::MMCIF;
    const Structure s = MmcifDocument(R"(data_t
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
disulf1 disulf A CYS 1 SG1 A CYS 3 A CYS 2 SG1 A CYS 40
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
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CB  . CYS A 1 1 ? -1.500 0.000 0.000 1.00 10.00 3  CYS A CB 1
ATOM 2 S SG1 . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 3  CYS A SG 1
ATOM 3 S SG1 . CYS A 1 2 ? 2.050  0.000 0.000 1.00 10.00 40 CYS A SG 1
ATOM 4 C CB  . CYS A 1 2 ? 3.550  0.000 0.000 1.00 10.00 40 CYS A CB 1
ATOM 5 C CB  . CYS A 1 1 ? -1.500 0.100 0.000 1.00 10.00 3  CYS A CB 2
ATOM 6 S SG1 . CYS A 1 1 ? 0.000  0.100 0.000 1.00 10.00 3  CYS A SX 2
ATOM 7 S SG1 . CYS A 1 2 ? 2.050  0.100 0.000 1.00 10.00 40 CYS A SX 2
ATOM 8 C CB  . CYS A 1 2 ? 3.550  0.100 0.000 1.00 10.00 40 CYS A CB 2
)", "t").read_block(0);
    ASSERT_EQ(s.models.size(), 2u);
    for (std::size_t m = 0; m < 2; ++m) {
        const std::string sg = m == 0 ? "SG" : "SX";
        OEChem::OEGraphMol mol;
        to_oemol(s, m, mol, F::DEFAULT & ~F::Connect);
        OEChem::OEAtomBase* sg3 = atom_named(mol, 3, sg);
        OEChem::OEAtomBase* sg40 = atom_named(mol, 40, sg);
        ASSERT_TRUE(sg3 && sg40) << "model index " << m;
        EXPECT_NE(mol.GetBond(sg3, sg40), nullptr) << "model index " << m;
    }
}

/// `_struct_conn` rows naming label atom SG1 of CYS 3 and CYS 40, ahead of
/// the `_atom_site` header; the rows follow.
constexpr const char* SG1_DISULFIDE_HEAD = R"(data_t
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
disulf1 disulf A CYS 1 SG1 A CYS 3 A CYS 2 SG1 A CYS 40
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
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
)";

TEST(ToOEMol, LabelIndexOnlyForLaterModelsWithoutBonds) {
    Structure s = MmcifDocument(std::string(SG1_DISULFIDE_HEAD) + R"(
ATOM 1  S SG1 . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 3  CYS A SG 1
ATOM 2  S SG1 . CYS A 1 2 ? 2.050  0.000 0.000 1.00 10.00 40 CYS A SG 1
ATOM 3  S SG1 . CYS A 1 1 ? 0.000  0.100 0.000 1.00 10.00 3  CYS A SG 2
ATOM 4  S SG1 . CYS A 1 2 ? 2.050  0.100 0.000 1.00 10.00 40 CYS A SG 2
)", "t").read_block(0);
    ASSERT_EQ(s.models.size(), 2u);
    ASSERT_FALSE(s.connections.empty());
    EXPECT_FALSE(needs_label_index(s, s.models[0]));
    EXPECT_TRUE(needs_label_index(s, s.models[1]));
    // Bonds of its own: to_oemol takes them instead of resolving partners.
    s.models[1].bonds.push_back(s.models[0].bonds.empty() ? Bond{} : s.models[0].bonds[0]);
    EXPECT_FALSE(needs_label_index(s, s.models[1]));
    // No connection that becomes a bond: nothing to resolve.
    s.connections.clear();
    s.models[1].bonds.clear();
    EXPECT_FALSE(needs_label_index(s, s.models[1]));
}

TEST(ToOEMol, LaterModelReusingAnAuthorNameBondsTheLabelAtom) {
    // Model 1 names label atom SG1 "SG". Model 2 names it "SX" and gives
    // "SG" to another label atom (OX), which the connection does not name.
    namespace F = OEChem::OEIFlavor::MMCIF;
    const Structure s = MmcifDocument(std::string(SG1_DISULFIDE_HEAD) + R"(
ATOM 1  S SG1 . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 3  CYS A SG 1
ATOM 2  O OX  . CYS A 1 1 ? 0.000  6.000 0.000 1.00 10.00 3  CYS A OX 1
ATOM 3  S SG1 . CYS A 1 2 ? 2.050  0.000 0.000 1.00 10.00 40 CYS A SG 1
ATOM 4  O OX  . CYS A 1 2 ? 2.050  6.000 0.000 1.00 10.00 40 CYS A OX 1
ATOM 5  S SG1 . CYS A 1 1 ? 0.000  0.100 0.000 1.00 10.00 3  CYS A SX 2
ATOM 6  O OX  . CYS A 1 1 ? 0.000  6.100 0.000 1.00 10.00 3  CYS A SG 2
ATOM 7  S SG1 . CYS A 1 2 ? 2.050  0.100 0.000 1.00 10.00 40 CYS A SX 2
ATOM 8  O OX  . CYS A 1 2 ? 2.050  6.100 0.000 1.00 10.00 40 CYS A SG 2
)", "t").read_block(0);
    ASSERT_EQ(s.models.size(), 2u);
    OEChem::OEGraphMol mol;
    to_oemol(s, 1, mol, F::DEFAULT & ~F::Connect);
    OEChem::OEAtomBase* sx3 = atom_named(mol, 3, "SX");
    OEChem::OEAtomBase* sx40 = atom_named(mol, 40, "SX");
    OEChem::OEAtomBase* ox3 = atom_named(mol, 3, "SG");
    OEChem::OEAtomBase* ox40 = atom_named(mol, 40, "SG");
    ASSERT_TRUE(sx3 && sx40 && ox3 && ox40);
    EXPECT_NE(mol.GetBond(sx3, sx40), nullptr);
    EXPECT_EQ(mol.GetBond(ox3, ox40), nullptr);
}

TEST(ToOEMol, PartnerOnlyInALaterModelResolvesThroughThatModel) {
    // CYS 40 has no SG1 in model 1; model 2 names it "SX". The reader takes
    // the partner's author name from the model that has the atom.
    namespace F = OEChem::OEIFlavor::MMCIF;
    const Structure s = MmcifDocument(std::string(SG1_DISULFIDE_HEAD) + R"(
ATOM 1  S SG1 . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 3  CYS A SG 1
ATOM 2  C CB  . CYS A 1 2 ? 3.550  0.000 0.000 1.00 10.00 40 CYS A CB 1
ATOM 3  S SG1 . CYS A 1 1 ? 0.000  0.100 0.000 1.00 10.00 3  CYS A SG 2
ATOM 4  S SG1 . CYS A 1 2 ? 2.050  0.100 0.000 1.00 10.00 40 CYS A SX 2
ATOM 5  C CB  . CYS A 1 2 ? 3.550  0.100 0.000 1.00 10.00 40 CYS A CB 2
)", "t").read_block(0);
    ASSERT_EQ(s.connections.size(), 1u);
    EXPECT_EQ(s.connections[0].p1.atom, "SG");
    EXPECT_EQ(s.connections[0].p2.atom, "SX");
    EXPECT_EQ(s.connections[0].p2.element, "S");
    OEChem::OEGraphMol mol;
    to_oemol(s, 1, mol, F::DEFAULT & ~F::Connect);
    OEChem::OEAtomBase* sg3 = atom_named(mol, 3, "SG");
    OEChem::OEAtomBase* sx40 = atom_named(mol, 40, "SX");
    ASSERT_TRUE(sg3 && sx40);
    EXPECT_NE(mol.GetBond(sg3, sx40), nullptr);
}

TEST(ToOEMol, MetalLinksStayOutOfTheBondGraph) {
    // OEChem's PDB reader leaves metals unbonded despite LINK records, so a
    // metalc connection is data only while disulf and covale become bonds.
    // Connect is off, so only a connection could bond any of these pairs.
    namespace F = OEChem::OEIFlavor::MMCIF;
    const Structure s = MmcifDocument(R"(data_t
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_auth_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_auth_comp_id
_struct_conn.ptnr2_auth_seq_id
disulf1 disulf A CYS 1 SG A CYS 3   A CYS 2 SG  A CYS 40
covale1 covale A CYS 2 CB A CYS 40  B LIG . C1  A LIG 101
metalc1 metalc C CA  . CA A CA  201 A CYS 1 SG  A CYS 3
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
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM   1 C  CB . CYS A 1 1 ? -1.500 0.000 0.000 1.00 10.00 3   CYS A CB 1
ATOM   2 S  SG . CYS A 1 1 ? 0.000  0.000 0.000 1.00 10.00 3   CYS A SG 1
ATOM   3 S  SG . CYS A 1 2 ? 2.050  0.000 0.000 1.00 10.00 40  CYS A SG 1
ATOM   4 C  CB . CYS A 1 2 ? 3.550  0.000 0.000 1.00 10.00 40  CYS A CB 1
HETATM 5 C  C1 . LIG B 2 . ? 5.050  0.000 0.000 1.00 10.00 101 LIG A C1 1
HETATM 6 CA CA . CA  C 3 . ? 0.000  2.400 0.000 1.00 10.00 201 CA  A CA 1
)", "t").read_block(0);
    ASSERT_EQ(s.connections.size(), 3u);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol, F::DEFAULT & ~F::Connect);
    OEChem::OEAtomBase* sg3 = atom_named(mol, 3, "SG");
    OEChem::OEAtomBase* sg40 = atom_named(mol, 40, "SG");
    OEChem::OEAtomBase* cb40 = atom_named(mol, 40, "CB");
    OEChem::OEAtomBase* c1 = atom_named(mol, 101, "C1");
    OEChem::OEAtomBase* ca = atom_named(mol, 201, "CA");
    ASSERT_TRUE(sg3 && sg40 && cb40 && c1 && ca);
    EXPECT_NE(mol.GetBond(sg3, sg40), nullptr) << "disulf";
    EXPECT_NE(mol.GetBond(cb40, c1), nullptr) << "covale";
    EXPECT_EQ(mol.GetBond(ca, sg3), nullptr) << "metalc";
    EXPECT_EQ(ca->GetDegree(), 0u);
}

TEST(ToOEMol, MetalLinksStillWrittenAsLinkRecordsAndStructConnRows) {
    // 2BUK's nine Ca links are not bonds, but stay in the PDB pairs and in
    // written _struct_conn rows.
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("2buk.cif.gz")), "2buk").read_block(0);
    const auto metalc = std::count_if(s.connections.begin(), s.connections.end(),
                                      [](const Connection& c) { return c.type == "metalc"; });
    ASSERT_EQ(metalc, 9);
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::size_t links = 0;
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        if (trimmed(p->GetTag()) == "LINK") ++links;
    }
    EXPECT_EQ(links, 9u);
    std::ostringstream out;
    write_mmcif_block(s, out);
    // Count by conn_type_id: the row ids are regenerated and say nothing
    // about the type.
    std::size_t rows = 0;
    for (const RawCategory& c : MmcifDocument(out.str(), "w").raw_categories(0)) {
        if (c.name != "_struct_conn") continue;
        const auto type = std::find(c.items.begin(), c.items.end(), "conn_type_id");
        ASSERT_NE(type, c.items.end());
        for (const auto& row : c.rows) rows += row[type - c.items.begin()] == "metalc" ? 1 : 0;
    }
    EXPECT_EQ(rows, 9u);
}

TEST(ToOEMol, InvalidModelIndexStillClearsTheMolecule) {
    OEChem::OEGraphMol mol;
    to_oemol(schrodinger(), 0, mol);
    ASSERT_GT(mol.NumAtoms(), 0u);
    EXPECT_THROW(to_oemol(schrodinger(), 1, mol), oeio::FormatError);
    EXPECT_EQ(mol.NumAtoms(), 0u);
    EXPECT_FALSE(OEChem::OEHasMMCIFData(mol));
    EXPECT_EQ(std::string(mol.GetTitle()), "");
}

TEST(ToOEMol, OEMolReceivesOneConformerAndMetadata) {
    OEChem::OEMol mol;
    to_oemol(schrodinger(), 0, mol);
    EXPECT_EQ(mol.NumConfs(), 1u);
    EXPECT_EQ(mol.NumAtoms(), 66u);
    EXPECT_TRUE(OEChem::OEHasMMCIFData(mol));
    EXPECT_TRUE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(mol)));
    EXPECT_EQ(std::string(mol.GetTitle()), "SEGMENT A");
}

TEST(ToOEMol, AltLocAOrOneKeptByDefaultAllWithFlag) {
    Structure s = MmcifDocument(read_text_file(oeio::test::fixture_path("1aho.cif.gz")), "a").read_block(0);
    OEChem::OEGraphMol def, all;
    to_oemol(s, 0, def);
    to_oemol(s, 0, all, OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC);
    EXPECT_LT(def.NumAtoms(), all.NumAtoms());
}

/// HET atom count of \p mol's PDB pairs for EDO A 101, or -1.
int edo_het_count(const OEChem::OEMolBase& mol) {
    for (OESystem::OEIter<OEChem::OEPDBDataPair> p = OEChem::OEGetPDBDataPairs(mol); p; ++p) {
        const std::string value = p->GetValue();
        // Columns 8-10 het id, 13 chain, 14-17 number, 21-25 atom count.
        if (std::string(p->GetTag()).rfind("HET ", 0) == 0 && value.compare(1, 10, "EDO  A 101") == 0)
            return std::stoi(value.substr(14, 5));
    }
    return -1;
}

TEST(ToOEMol, HeaderCountsOnlyTheKeptAlternates) {
    // The header describes the molecule it is attached to: alternates left
    // out are not counted, or from_oemol would find pairs that disagree with
    // the molecule and rebuild an unedited block's metadata from them.
    const std::string text = R"(data_t
_chem_comp.id EDO
_chem_comp.type non-polymer
_chem_comp.name 1,2-ETHANEDIOL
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
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
HETATM 1 C C1 A EDO B 2 . 10.000 0.000 0.000 101 A
HETATM 2 C C1 B EDO B 2 . 10.100 0.300 0.000 101 A
HETATM 3 O O1 A EDO B 2 . 10.700 1.200 0.000 101 A
HETATM 4 O O1 B EDO B 2 . 10.800 1.500 0.000 101 A
HETATM 5 C C2 B EDO B 2 . 11.100 -0.800 0.000 101 A
)";
    const Structure s = MmcifDocument(text, "t").read_block(0);
    OEChem::OEGraphMol def, all;
    to_oemol(s, 0, def);
    to_oemol(s, 0, all, OEChem::OEIFlavor::MMCIF::DEFAULT | OEChem::OEIFlavor::MMCIF::ALTLOC);
    ASSERT_EQ(def.NumAtoms(), 2u);
    ASSERT_EQ(all.NumAtoms(), 5u);
    EXPECT_EQ(edo_het_count(def), 2);
    EXPECT_EQ(edo_het_count(all), 5);
}

TEST(ToOEMol, HeaderAttachedToFirstModelOnly) {
    // OEChem's PDB and mmCIF readers both give the header to the first record
    // of a multi-model entry and leave later records bare.
    const Structure s =
        MmcifDocument(read_text_file(oeio::test::fixture_path("1l2y.cif.gz")), "l").read_block(0);
    ASSERT_GT(s.models.size(), 1u);
    OEChem::OEGraphMol first, second;
    to_oemol(s, 0, first);
    to_oemol(s, 1, second);
    EXPECT_EQ(std::string(first.GetTitle()), "TC5B");
    EXPECT_TRUE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(first)));
    EXPECT_TRUE(OEChem::OEHasMMCIFData(first));
    EXPECT_EQ(std::string(second.GetTitle()), "");
    EXPECT_FALSE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(second)));
    EXPECT_FALSE(OEChem::OEHasMMCIFData(second));
}

TEST(ToOEMol, PdbTitleWithoutCompndMoleculeGivesNoTitle) {
    // OEChem's PDB reader titles a record from COMPND only, and its writer
    // would print a title as COMPND when the record has no HEADER.
    Structure s = MmcifDocument(std::string("data_x\n") + oeio::test::MINIMAL_ATOMS, "x").read_block(0);
    from_pdb_records({{"TITLE ", "    A TITLE RECORD"}}, s);
    ASSERT_EQ(s.meta.title, "A TITLE RECORD");
    OEChem::OEGraphMol from_pdb;
    to_oemol(s, 0, from_pdb);
    EXPECT_EQ(std::string(from_pdb.GetTitle()), "");
    // A MOLECULE token names the record again.
    Entity protein;
    protein.id = "1";
    protein.type = "polymer";
    protein.compnd = {{"MOLECULE", "A PROTEIN"}};
    s.entities.push_back(protein);
    OEChem::OEGraphMol named;
    to_oemol(s, 0, named);
    EXPECT_EQ(std::string(named.GetTitle()), "A PROTEIN");
}

TEST(ToOEMol, TitleOfAStructureBuiltInMemory) {
    // The text casing flag is no provenance: a Structure built through the
    // public API keeps its title whatever the flag says.
    const Structure read = MmcifDocument(std::string("data_x\n") + oeio::test::MINIMAL_ATOMS, "x").read_block(0);
    Structure s;
    s.models = read.models;
    s.meta.title = "A TITLE SET IN MEMORY";
    OEChem::OEGraphMol verbatim;
    to_oemol(s, 0, verbatim);
    EXPECT_EQ(std::string(verbatim.GetTitle()), "A TITLE SET IN MEMORY");
    s.meta.pdb_text_upper = true;
    OEChem::OEGraphMol upper;
    to_oemol(s, 0, upper);
    EXPECT_EQ(std::string(upper.GetTitle()), "A TITLE SET IN MEMORY");
    // So does the same Structure through oeio's mmCIF writer and reader.
    s.meta.pdb_text_upper = false;
    std::ostringstream text;
    write_mmcif_block(s, text);
    const Structure back = MmcifDocument(text.str(), "memory").read_block(0);
    OEChem::OEGraphMol through_mmcif;
    to_oemol(back, 0, through_mmcif);
    EXPECT_EQ(std::string(through_mmcif.GetTitle()), "A TITLE SET IN MEMORY");
}

TEST(ToOEMol, TitleSurvivesMmcifWhenNotDerivable) {
    // The block name cannot hold spaces or parentheses, and nothing else in
    // the block names the molecule.
    OEChem::OEGraphMol mol;
    {
        OEChem::oemolistream ifs(oeio::test::fixture_path("1crn.pdb.gz"));
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, mol));
    }
    OEChem::OEClearPDBData(mol);
    OEChem::OEClearMMCIFData(mol);
    mol.SetTitle("My protein (prepared) v2");
    Structure s = from_oemol(mol);
    BlockNames used;
    s.block_name = make_block_name(mol.GetTitle(), used);
    std::ostringstream text;
    write_mmcif_block(s, text);
    OEChem::OEGraphMol back;
    to_oemol(MmcifDocument(text.str(), "title").read_block(0), 0, back);
    EXPECT_EQ(std::string(back.GetTitle()), "My protein (prepared) v2");
}

/// The molecule title after write_mmcif_block, MmcifDocument and to_oemol of
/// a record without PDB pairs named \p block_name and titled \p title.
std::string title_through_mmcif(const std::string& block_name, const std::string& title) {
    Structure s = MmcifDocument(std::string("data_t\n") + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    s.block_name = block_name;
    s.meta.molecule_title = title;
    std::ostringstream text;
    write_mmcif_block(s, text);
    OEChem::OEGraphMol back;
    to_oemol(MmcifDocument(text.str(), "title").read_block(0), 0, back);
    return back.GetTitle();
}

TEST(ToOEMol, TitleJudgedAgainstThePrintedBlockName) {
    // The writer prints "my mol" as data_my_mol and an empty name as
    // data_molecule, so neither title can come back from the block name.
    EXPECT_EQ(title_through_mmcif("my mol", "my mol"), "my mol");
    EXPECT_EQ(title_through_mmcif("", ""), "");
    EXPECT_EQ(title_through_mmcif("my mol", "my_mol"), "my_mol");
}

TEST(ToOEMol, EmptyTitleWithoutPairsSurvivesMmcif) {
    // Without pairs the reader would title the record from its block name.
    Structure s = MmcifDocument(std::string("data_t\n") + oeio::test::MINIMAL_ATOMS, "t").read_block(0);
    s.block_name = "named";
    s.meta.molecule_title = "";
    std::ostringstream text;
    write_mmcif_block(s, text);
    EXPECT_NE(text.str().find("_oeio_structure.molecule_title ''"), std::string::npos) << text.str();
    const Structure back = MmcifDocument(text.str(), "title").read_block(0);
    ASSERT_TRUE(back.meta.molecule_title.has_value());
    EXPECT_EQ(*back.meta.molecule_title, "");
    OEChem::OEGraphMol mol;
    to_oemol(back, 0, mol);
    EXPECT_EQ(std::string(mol.GetTitle()), "");
}

TEST(ToOEMol, HeaderlessStructureGetsNoTitlePairsOrBlock) {
    // OEChem's PDB reader gives a headerless record nothing, so the block
    // name is no title fallback and no MMCIF block is attached.
    Structure s = schrodinger();
    s.meta.headerless = true;
    OEChem::OEGraphMol bare;
    to_oemol(s, 0, bare);
    EXPECT_EQ(bare.NumAtoms(), 66u);
    EXPECT_EQ(std::string(bare.GetTitle()), "");
    EXPECT_FALSE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(bare)));
    EXPECT_FALSE(OEChem::OEHasMMCIFData(bare));

    s.meta.headerless = false;
    OEChem::OEGraphMol headed;
    to_oemol(s, 0, headed);
    EXPECT_EQ(std::string(headed.GetTitle()), "SEGMENT A");
    EXPECT_TRUE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(headed)));
    EXPECT_TRUE(OEChem::OEHasMMCIFData(headed));
}

TEST(ToOEMol, HeaderlessRecordStaysHeaderlessThroughMmcif) {
    OEChem::oemolistream ifs(oeio::test::fixture_path("1l2y.pdb.gz"));
    OEChem::OEGraphMol first, second;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, first));
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, second));
    std::ostringstream out;
    write_mmcif_block(from_oemol(second), out);
    OEChem::OEGraphMol back;
    to_oemol(MmcifDocument(out.str(), "r").read_block(0), 0, back);
    EXPECT_EQ(back.NumAtoms(), second.NumAtoms());
    EXPECT_EQ(std::string(back.GetTitle()), "");
    EXPECT_FALSE(OESystem::OEIter<OEChem::OEPDBDataPair>(OEChem::OEGetPDBDataPairs(back)));
    EXPECT_FALSE(OEChem::OEHasMMCIFData(back));
}

TEST(ToOEMol, ShortResidueNamesRightJustifiedInThreeColumns) {
    // OEChem's PDB reader keeps columns 18-20 verbatim, so " DC" and " CA".
    Structure s = MmcifDocument(std::string("data_x\n") + oeio::test::MINIMAL_ATOMS, "x").read_block(0);
    s.models[0].chains[0].residues[0].name = "DC";
    s.models[0].chains[0].residues[1].name = "ABCDE";
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    std::vector<std::string> names;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a)
        names.push_back(OEChem::OEAtomGetResidue(a).GetName());
    EXPECT_EQ(names, (std::vector<std::string>{" DC", " DC", "ABCDE"}));
}

/// OEChem's PDB reader sets SubChainID to the author chain and SequenceID to
/// the residue number, and leaves EntityID blank.
::testing::AssertionResult labels_as_pdb_reader(const OEChem::OEMolBase& mol) {
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        if (std::string(r.GetEntityID()) != " " || std::string(r.GetSubChainID()) != r.GetExtChainID() ||
            r.GetSequenceID() != r.GetResidueNumber()) {
            return ::testing::AssertionFailure()
                   << r.GetName() << " " << r.GetResidueNumber() << ": entity '" << r.GetEntityID()
                   << "' subchain '" << r.GetSubChainID() << "' sequence " << r.GetSequenceID();
        }
    }
    return ::testing::AssertionSuccess();
}

OEChem::OEGraphMol read_pdb_fixture(const std::string& name) {
    OEChem::oemolistream ifs(oeio::test::fixture_path(name));
    OEChem::OEGraphMol mol;
    EXPECT_TRUE(OEChem::OEReadMolecule(ifs, mol)) << name;
    return mol;
}

TEST(ToOEMol, DerivedLabelIdsStayOffTheMolecule) {
    // OEChem's PDB writer orders a chain's residues by EntityID, so label
    // ids from_oemol derived for a molecule without any go back off it,
    // directly and through mmCIF.
    const OEChem::OEGraphMol source = read_pdb_fixture("3htb.pdb.gz");
    ASSERT_TRUE(labels_as_pdb_reader(source));
    const Structure s = from_oemol(source);
    EXPECT_FALSE(s.meta.labels_derived.empty());
    OEChem::OEGraphMol direct;
    to_oemol(s, 0, direct);
    EXPECT_TRUE(labels_as_pdb_reader(direct));

    std::ostringstream out;
    write_mmcif_block(s, out);
    EXPECT_NE(out.str().find("_oeio_structure.labels_derived"), std::string::npos);
    const Structure back = MmcifDocument(out.str(), "r").read_block(0);
    EXPECT_EQ(back.meta.labels_derived, s.meta.labels_derived);
    OEChem::OEGraphMol via_mmcif;
    to_oemol(back, 0, via_mmcif);
    EXPECT_TRUE(labels_as_pdb_reader(via_mmcif));
    // The molecule derives the same ids again, its MMCIF block's entities
    // staying the ones those ids name.
    const Structure again = from_oemol(via_mmcif);
    EXPECT_EQ(again.meta.labels_derived, s.meta.labels_derived);
    ASSERT_EQ(again.entities.size(), back.entities.size());
    for (std::size_t i = 0; i < again.entities.size(); ++i) {
        EXPECT_EQ(again.entities[i].id, back.entities[i].id);
        EXPECT_EQ(again.entities[i].subchains, back.entities[i].subchains) << again.entities[i].id;
    }
}

TEST(ToOEMol, DerivedLabelIdsOfAnEditedMoleculeAreDerivedAfresh) {
    // A residue removed on the molecule changes the label fingerprint, so
    // the block is not read against the earlier label ids; every residue
    // left still gets label ids naming an entity of the result.
    const Structure s = from_oemol(read_pdb_fixture("3htb.pdb.gz"));
    std::ostringstream out;
    write_mmcif_block(s, out);
    OEChem::OEGraphMol mol;
    to_oemol(MmcifDocument(out.str(), "r").read_block(0), 0, mol);
    const Residue& last = s.models[0].chains.back().residues.back();
    std::vector<OEChem::OEAtomBase*> removed;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        if (r.GetResidueNumber() == last.seq_num && std::string(r.GetExtChainID()) == s.models[0].chains.back().auth_id)
            removed.push_back(a);
    }
    ASSERT_FALSE(removed.empty());
    for (OEChem::OEAtomBase* a : removed) mol.DeleteAtom(a);
    const Structure again = from_oemol(mol);
    EXPECT_FALSE(again.meta.labels_derived.empty());
    EXPECT_NE(again.meta.labels_derived, s.meta.labels_derived);
    std::set<std::string> entity_ids;
    for (const Entity& e : again.entities) entity_ids.insert(e.id);
    for (const Chain& c : again.models[0].chains) {
        for (const Residue& r : c.residues) {
            EXPECT_FALSE(r.label_asym_id.empty()) << r.name << " " << r.seq_num;
            EXPECT_EQ(entity_ids.count(r.entity_id), 1u) << r.name << " " << r.seq_num;
        }
    }
}

TEST(ToOEMol, EditedDerivedLabelIdIsSetOnTheMolecule) {
    Structure s = from_oemol(read_pdb_fixture("3htb.pdb.gz"));
    ASSERT_FALSE(s.meta.labels_derived.empty());
    Residue& edited = s.models[0].chains[0].residues[0];
    edited.entity_id = "7";
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    bool seen = false;
    for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        EXPECT_NE(std::string(r.GetEntityID()), " ") << r.GetName() << " " << r.GetResidueNumber();
        if (r.GetResidueNumber() == edited.seq_num && std::string(r.GetName()) == edited.name) {
            EXPECT_EQ(std::string(r.GetEntityID()), "7");
            EXPECT_EQ(std::string(r.GetSubChainID()), edited.label_asym_id);
            seen = true;
        }
    }
    EXPECT_TRUE(seen);
    // from_oemol takes the edited ids as given and derives nothing.
    const Structure again = from_oemol(mol);
    EXPECT_TRUE(again.meta.labels_derived.empty());
    EXPECT_EQ(again.models[0].chains[0].residues[0].entity_id, "7");
}

/// Whether every atom of \p mol carries the label ids of its residue in
/// models[0] of \p s, matched by author identity.
::testing::AssertionResult carries_label_ids_of(const OEChem::OEMolBase& mol, const Structure& s) {
    std::map<std::tuple<std::string, int, char, std::string>, const Residue*> by_auth;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) by_auth[{c.auth_id, r.seq_num, r.icode, r.name}] = &r;
    }
    for (OESystem::OEIter<const OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
        const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
        const auto it = by_auth.find(
            {trimmed(r.GetExtChainID()), r.GetResidueNumber(), r.GetInsertCode(), trimmed(r.GetName())});
        if (it == by_auth.end()) return ::testing::AssertionFailure() << "no residue for " << r.GetName();
        const Residue& want = *it->second;
        if (std::string(r.GetSubChainID()) != want.label_asym_id || std::string(r.GetEntityID()) != want.entity_id ||
            r.GetSequenceID() != want.label_seq_id.value_or(0)) {
            return ::testing::AssertionFailure()
                   << r.GetName() << " " << r.GetResidueNumber() << ": entity '" << r.GetEntityID() << "' subchain '"
                   << r.GetSubChainID() << "' sequence " << r.GetSequenceID() << ", expected '" << want.entity_id
                   << "' '" << want.label_asym_id << "' " << want.label_seq_id.value_or(0);
        }
    }
    return ::testing::AssertionSuccess();
}

/// Whether models[0] of \p a and \p b hold the same residues with the same
/// label ids, in order.
::testing::AssertionResult same_label_ids(const Structure& a, const Structure& b) {
    std::vector<const Residue*> x, y;
    for (const Chain& c : a.models[0].chains)
        for (const Residue& r : c.residues) x.push_back(&r);
    for (const Chain& c : b.models[0].chains)
        for (const Residue& r : c.residues) y.push_back(&r);
    if (x.size() != y.size()) return ::testing::AssertionFailure() << x.size() << " vs " << y.size() << " residues";
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (x[i]->name != y[i]->name || x[i]->seq_num != y[i]->seq_num || x[i]->label_asym_id != y[i]->label_asym_id ||
            x[i]->entity_id != y[i]->entity_id || x[i]->label_seq_id != y[i]->label_seq_id) {
            return ::testing::AssertionFailure()
                   << x[i]->name << " " << x[i]->seq_num << ": '" << x[i]->label_asym_id << "' '" << x[i]->entity_id
                   << "' " << x[i]->label_seq_id.value_or(0) << " vs " << y[i]->name << " " << y[i]->seq_num
                   << ": '" << y[i]->label_asym_id << "' '" << y[i]->entity_id << "' "
                   << y[i]->label_seq_id.value_or(0);
        }
    }
    return ::testing::AssertionSuccess();
}

/// to_oemol of \p s must set its label ids on the molecule, and from_oemol
/// must take them back unchanged.
void expect_label_ids_set_and_kept(const Structure& s) {
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    EXPECT_TRUE(carries_label_ids_of(mol, s));
    const Structure again = from_oemol(mol);
    EXPECT_TRUE(again.meta.labels_derived.empty());
    EXPECT_TRUE(same_label_ids(again, s));
}

TEST(ToOEMol, SegmentEditOfDerivedLabelIdsSetsThemOnTheMolecule) {
    // A new subchain starts at each change of segment, so splitting the
    // polymer of chain A changes what from_oemol would derive; the label ids
    // the Structure holds are the caller's and go on the molecule.
    Structure s = from_oemol(read_pdb_fixture("3htb.pdb.gz"));
    ASSERT_FALSE(s.meta.labels_derived.empty());
    std::vector<Residue>& residues = s.models[0].chains[0].residues;
    ASSERT_GT(residues.size(), 20u);
    int last = 0;
    for (const Chain& c : s.models[0].chains)
        for (const Residue& r : c.residues) last = std::max(last, r.segment);
    const int first_segment = residues[0].segment;
    for (std::size_t i = 10; i < residues.size(); ++i) {
        if (residues[i].segment == first_segment && residues[i].label_seq_id) residues[i].segment = last + 1;
    }
    expect_label_ids_set_and_kept(s);
}

// ACE cap and two residues of 1CRN (THR 2 and CYS 3, renumbered), the cap
// bonded to THR N only through the C-N distance.
const char* const PDB_ACE_CAP =
    "HEADER    TEST                                    01-JAN-00   1ABC\n"
    "HETATM    1  CH3 ACE A   0      16.967  12.784   4.338  1.00 10.80           C\n"
    "HETATM    2  C   ACE A   0      15.685  12.755   5.133  1.00  9.19           C\n"
    "HETATM    3  O   ACE A   0      15.268  13.825   5.594  1.00  9.85           O\n"
    "ATOM      4  N   THR A   1      15.115  11.555   5.265  1.00  7.81           N\n"
    "ATOM      5  CA  THR A   1      13.856  11.469   6.066  1.00  8.31           C\n"
    "ATOM      6  C   THR A   1      14.164  10.785   7.379  1.00  5.80           C\n"
    "ATOM      7  O   THR A   1      14.993   9.862   7.443  1.00  6.94           O\n"
    "ATOM      8  N   CYS A   2      13.488  11.241   8.417  1.00  5.24           N\n"
    "ATOM      9  CA  CYS A   2      13.660  10.707   9.787  1.00  5.39           C\n"
    "ATOM     10  C   CYS A   2      12.269  10.431  10.323  1.00  4.45           C\n"
    "ATOM     11  O   CYS A   2      11.393  11.308  10.185  1.00  6.54           O\n"
    "END\n";

TEST(ToOEMol, BondEditOfDerivedLabelIdsSetsThemOnTheMolecule) {
    // The cap is polymer through its bond to THR N. Without that bond
    // from_oemol would derive it as a non-polymer of its own, so the label
    // ids the Structure holds go on the molecule.
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ifs.openstring(PDB_ACE_CAP);
    OEChem::OEGraphMol source;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, source));
    Structure s = from_oemol(source);
    ASSERT_FALSE(s.meta.labels_derived.empty());
    const Residue& cap = s.models[0].chains[0].residues[0];
    ASSERT_EQ(cap.name, "ACE");
    ASSERT_EQ(cap.label_seq_id, std::optional<int>(1));
    std::vector<Bond>& bonds = s.models[0].bonds;
    const auto link = std::find_if(bonds.begin(), bonds.end(), [&](const Bond& b) {
        return (b.a.residue == 0) != (b.b.residue == 0);
    });
    ASSERT_NE(link, bonds.end());
    bonds.erase(link);
    expect_label_ids_set_and_kept(s);
}

TEST(ToOEMol, EntityEditOfDerivedLabelIdsSetsThemOnTheMolecule) {
    // label_seq_id is aligned to the entity sequence: one more residue at
    // its start changes what from_oemol would derive from SEQRES.
    Structure s = from_oemol(read_pdb_fixture("3htb.pdb.gz"));
    ASSERT_FALSE(s.meta.labels_derived.empty());
    const auto polymer = std::find_if(s.entities.begin(), s.entities.end(),
                                      [](const Entity& e) { return !e.sequence.empty(); });
    ASSERT_NE(polymer, s.entities.end());
    polymer->sequence.insert(polymer->sequence.begin(), "MET");
    expect_label_ids_set_and_kept(s);
}

TEST(ToOEMol, UneditedDerivedLabelIdsStayOffAndComeBack) {
    // The other side of the edits above: unedited, the molecule carries the
    // PDB reader's values and from_oemol derives the same ids again.
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ifs.openstring(PDB_ACE_CAP);
    OEChem::OEGraphMol source;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, source));
    for (const Structure& s : {from_oemol(source), from_oemol(read_pdb_fixture("3htb.pdb.gz"))}) {
        OEChem::OEGraphMol mol;
        to_oemol(s, 0, mol);
        EXPECT_TRUE(labels_as_pdb_reader(mol));
        const Structure again = from_oemol(mol);
        EXPECT_EQ(again.meta.labels_derived, s.meta.labels_derived);
        EXPECT_TRUE(same_label_ids(again, s));
        // The re-derive path is stable: a second trip through the molecule
        // changes nothing.
        OEChem::OEGraphMol second;
        to_oemol(again, 0, second);
        EXPECT_TRUE(labels_as_pdb_reader(second));
        std::string why;
        EXPECT_TRUE(structures_equal(from_oemol(second), again, &why)) << why;
    }
}

TEST(ToOEMol, SeqresEditOnTheMoleculeDerivesLabelIdsAfresh) {
    // The molecule keeps its MMCIF block, whose labels_derived the residues
    // still match, but its SEQRES pairs gain a residue. Pass 2 installs that
    // sequence, so the kept label ids would no longer be aligned to it: the
    // ids are derived afresh against it, and derives_label_ids agrees.
    const Structure s = from_oemol(read_pdb_fixture("3htb.pdb.gz"));
    ASSERT_FALSE(s.meta.labels_derived.empty());
    OEChem::OEGraphMol mol;
    to_oemol(s, 0, mol);
    ASSERT_TRUE(labels_as_pdb_reader(mol));
    ASSERT_TRUE(derives_label_ids(mol, s.meta.labels_derived));

    Structure edited = s;
    const auto polymer = std::find_if(edited.entities.begin(), edited.entities.end(),
                                      [](const Entity& e) { return !e.sequence.empty(); });
    ASSERT_NE(polymer, edited.entities.end());
    polymer->sequence.insert(polymer->sequence.begin(), "GLY");
    const std::string block = OEChem::OEGetMMCIFData(mol);
    OEChem::OEClearPDBData(mol);
    for (const PdbRecord& r : to_pdb_records(edited)) OEChem::OEAddPDBData(mol, r.first, r.second);
    if (!OEChem::OEHasMMCIFData(mol)) OEChem::OESetMMCIFData(mol, block);
    ASSERT_EQ(std::string(OEChem::OEGetMMCIFData(mol)), block);
    EXPECT_FALSE(derives_label_ids(mol, s.meta.labels_derived));

    const Structure again = from_oemol(mol);
    const auto seq = std::find_if(again.entities.begin(), again.entities.end(),
                                  [&](const Entity& e) { return e.id == polymer->id; });
    ASSERT_NE(seq, again.entities.end());
    EXPECT_EQ(seq->sequence, polymer->sequence);
    // Every residue of that entity sits one position further along.
    std::size_t moved = 0;
    for (std::size_t ci = 0; ci < s.models[0].chains.size(); ++ci) {
        for (std::size_t ri = 0; ri < s.models[0].chains[ci].residues.size(); ++ri) {
            const Residue& before = s.models[0].chains[ci].residues[ri];
            const Residue& after = again.models[0].chains[ci].residues[ri];
            if (before.entity_id != polymer->id) continue;
            EXPECT_EQ(after.entity_id, polymer->id) << after.name << " " << after.seq_num;
            ASSERT_TRUE(before.label_seq_id && after.label_seq_id) << after.name << " " << after.seq_num;
            EXPECT_EQ(*after.label_seq_id, *before.label_seq_id + 1) << after.name << " " << after.seq_num;
            ++moved;
        }
    }
    EXPECT_GT(moved, 0u);
    // The fresh ids are the derived ones now: vouched for, and off the next
    // molecule, from which from_oemol gets them back.
    EXPECT_FALSE(again.meta.labels_derived.empty());
    EXPECT_NE(again.meta.labels_derived, s.meta.labels_derived);
    OEChem::OEGraphMol next;
    to_oemol(again, 0, next);
    EXPECT_TRUE(labels_as_pdb_reader(next));
    EXPECT_TRUE(derives_label_ids(next, again.meta.labels_derived));
    EXPECT_TRUE(same_label_ids(from_oemol(next), again));
}

// THR 1-2, MG 101 and a water of chain A.
const char* const PDB_THR_MG_HOH =
    "HEADER    TEST                                    01-JAN-00   1ABC\n"
    "ATOM      1  N   THR A   1      17.047  14.099   3.625  1.00 13.79           N\n"
    "ATOM      2  CA  THR A   1      16.967  12.784   4.338  1.00 10.80           C\n"
    "ATOM      3  C   THR A   1      15.685  12.755   5.133  1.00  9.19           C\n"
    "ATOM      4  O   THR A   1      15.268  13.825   5.594  1.00  9.85           O\n"
    "ATOM      5  N   THR A   2      15.115  11.555   5.265  1.00  7.81           N\n"
    "ATOM      6  CA  THR A   2      13.856  11.469   6.066  1.00  8.31           C\n"
    "ATOM      7  C   THR A   2      14.164  10.785   7.379  1.00  5.80           C\n"
    "ATOM      8  O   THR A   2      14.993   9.862   7.443  1.00  6.94           O\n"
    "TER       9      THR A   2\n"
    "HETATM   10 MG    MG A 101      20.000  20.000  20.000  1.00 10.00          MG\n"
    "HETATM   11  O   HOH A 201      25.000  25.000  25.000  1.00 10.00           O\n"
    "END\n";

TEST(ToOEMol, BlockDerivedLabelIdsStayOffTheMolecule) {
    // The molecule's own MMCIF block names MG's entity 3, so its label ids
    // differ from the ones the molecule alone derives. They still go back
    // off the molecule, and from_oemol derives the same ones again.
    OEChem::oemolistream ifs;
    ifs.SetFormat(OEChem::OEFormat::PDB);
    ifs.openstring(PDB_THR_MG_HOH);
    OEChem::OEGraphMol source;
    ASSERT_TRUE(OEChem::OEReadMolecule(ifs, source));
    ASSERT_TRUE(labels_as_pdb_reader(source));
    OEChem::OESetMMCIFData(source,
                           "data_x\nloop_\n_entity.id\n_entity.type\n_entity.pdbx_description\n"
                           "1 polymer PEPTIDE\n3 non-polymer 'MAGNESIUM ION'\n"
                           "_pdbx_entity_nonpoly.entity_id 3\n_pdbx_entity_nonpoly.name 'MAGNESIUM ION'\n"
                           "_pdbx_entity_nonpoly.comp_id MG\n");
    const Structure s = from_oemol(source);
    std::size_t mg = 0;
    for (const Chain& c : s.models[0].chains) {
        for (const Residue& r : c.residues) {
            if (r.name != "MG") continue;
            ++mg;
            EXPECT_EQ(r.entity_id, "3");
        }
    }
    EXPECT_EQ(mg, 1u);
    EXPECT_FALSE(s.meta.labels_derived.empty());

    std::ostringstream out;
    write_mmcif_block(s, out);
    const Structure back = MmcifDocument(out.str(), "r").read_block(0);
    OEChem::OEGraphMol via_mmcif;
    to_oemol(back, 0, via_mmcif);
    EXPECT_TRUE(labels_as_pdb_reader(via_mmcif));
    const Structure again = from_oemol(via_mmcif);
    EXPECT_EQ(again.meta.labels_derived, s.meta.labels_derived);
    EXPECT_TRUE(same_label_ids(again, s));
}

/// \p m with no label ids, as derives_label_ids builds an unlabelled molecule.
Model without_label_ids(Model m) {
    for (Chain& c : m.chains) {
        for (Residue& r : c.residues) {
            r.label_asym_id.clear();
            r.entity_id.clear();
            r.label_seq_id.reset();
        }
    }
    return m;
}

::testing::AssertionResult same_entities(const std::vector<Entity>& a, const std::vector<Entity>& b) {
    const auto fields = [](const Entity& e) {
        return std::tie(e.id, e.type, e.polymer_type, e.description, e.sequence, e.strand_ids, e.subchains, e.compnd,
                        e.source, e.source_category, e.source_id);
    };
    if (a.size() != b.size()) return ::testing::AssertionFailure() << a.size() << " vs " << b.size() << " entities";
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (fields(a[i]) != fields(b[i])) return ::testing::AssertionFailure() << "entity " << a[i].id << " differs";
    }
    return ::testing::AssertionSuccess();
}

TEST(ToOEMol, EntitiesReadAloneMatchTheFullRead) {
    // derives_label_ids replays the label ids from the entities of an
    // entity-only read of the block; from_oemol replays them from those of
    // its full pass-1 read. The two must agree for the shared rule to hold:
    // for wwPDB files, and for the blocks to_oemol writes from derived label
    // ids, against residues with and without label ids.
    std::vector<std::pair<std::string, std::vector<Model>>> cases;
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna", "1l2y"}) {
        const std::string text = read_text_file(oeio::test::fixture_path(std::string(id) + ".cif.gz"));
        cases.emplace_back(text, MmcifDocument(text, id).read_block(0).models);
    }
    const std::string schrodinger_text = read_text_file(oeio::test::fixture_path("schrodinger_style.cif"));
    cases.emplace_back(schrodinger_text, MmcifDocument(schrodinger_text, "s").read_block(0).models);
    std::vector<OEChem::OEGraphMol> sources;
    for (const char* pdb : {PDB_ACE_CAP, PDB_THR_MG_HOH}) {
        OEChem::oemolistream ifs;
        ifs.SetFormat(OEChem::OEFormat::PDB);
        ifs.openstring(pdb);
        sources.emplace_back();
        ASSERT_TRUE(OEChem::OEReadMolecule(ifs, sources.back()));
    }
    sources.push_back(read_pdb_fixture("3htb.pdb.gz"));
    for (const OEChem::OEGraphMol& source : sources) {
        OEChem::OEGraphMol mol;
        to_oemol(from_oemol(source), 0, mol);
        ASSERT_TRUE(OEChem::OEHasMMCIFData(mol));
        cases.emplace_back(OEChem::OEGetMMCIFData(mol), from_oemol(mol).models);
    }

    for (const auto& [text, models] : cases) {
        const ParsedMetadata parsed(text);
        for (const bool labelled : {true, false}) {
            Structure full, alone;
            for (const Model& m : models) full.models.push_back(labelled ? m : without_label_ids(m));
            alone.models = full.models;
            parsed.read_into(full);
            parsed.read_entities_into(alone);
            EXPECT_FALSE(full.entities.empty()) << text.substr(0, 40);
            EXPECT_TRUE(same_entities(alone.entities, full.entities)) << text.substr(0, 40) << " labelled " << labelled;
        }
    }
}

TEST(ToOEMol, WwpdbMmcifKeepsLabelIdsOnTheMolecule) {
    for (const char* id : {"1crn", "3htb", "1aho", "2buk", "1bna", "1l2y"}) {
        const Structure s =
            MmcifDocument(read_text_file(oeio::test::fixture_path(std::string(id) + ".cif.gz")), id).read_block(0);
        EXPECT_TRUE(s.meta.labels_derived.empty()) << id;
        OEChem::OEGraphMol mol;
        to_oemol(s, 0, mol);
        for (OESystem::OEIter<OEChem::OEAtomBase> a = mol.GetAtoms(); a; ++a) {
            const OEChem::OEResidue& r = OEChem::OEAtomGetResidue(a);
            ASSERT_NE(std::string(r.GetEntityID()), " ") << id << " " << r.GetName() << " " << r.GetResidueNumber();
            ASSERT_NE(std::string(r.GetEntityID()), "") << id << " " << r.GetName() << " " << r.GetResidueNumber();
        }
        EXPECT_TRUE(from_oemol(mol).meta.labels_derived.empty()) << id;
    }
}

}  // namespace
