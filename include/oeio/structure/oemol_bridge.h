#pragma once

/// \file oemol_bridge.h
/// \brief Conversion between the format-neutral Structure and OEChem molecules.
///
/// to_oemol reproduces the topology OEChem's PDB reader builds (spec 2 and
/// 5.4), or the exact chemistry a model records in Model::bonds, and
/// attaches the header both as PDB data pairs and as an OEChem MMCIF block
/// (spec 5.5).

#include <cstddef>

#include <oechem.h>

#include "oeio/structure/structure.h"

namespace oeio {
namespace structure {

/// \brief Convert model \p model_index of \p s into \p mol (cleared first).
///
/// A model with Model::bonds (read from `_oeio_bond`, or made by from_oemol)
/// carries its exact chemistry: those bonds are the complete bond list, with
/// their orders and aromatic flags, and each atom's formal charge is
/// Atom::charge (0 when unset). Without BondOrder, an atom of an aromatic
/// bond is marked aromatic. Connect, BondOrder perception, FormalCrg,
/// `_struct_conn` bonds and file templates are all skipped; Rings, ImplicitH,
/// aromaticity (with BondOrder) and SecStruct still run as flagged.
///
/// A model without Model::bonds (wwPDB and other writers' files) gets the
/// topology OEChem's PDB reader builds. Explicit bonds (`_struct_conn`
/// disulf/covale and charged file-template bonds) are added before
/// perception; metalc links are not bonded, matching OEChem's PDB reader.
/// The perception steps then run in OEChem's PDB-reader order, each gated by
/// its flag, and residues with a file template get their template bond
/// orders and charges restored afterwards.
///
/// Residues get the label ids as OEResidue SubChainID, EntityID and
/// SequenceID, except label ids from_oemol derived for a molecule without
/// any (Metadata::labels_derived) while the molecule built still derives
/// exactly them: those residues get the values OEChem's PDB reader sets,
/// because OEChem's PDB writer orders a chain's residues by EntityID.
///
/// Only model index 0 gets the title, PDB pairs and MMCIF block, as OEChem's
/// PDB and mmCIF readers give the header to the first record of a
/// multi-model entry only. Without OEIFlavor::MMCIF::ALTLOC only atoms with
/// alt loc ' ', 'A' or '1' are kept, the rule OEChem's PDB reader applies
/// without its ALTLOC flavor; with it, every alternate is kept.
/// \param s Source structure.
/// \param model_index Index into Structure::models.
/// \param mol Destination; an OEMCMolBase receives one conformer.
/// \param iflavor OEIFlavor::MMCIF flags; 0 means OEIFlavor::MMCIF::DEFAULT.
/// \throws FormatError when \p model_index is out of range; \p mol is left empty.
void to_oemol(const Structure& s, std::size_t model_index, OEChem::OEMolBase& mol,
              unsigned int iflavor = 0);

/// \brief Convert \p mol back into a Structure (spec 7.1).
///
/// Every bond of \p mol goes into Model::bonds and every atom's formal charge
/// into Atom::charge, so the molecule's exact chemistry survives mmCIF.
/// Residues of polymer and branched entities keep their author name as
/// label_comp_id, and so does a non-polymer residue whose name such a residue
/// also uses; only other non-polymer residues get component variants and
/// templates built from the molecule. The molecule's title goes into
/// Metadata::molecule_title unless the record is headerless. Label ids the
/// molecule lacks are derived, a ligand keeping the described non-polymer
/// entity its MMCIF block names, and when the molecule carries none they are
/// fingerprinted in Metadata::labels_derived.
Structure from_oemol(const OEChem::OEMolBase& mol);

}  // namespace structure
}  // namespace oeio
