"""Fragment builders shared by the cause tests and the reference-set check.

Not run on its own. Imported by 02_trace_submol_change.py, 03_trace_submol_change_map.py and
18_check_reference.py.

Each builder takes a molecule and a list of bond indices, and returns the fragment and a
dictionary from the atom indices of the molecule to those of the fragment:

    fragment_as_released              Chem.PathToSubmol of the running release (what mhfp does)
    fragment_without_stereochem_done  the same, with the fragment's _StereochemDone property removed
    fragment_without_computed_props   the same, with every computed property of the fragment cleared
    fragment_in_earlier_atom_order    the same, with every computed property cleared and the atoms
                                      renumbered into the order in which the earlier function added
                                      them (the order of fragment_from_earlier_function)
    fragment_from_earlier_function    a Python port of Subgraphs::pathToSubmol as it was before
                                      RDKit pull request 8811: bonds in sorted order, atoms added
                                      as first met, computed properties cleared

mhfp_features_with(mol, build_fragment) returns the MHFP6 features of mhfp 1.9.6 with the
fragments made by one of these builders.
"""
from rdkit import Chem
from rdkit.Chem import AllChem

PATH_TO_SUBMOL = AllChem.PathToSubmol     # kept here so that a caller may replace Chem.PathToSubmol
RADII = (1, 2, 3)


def fragment_as_released(mol, bond_path):
    """The fragment as the running RDKit release extracts it, which is what mhfp uses."""
    atom_map = {}
    fragment = PATH_TO_SUBMOL(mol, bond_path, atomMap=atom_map)
    return fragment, atom_map


def fragment_without_stereochem_done(mol, bond_path):
    """The released fragment without _StereochemDone, the property that RDKit 2025.09.4 lets it inherit."""
    fragment, atom_map = fragment_as_released(mol, bond_path)
    if fragment.HasProp("_StereochemDone"):
        fragment.ClearProp("_StereochemDone")
    return fragment, atom_map


def fragment_without_computed_props(mol, bond_path):
    """The released fragment with every computed property cleared, as the earlier function left it."""
    fragment, atom_map = fragment_as_released(mol, bond_path)
    fragment.ClearComputedProps()
    return fragment, atom_map


def fragment_from_earlier_function(mol, bond_path):
    """A Python port of pathToSubmol as it was before RDKit 2025.09.4 (pull request 8811).

    It walks the bonds in the order of their indices, adds each atom when a bond first reaches it,
    copies the bond with its type, aromatic flag and direction, and clears the computed properties.
    """
    editable, atom_map = Chem.RWMol(), {}
    for bond_idx in sorted(bond_path):
        bond = mol.GetBondWithIdx(bond_idx)
        for atom_idx in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()):
            if atom_idx not in atom_map:
                atom_map[atom_idx] = editable.AddAtom(mol.GetAtomWithIdx(atom_idx))
        n_bonds = editable.AddBond(atom_map[bond.GetBeginAtomIdx()], atom_map[bond.GetEndAtomIdx()],
                                   bond.GetBondType())
        new_bond = editable.GetBondWithIdx(n_bonds - 1)
        new_bond.SetIsAromatic(bond.GetIsAromatic())
        new_bond.SetBondDir(bond.GetBondDir())
    fragment = editable.GetMol()
    fragment.ClearComputedProps()
    return fragment, atom_map


def fragment_in_earlier_atom_order(mol, bond_path):
    """The released fragment with its atoms renumbered into the order of the earlier function.

    This separates the two effects of the reimplementation: the properties are cleared, so only
    the order of the atoms is left to differ from fragment_without_computed_props.
    """
    fragment, atom_map = fragment_as_released(mol, bond_path)
    _, earlier_atom_map = fragment_from_earlier_function(mol, bond_path)
    if fragment.GetNumAtoms() == 0:
        return fragment, atom_map
    # for each position in the earlier order, the atom of the parent molecule that sits there
    parent_atom_at = {index: parent for parent, index in earlier_atom_map.items()}
    fragment = Chem.RenumberAtoms(
        fragment, [atom_map[parent_atom_at[index]] for index in range(fragment.GetNumAtoms())])
    fragment.ClearComputedProps()
    return fragment, earlier_atom_map


FRAGMENT_BUILDERS = {"as_released": fragment_as_released,
                     "stereochem_done_removed": fragment_without_stereochem_done,
                     "computed_props_cleared": fragment_without_computed_props,
                     "computed_props_cleared_earlier_atom_order": fragment_in_earlier_atom_order,
                     "earlier_function_port": fragment_from_earlier_function}


def mhfp_features_with(mol, build_fragment):
    """The MHFP6 features of mhfp 1.9.6 (radius 3, rings, minimum radius 1), with a chosen builder."""
    features = set()
    # one unrooted string for each ring
    for ring in AllChem.GetSymmSSSR(mol):
        ring = list(ring)
        ring_bonds = set()
        for i in ring:
            for j in ring:
                if i != j:
                    bond = mol.GetBondBetweenAtoms(i, j)
                    if bond is not None:
                        ring_bonds.add(bond.GetIdx())
        fragment, _ = build_fragment(mol, list(ring_bonds))
        features.add(AllChem.MolToSmiles(fragment, canonical=True))
    # one string for each atom and radius, rooted at the atom
    for atom_idx in range(mol.GetNumAtoms()):
        for radius in RADII:
            bond_path = list(AllChem.FindAtomEnvironmentOfRadiusN(mol, radius, atom_idx))
            fragment, atom_map = build_fragment(mol, bond_path)
            if atom_idx not in atom_map:
                continue
            smiles = AllChem.MolToSmiles(fragment, rootedAtAtom=atom_map[atom_idx], canonical=True)
            if smiles != "":
                features.add(smiles)
    return frozenset(features)
