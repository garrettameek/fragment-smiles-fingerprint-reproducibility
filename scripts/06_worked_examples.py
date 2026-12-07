"""MHFP6 feature strings of the worked examples of the article, under one RDKit release.

In the article: Figure 1.

Usage: python 06_worked_examples.py OUT_JSON

    OUT_JSON  results/worked_examples_<release>.json

Run under 2025.09.3 and 2025.09.4 (step 6 of run_all.sh), then compare the two files with
06_compare_worked_examples.py. OUT_JSON holds, for each example under "examples":

    smiles, canonical_smiles
    features                  the mhfp features from the SMILES as written here
    features_canonical_input  the mhfp features from the molecule parsed from canonical_smiles
    environments              for every atom and radius, the string that mhfp writes for that
                              atom environment, as [element, string]. The key is
                              "rank<canonical rank of the atom>_r<radius>", so that two SMILES
                              of one molecule can be aligned.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import json
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

EXAMPLES = {
    "dexamphetamine_a": "C[C@H](N)Cc1ccccc1",
    "dexamphetamine_b": "N[C@@H](C)Cc1ccccc1",     # the same molecule, atoms in another order
    "menadione": "CC1=CC(=O)c2ccccc2C1=O",
}
RADII = (1, 2, 3)


def mhfp_features(mol):
    return sorted(f.decode() for f in MHFPEncoder.shingling_from_mol(mol))


def environment_strings(mol):
    """{"rank<r>_r<radius>": [element, rooted fragment SMILES]} for every atom and radius."""
    canonical_rank = list(Chem.CanonicalRankAtoms(mol, breakTies=True))
    strings = {}
    for atom_idx in range(mol.GetNumAtoms()):
        for radius in RADII:
            bond_path = AllChem.FindAtomEnvironmentOfRadiusN(mol, radius, atom_idx)
            atom_map = {}
            fragment = AllChem.PathToSubmol(mol, bond_path, atomMap=atom_map)
            if atom_idx not in atom_map:
                continue
            smiles = AllChem.MolToSmiles(fragment, rootedAtAtom=atom_map[atom_idx], canonical=True)
            if smiles:
                strings[f"rank{canonical_rank[atom_idx]}_r{radius}"] = [
                    mol.GetAtomWithIdx(atom_idx).GetSymbol(), smiles]
    return strings


def main():
    out = {"rdkit": rdkit.__version__, "examples": {}}
    for name, smiles in EXAMPLES.items():
        mol = Chem.MolFromSmiles(smiles)
        canonical_smiles = Chem.MolToSmiles(mol)
        out["examples"][name] = {
            "smiles": smiles,
            "canonical_smiles": canonical_smiles,
            "features": mhfp_features(mol),
            "features_canonical_input": mhfp_features(Chem.MolFromSmiles(canonical_smiles)),
            "environments": environment_strings(mol)}
    json.dump(out, open(sys.argv[1], "w"), indent=1, sort_keys=True)
    print("wrote", sys.argv[1])


if __name__ == "__main__":
    main()
