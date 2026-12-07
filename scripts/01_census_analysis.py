"""MHFP6 features of every census molecule, under one RDKit release.

In the article: the census comparison for MHFP6 (Table 1), with mhfp and with RDKit's own
MHFP6 implementation.

Usage: python 01_census_analysis.py SMI RANDOM_SMILES OUT_DIR

    SMI            data/chembl37_approved_smallmol.smi (tab-separated: SMILES, ChEMBL ID)
    RANDOM_SMILES  data/random_smiles_500x5.tsv (tab-separated: ChEMBL ID, then five
                   equivalent SMILES)
    OUT_DIR        receives features_<release>.json.gz and census_<release>.json

Run once per release (step 1 of run_all.sh), then run 01_compare_releases.py on OUT_DIR.

features_<release>.json.gz holds one entry per census molecule, in the order of SMI:

    ids               ChEMBL IDs
    canonical_smiles  the SMILES that this release writes for the molecule
    mhfp              feature strings from the mhfp package (shingling_from_mol, defaults)
    rdkit_mhfp6       feature strings from RDKit's own MHFP6 implementation, called with the
                      settings that mhfp uses: radius 3, ring features, isomeric SMILES, no
                      kekulization, minimum radius 1. null if RDKit raises an exception.

census_<release>.json holds the counts that the article states:

    n_molecules                         census molecules that RDKit parses
    n_rdkit_mhfp6_differs_from_mhfp     molecules for which the two implementations disagree
    n_reordered_molecules               molecules of RANDOM_SMILES
    n_order_dependent                   of those, the molecules whose five SMILES do not all
                                        give the same mhfp features: with the SMILES as given
                                        ("as_given") and with each SMILES first rewritten by
                                        MolToSmiles ("canonical_input")

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import gzip
import json
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMHFPFingerprint

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

RDKIT_ENCODER = rdMHFPFingerprint.MHFPEncoder(2048, 42)
RADIUS, RINGS, ISOMERIC, KEKULIZE, MIN_RADIUS = 3, True, True, False, 1


def as_strings(features):
    """Feature strings as a frozenset of str (mhfp returns bytes)."""
    return frozenset(f.decode() if isinstance(f, (bytes, bytearray)) else str(f) for f in features)


def mhfp_features(mol):
    """MHFP6 features from the mhfp package, at its defaults."""
    return as_strings(MHFPEncoder.shingling_from_mol(mol))


def rdkit_mhfp6_features(mol):
    """MHFP6 features from RDKit's own implementation, with the settings of mhfp."""
    try:
        return as_strings(RDKIT_ENCODER.CreateShinglingFromMol(
            mol, RADIUS, RINGS, ISOMERIC, KEKULIZE, MIN_RADIUS))
    except Exception:
        return None


def canonical_input(mol):
    """The molecule parsed again from the SMILES that this release writes for it."""
    return Chem.MolFromSmiles(Chem.MolToSmiles(mol))


def read_rows(path):
    return [line.split("\t") for line in open(path).read().splitlines() if line.strip()]


def n_distinct_feature_sets(smiles_list, canonicalize):
    """Number of different mhfp feature sets that equivalent SMILES of one molecule give."""
    feature_sets = set()
    for smiles in smiles_list:
        mol = Chem.MolFromSmiles(smiles)
        feature_sets.add(mhfp_features(canonical_input(mol) if canonicalize else mol))
    return len(feature_sets)


def main():
    smi_path, random_smiles_path, out_dir = sys.argv[1:4]

    ids, mols = [], []
    for smiles, chembl_id in read_rows(smi_path):
        mol = Chem.MolFromSmiles(smiles)
        if mol is not None:
            ids.append(chembl_id)
            mols.append(mol)

    features = {"mhfp": [mhfp_features(mol) for mol in mols],
                "rdkit_mhfp6": [rdkit_mhfp6_features(mol) for mol in mols]}

    reordered = [row[1:] for row in read_rows(random_smiles_path)]
    counts = {
        "rdkit": rdkit.__version__,
        "n_molecules": len(mols),
        "n_rdkit_mhfp6_differs_from_mhfp": sum(
            a != b for a, b in zip(features["rdkit_mhfp6"], features["mhfp"])),
        "n_reordered_molecules": len(reordered),
        "n_order_dependent": {
            "as_given": sum(n_distinct_feature_sets(s, canonicalize=False) > 1 for s in reordered),
            "canonical_input": sum(n_distinct_feature_sets(s, canonicalize=True) > 1 for s in reordered),
        },
    }

    release = rdkit.__version__
    with open(f"{out_dir}/census_{release}.json", "w") as fh:
        json.dump(counts, fh, indent=1, sort_keys=True)
    with gzip.open(f"{out_dir}/features_{release}.json.gz", "wt") as fh:
        json.dump({"ids": ids,
                   "canonical_smiles": [Chem.MolToSmiles(mol) for mol in mols],
                   **{name: [sorted(f) if f is not None else None for f in sets]
                      for name, sets in features.items()}}, fh)
    print("wrote", f"{out_dir}/census_{release}.json")


if __name__ == "__main__":
    main()
