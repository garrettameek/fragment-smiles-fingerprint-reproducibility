"""Featurize the compounds of the model test with four fingerprints, under one RDKit release.

In the article: the model test (Table 1).

"Featurize" in the name of this script means the same as "encode" in the article and in the
other scripts: the fingerprint code is run on a molecule and returns its features. Encoding
is the step that depends on the RDKit release. The features are then hashed for storage (see
mhfp6 below). Hashing is arithmetic on the feature strings and is the same under every
release, so two compounds differ in their stored hashes only if they differ in their features.

Usage: python 08_featurize_for_drift_analysis.py TARGETS_TSV MAP4_PY OUT_DIR
       python 08_featurize_for_drift_analysis.py TARGETS_TSV --morgan-only OUT_DIR

    TARGETS_TSV  data/drift_targets.tsv (target, ChEMBL ID, SMILES, pChEMBL, active 1/0)
    MAP4_PY      map4.py from reymond-group/map4 at the commit pinned in run_all.sh
    OUT_DIR      build/drift/<release>/ (one <target>.json.gz per target)

Each SMILES is first rewritten as canonical SMILES by the running release, so that the atom
order of the input plays no part. A target with more than MAX_PER_TARGET compounds is sampled
down with a fixed seed. Each file holds, per compound:

    ids, active, pchembl
    stereo_annotated   whether the canonical SMILES contains "@"
    canonical_smiles
    scaffold           SMILES of the Bemis-Murcko scaffold (ring systems and the linkers between
                       them), written without stereochemistry, so that stereoisomers have the
                       same scaffold. Empty for a compound without a ring. 08_model_drift.py
                       groups the compounds by it to make the folds.
    mhfp6              mhfp 1.9.6 shingling_from_mol at its defaults; each feature string is
                       hashed as mhfp hashes it for SECFP, its folded binary fingerprint
                       (SMILES extended connectivity fingerprint; first four bytes of SHA-1, little
                       endian) and the sorted hashes are stored
    map4               MAP4 calculator class at its defaults, hashed the same way
    mapc               mapchiral 0.0.7 get_shingles, radius 2, hashed the same way
    morgan_chiral      on bits of the RDKit Morgan fingerprint with chirality, radius 2,
                       2048 bits (the control)

and n_dropped, the compounds left out: unparsable, fewer than two heavy atoms, or one on
which a fingerprint raised an exception.

With --morgan-only only the control is written, and mhfp, MAP4 and mapchiral are not
imported. This call is for the releases on either side of the change in the control
(2024.09.2 and 2024.09.3). The sampling is the same, but a compound on which a fragment
fingerprint would raise an exception is not dropped.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import gzip
import json
import os
import random
import struct
import sys
import warnings
from hashlib import sha1

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")
MAX_PER_TARGET = 5000
SEED = 20261120
MORGAN_CHIRAL = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def hashed(feature_strings):
    """The sorted 32-bit hashes of a set of feature strings."""
    hashes = set()
    for feature in feature_strings:
        if isinstance(feature, str):
            feature = feature.encode()
        hashes.add(struct.unpack("<I", sha1(feature).digest()[:4])[0])
    return sorted(hashes)


def chembl_number(compound):
    return int(compound[0][len("CHEMBL"):])


def main():
    targets_path, map4_path, out_dir = sys.argv[1:4]
    os.makedirs(out_dir, exist_ok=True)
    morgan_only = map4_path == "--morgan-only"
    if not morgan_only:
        from mapchiral import mapchiral
        from mhfp.encoder import MHFPEncoder

        from map4_tools import load_map4_calculator
        map4_calculator = load_map4_calculator(map4_path)

    compounds_of = {}
    for line in open(targets_path).read().splitlines()[1:]:
        target, chembl_id, smiles, pchembl, active = line.split("\t")
        compounds_of.setdefault(target, []).append((chembl_id, smiles, float(pchembl), int(active)))

    for target, compounds in compounds_of.items():
        if len(compounds) > MAX_PER_TARGET:
            compounds = sorted(random.Random(SEED).sample(compounds, MAX_PER_TARGET), key=chembl_number)
        encoded = {"rdkit": rdkit.__version__, "target": target, "ids": [], "active": [], "pchembl": [],
                   "stereo_annotated": [], "canonical_smiles": [], "scaffold": [],
                   "mhfp6": [], "map4": [], "mapc": [], "morgan_chiral": [], "n_dropped": 0}
        for chembl_id, smiles, pchembl, active in compounds:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or mol.GetNumHeavyAtoms() < 2:
                encoded["n_dropped"] += 1
                continue
            canonical_smiles = Chem.MolToSmiles(mol)
            mol = Chem.MolFromSmiles(canonical_smiles)
            if not morgan_only:
                try:
                    mhfp6 = hashed(MHFPEncoder.shingling_from_mol(mol))
                    map4 = hashed(map4_calculator._calculate(mol))
                    mapc = hashed(mapchiral.get_shingles(Chem.Mol(mol), 2))
                except Exception:
                    encoded["n_dropped"] += 1
                    continue
                encoded["mhfp6"].append(mhfp6)
                encoded["map4"].append(map4)
                encoded["mapc"].append(mapc)
            encoded["ids"].append(chembl_id)
            encoded["active"].append(active)
            encoded["pchembl"].append(pchembl)
            encoded["stereo_annotated"].append("@" in canonical_smiles)
            encoded["canonical_smiles"].append(canonical_smiles)
            encoded["scaffold"].append(MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False))
            encoded["morgan_chiral"].append(list(MORGAN_CHIRAL.GetFingerprint(mol).GetOnBits()))
        json.dump(encoded, gzip.open(os.path.join(out_dir, f"{target}.json.gz"), "wt"))
        print(rdkit.__version__, target, len(encoded["ids"]), "dropped", encoded["n_dropped"], flush=True)


if __name__ == "__main__":
    main()
