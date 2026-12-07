"""MAP4, MAP4C and Morgan fingerprints of every census molecule, under one RDKit release.

In the article: the census comparison for MAP4, MAP4C and the Morgan controls (Table 1).

Usage: python 03_generality.py SMI RANDOM_SMILES MAP4_PY OUT_JSON

    SMI            data/chembl37_approved_smallmol.smi
    RANDOM_SMILES  data/random_smiles_500x5.tsv (tab-separated: ChEMBL ID, then five
                   equivalent SMILES)
    MAP4_PY        map4.py from reymond-group/map4 at the commit pinned in run_all.sh
    OUT_JSON       results/generality_<release>.json

Run once per release (step 3 of run_all.sh), then run 03_compare_generality.py. OUT_JSON holds
one entry per census molecule, in the order of SMI:

    ids               ChEMBL IDs
    stereo_annotated  whether the canonical SMILES contains "@"
    map4              str of 16 hexadecimal characters: the start of the SHA-1 hash of the
                      sorted MAP4 feature strings (MAP4Calculator._calculate at its defaults;
                      the class is called directly, so the canonicalization that MAP4's
                      command-line tool applies is not applied)
    mapc              the same for the MAP4C feature strings (mapchiral 0.0.7, get_shingles,
                      radius 2), or the str "ERROR:<exception>" if mapchiral raises
    morgan            str of 16 hexadecimal characters: the start of the SHA-1 hash of the
                      bit string of the RDKit Morgan bit vector, radius 2, 2048 bits
    morgan_chiral     the same with chirality

and, for the molecules of RANDOM_SMILES with two or more heavy atoms:

    n_reordered_molecules
    n_order_dependent   for map4 and mapc, the molecules whose five SMILES do not all give the
                        same features: with the SMILES as given ("as_given") and with each
                        SMILES first rewritten by MolToSmiles ("canonical_input")

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import hashlib
import json
import sys
import warnings

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator

from map4_tools import feature_hash, load_map4_calculator

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MORGAN_CHIRAL = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)


def morgan_fingerprint_hash(generator, mol):
    return hashlib.sha1(generator.GetFingerprint(mol).ToBitString().encode()).hexdigest()[:16]


def read_rows(path):
    return [line.split("\t") for line in open(path).read().splitlines() if line.strip()]


def main():
    smi_path, random_smiles_path, map4_path, out_path = sys.argv[1:5]
    map4_calculator = load_map4_calculator(map4_path)
    from mapchiral import mapchiral

    def map4_feature_hash(mol):
        return feature_hash(map4_calculator._calculate(mol))

    def map4c_feature_hash(mol):
        try:
            return feature_hash(mapchiral.get_shingles(Chem.Mol(mol), 2))
        except Exception as exc:        # recorded, not hidden
            return "ERROR:" + type(exc).__name__

    out = {"rdkit": rdkit.__version__, "ids": [], "stereo_annotated": [],
           "map4": [], "mapc": [], "morgan": [], "morgan_chiral": []}
    for smiles, chembl_id in read_rows(smi_path):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        out["ids"].append(chembl_id)
        out["stereo_annotated"].append("@" in Chem.MolToSmiles(mol))
        out["map4"].append(map4_feature_hash(mol))
        out["mapc"].append(map4c_feature_hash(mol))
        out["morgan"].append(morgan_fingerprint_hash(MORGAN, mol))
        out["morgan_chiral"].append(morgan_fingerprint_hash(MORGAN_CHIRAL, mol))

    n_reordered = 0
    n_order_dependent = {fingerprint: {"as_given": 0, "canonical_input": 0} for fingerprint in ("map4", "mapc")}
    for _chembl_id, *smiles_list in read_rows(random_smiles_path):
        as_given = [Chem.MolFromSmiles(smiles) for smiles in smiles_list]
        if as_given[0].GetNumHeavyAtoms() < 2:
            continue
        canonical = [Chem.MolFromSmiles(Chem.MolToSmiles(mol)) for mol in as_given]
        n_reordered += 1
        for fingerprint, feature_hash_of in (("map4", map4_feature_hash), ("mapc", map4c_feature_hash)):
            n_order_dependent[fingerprint]["as_given"] += len({feature_hash_of(mol) for mol in as_given}) > 1
            n_order_dependent[fingerprint]["canonical_input"] += len({feature_hash_of(mol) for mol in canonical}) > 1
    out["n_reordered_molecules"] = n_reordered
    out["n_order_dependent"] = n_order_dependent

    json.dump(out, open(out_path, "w"))
    print("wrote", out_path, n_reordered, n_order_dependent)


if __name__ == "__main__":
    main()
