"""How similar is a molecule to itself under mhfp when only the atom order of its SMILES changes?

In the article: the input atom order (Additional file 1).

Usage: python 01_self_similarity.py RANDOM_SMILES OUT_JSON

    RANDOM_SMILES  data/random_smiles_500x5.tsv (tab-separated: ChEMBL ID, then five
                   equivalent SMILES)
    OUT_JSON       results/self_similarity_<release>.json

For each molecule, the exact Jaccard coefficient J is computed between the mhfp feature sets of
every pair of its five SMILES (ten pairs), and the lowest of the ten is kept. A molecule whose
first SMILES gives no features is skipped. OUT_JSON holds:

    n_molecules                       molecules kept
    n_stereo_annotated, n_other       of those, with and without "@" in the SMILES
    median_lowest_J_stereo_annotated  median over the molecules of the lowest J
    median_lowest_J_other

Pinned: Python 3.11, mhfp 1.9.6.
"""
import itertools
import json
import statistics
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")


def mhfp_features(smiles):
    return frozenset(f.decode() for f in MHFPEncoder.shingling_from_mol(Chem.MolFromSmiles(smiles)))


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 1.0


def main():
    random_smiles_path, out_path = sys.argv[1:3]
    lowest_j = {"stereo_annotated": [], "other": []}
    for line in open(random_smiles_path).read().splitlines():
        if not line.strip():
            continue
        _chembl_id, *smiles_list = line.split("\t")
        feature_sets = [mhfp_features(smiles) for smiles in smiles_list]
        if not feature_sets[0]:
            continue
        group = "stereo_annotated" if "@" in smiles_list[0] else "other"
        lowest_j[group].append(min(jaccard(a, b) for a, b in itertools.combinations(feature_sets, 2)))

    out = {
        "rdkit": rdkit.__version__,
        "n_molecules": len(lowest_j["stereo_annotated"]) + len(lowest_j["other"]),
        "n_stereo_annotated": len(lowest_j["stereo_annotated"]),
        "n_other": len(lowest_j["other"]),
        "median_lowest_J_stereo_annotated": round(statistics.median(lowest_j["stereo_annotated"]), 3),
        "median_lowest_J_other": round(statistics.median(lowest_j["other"]), 3),
    }
    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
