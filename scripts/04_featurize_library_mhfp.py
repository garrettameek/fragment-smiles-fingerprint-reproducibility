"""Featurize the compounds of the library test with mhfp, under one RDKit release.

In the article: the library test (Table 1).

"Featurize" in the name of this script means the same as "encode" in the article and in the
other scripts: the fingerprint code is run on a molecule and returns its features.

Usage: python 04_featurize_library_mhfp.py LIBRARY_TSV OUT_GZ [--queries-only]

    LIBRARY_TSV  data/library_50k.tsv (ChEMBL ID, SMILES, stereo-annotated 1/0, query 1/0)
    OUT_GZ       build/library/<name>.json.gz

OUT_GZ holds one entry per compound, or per query with --queries-only:

    ids, stereo_annotated, query   the first, third and fourth column of LIBRARY_TSV
    as_given                       mhfp features from the SMILES of LIBRARY_TSV
    canonical                      mhfp features from the SMILES that this release writes for
                                   the compound (canonical input)

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import gzip
import json
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")


def mhfp_features(mol):
    return sorted(f.decode() for f in MHFPEncoder.shingling_from_mol(mol))


def main():
    library_path, out_path = sys.argv[1:3]
    queries_only = "--queries-only" in sys.argv
    encoded = {"rdkit": rdkit.__version__, "ids": [], "stereo_annotated": [], "query": [],
               "as_given": [], "canonical": []}
    for line in open(library_path).read().splitlines():
        chembl_id, smiles, stereo_annotated, query = line.split("\t")
        if queries_only and query != "1":
            continue
        mol = Chem.MolFromSmiles(smiles)
        encoded["ids"].append(chembl_id)
        encoded["stereo_annotated"].append(int(stereo_annotated))
        encoded["query"].append(int(query))
        encoded["as_given"].append(mhfp_features(mol))
        encoded["canonical"].append(mhfp_features(Chem.MolFromSmiles(Chem.MolToSmiles(mol))))
    with gzip.open(out_path, "wt") as fh:
        json.dump(encoded, fh)
    print("wrote", out_path, len(encoded["ids"]))


if __name__ == "__main__":
    main()
