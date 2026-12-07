"""Write five equivalent SMILES for each of 500 census molecules (fixed seeds).

Usage: python make_random_smiles.py chembl37_approved_smallmol.smi random_smiles_500x5.tsv

The output file is the test input for the order-dependence measurement and is
committed, so the inputs are identical for every RDKit release under test.
Generated with RDKit 2026.09.2.
"""
import random
import sys

from rdkit import Chem, rdBase

rows = [l.split("\t") for l in open(sys.argv[1]).read().splitlines() if l.strip()]
rows = [(s, cid) for s, cid in rows if Chem.MolFromSmiles(s) is not None]
random.seed(1)
rdBase.SeedRandomNumberGenerator(1)
with open(sys.argv[2], "w") as fh:
    for s, cid in random.sample(rows, 500):
        m = Chem.MolFromSmiles(s)
        fh.write("\t".join([cid] + [Chem.MolToSmiles(m, doRandom=True) for _ in range(5)]) + "\n")
