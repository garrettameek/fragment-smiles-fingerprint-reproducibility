"""Write five equivalent SMILES for each of 500 census molecules (fixed seeds).

Usage: python make_random_smiles.py chembl37_approved_smallmol.smi random_smiles_500x5.tsv

The output file is the test input for the order-dependence measurement and is
committed, so the inputs are identical for every RDKit release under test.
Generated with RDKit 2026.09.2.
"""
import random
import sys

from rdkit import Chem, rdBase

N_MOLECULES = 500
N_SMILES_PER_MOLECULE = 5
SEED = 1

census_path, out_path = sys.argv[1:3]

# the census molecules that RDKit parses, as (SMILES, ChEMBL ID)
census = [line.split("\t") for line in open(census_path).read().splitlines() if line.strip()]
census = [(smiles, chembl_id) for smiles, chembl_id in census if Chem.MolFromSmiles(smiles) is not None]

# one seed for the choice of molecules and one for RDKit's random SMILES writer
random.seed(SEED)
rdBase.SeedRandomNumberGenerator(SEED)

with open(out_path, "w") as out:
    for smiles, chembl_id in random.sample(census, N_MOLECULES):
        mol = Chem.MolFromSmiles(smiles)
        random_smiles = [Chem.MolToSmiles(mol, doRandom=True) for _ in range(N_SMILES_PER_MOLECULE)]
        out.write("\t".join([chembl_id] + random_smiles) + "\n")
