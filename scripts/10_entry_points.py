"""Whether the two entry points of mhfp 1.9.6, a molecule and a SMILES string, agree.

In the article: Additional file 1 (the entry points of mhfp).

Usage: python 10_entry_points.py SMI OUT_JSON
       python 10_entry_points.py --compare OLD_JSON NEW_JSON OUT_JSON

    SMI       chembl37_approved_smallmol.smi
    OUT_JSON  results/entry_points_<release>.json

mhfp 1.9.6 can be given a molecule or a SMILES string. The string functions parse the SMILES
themselves, and their defaults differ:

    shingling_from_mol(mol)        the molecule as the caller built it
    shingling_from_smiles(smiles)  MolFromSmiles(smiles, sanitize=False) by default
    secfp_from_smiles(smiles)      SMILES extended connectivity fp; 
                                   the same default, sanitize=False
    encode(smiles)                 sanitize=True by default
    encode_mol(mol)                the molecule as the caller built it

The first call is run under 2025.09.3 and under 2025.09.4. For every census molecule, with
its SMILES as given, it writes

    ids, stereo_annotated
    shingling_from_mol         str of 16 hexadecimal characters: the start of the SHA-1 hash of
                               the sorted feature strings that
                               shingling_from_mol(Chem.MolFromSmiles(smiles)) returns
    shingling_from_smiles      the same for shingling_from_smiles(smiles)
    encode_equals_encode_mol   whether encode(smiles) and encode_mol(Chem.MolFromSmiles(smiles))
                               return the same MinHash signature (2048 permutations, seed 42)

The second call only reads the files that the first call wrote. It imports Python's standard
library only, so it needs no RDKit and runs under any Python 3.8 or later. It writes

    n_molecules, n_stereo_annotated
    changed_between_releases / <function>: n, pct, n_stereo_annotated, n_other
        molecules whose features differ between the two releases through that function
    n_entry_points_agree / <release>:
        shingling_from_smiles_equals_shingling_from_mol, encode_equals_encode_mol
        molecules for which the two entry points agree within one release

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import hashlib
import json
import sys

FUNCTIONS = ("shingling_from_mol", "shingling_from_smiles")


def feature_hash(features):
    return hashlib.sha1(b"|".join(sorted(features))).hexdigest()[:16]


def encode_census(smi_path, out_path):
    import warnings

    import rdkit
    from mhfp.encoder import MHFPEncoder
    from rdkit import Chem, RDLogger

    warnings.simplefilter("ignore")
    RDLogger.DisableLog("rdApp.*")
    encoder = MHFPEncoder(2048, 42)
    run = {"rdkit": rdkit.__version__, "ids": [], "stereo_annotated": [], "shingling_from_mol": [],
           "shingling_from_smiles": [], "encode_equals_encode_mol": []}
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        run["ids"].append(chembl_id)
        run["stereo_annotated"].append("@" in Chem.MolToSmiles(mol))
        run["shingling_from_mol"].append(feature_hash(MHFPEncoder.shingling_from_mol(mol)))
        run["shingling_from_smiles"].append(feature_hash(MHFPEncoder.shingling_from_smiles(smiles)))
        run["encode_equals_encode_mol"].append(bool((encoder.encode(smiles) == encoder.encode_mol(mol)).all()))
    json.dump(run, open(out_path, "w"))
    print(run["rdkit"], len(run["ids"]), "molecules")


def compare(old_path, new_path, out_path):
    old, new = json.load(open(old_path)), json.load(open(new_path))
    assert old["ids"] == new["ids"]
    stereo_annotated = old["stereo_annotated"]
    summary = {"old_release": old["rdkit"], "new_release": new["rdkit"], "n_molecules": len(stereo_annotated),
               "n_stereo_annotated": sum(stereo_annotated), "changed_between_releases": {},
               "n_entry_points_agree": {}}
    for function in FUNCTIONS:
        changed = [a != b for a, b in zip(old[function], new[function])]
        summary["changed_between_releases"][function] = {
            "n": sum(changed), "pct": round(100 * sum(changed) / len(changed), 1),
            "n_stereo_annotated": sum(c for c, annotated in zip(changed, stereo_annotated) if annotated),
            "n_other": sum(c for c, annotated in zip(changed, stereo_annotated) if not annotated)}
    for run in (old, new):
        summary["n_entry_points_agree"][run["rdkit"]] = {
            "shingling_from_smiles_equals_shingling_from_mol": sum(
                a == b for a, b in zip(run["shingling_from_smiles"], run["shingling_from_mol"])),
            "encode_equals_encode_mol": sum(run["encode_equals_encode_mol"])}
    json.dump(summary, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(*sys.argv[2:5])
    else:
        encode_census(*sys.argv[1:3])
