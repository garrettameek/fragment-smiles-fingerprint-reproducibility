"""Which effects survive canonical input, for one RDKit release.

In the article: Additional file 1 (canonical input: what it removes and what it does not).

Usage: python 13_canonical_input.py SMI MAP4_PY OUT_JSON
       python 13_canonical_input.py --compare RESULTS_DIR

    SMI          chembl37_approved_smallmol.smi
    MAP4_PY      map4.py from reymond-group/map4 at the commit pinned in run_all.sh
    OUT_JSON     results/canonical_input_<release>.json
    RESULTS_DIR  results/

"Canonical input" is Chem.MolFromSmiles(Chem.MolToSmiles(mol)) under the running release.
The first call is run under 2025.09.3, 2025.09.4, 2026.03.1, 2026.03.2 and 2026.03.6. For
every census molecule it writes

    ids, stereo_annotated, double_bond_stereo
    given_is_canonical    whether the SMILES as given equals RDKit's canonical SMILES
    <fp>_as_given, <fp>_canonical_input
                          str of 16 hexadecimal characters: the start of the SHA-1 hash of
                          the sorted feature strings, from the SMILES as given and from
                          canonical input, for mhfp6 (mhfp 1.9.6 shingling_from_mol), mapc
                          (mapchiral 0.0.7 get_shingles, radius 2) and map4
                          (MAP4Calculator._calculate), or "ERROR" if the fingerprint code
                          raises an exception
    mhfp6_computed_props_cleared
                          the same str for MHFP6 from canonical input after ClearComputedProps on
                          the molecule, a treatment a user could apply before encoding

The second call only reads the files that the first call wrote. It imports Python's standard
library only, so it needs no RDKit and runs under any Python 3.8 or later. It writes
canonical_input_summary.json:

    per_release / <release>:
        n_molecules, n_given_is_canonical
        n_same_features_from_given_and_canonical / <fp>
        n_failed_with_canonical_input / <fp>, n_failed_with_double_bond_stereo / <fp>
    changed_with_canonical_input / "2025.09.3 -> 2025.09.4" and "2025.09.4 -> 2026.03.6":
        <fp> and mhfp6_computed_props_cleared: n, pct, n_stereo_annotated, n_other,
        n_double_bond_stereo (molecules whose canonical-input features differ)

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import glob
import hashlib
import json
import sys

FINGERPRINTS = ("mhfp6", "mapc", "map4")
RELEASE_PAIRS = (("2025.09.3", "2025.09.4"), ("2025.09.4", "2026.03.6"))
MAPC_RADIUS = 2


def feature_hash(features):
    features = [f if isinstance(f, bytes) else str(f).encode() for f in features]
    return hashlib.sha1(b"|".join(sorted(features))).hexdigest()[:16]


def encode_census(smi_path, map4_path, out_path):
    import warnings

    import rdkit
    from rdkit import Chem, RDLogger

    from map4_tools import load_map4_calculator

    warnings.simplefilter("ignore")
    RDLogger.DisableLog("rdApp.*")
    map4_calculator = load_map4_calculator(map4_path)
    from mapchiral import mapchiral
    from mhfp.encoder import MHFPEncoder

    features_of = {"mhfp6": lambda mol: MHFPEncoder.shingling_from_mol(mol),
                   "mapc": lambda mol: mapchiral.get_shingles(Chem.Mol(mol), MAPC_RADIUS),
                   "map4": lambda mol: map4_calculator._calculate(mol)}

    def feature_hash_or_error(fp, mol):
        try:
            return feature_hash(features_of[fp](mol))
        except Exception:  # recorded as ERROR, not hidden
            return "ERROR"

    run = {"rdkit": rdkit.__version__, "ids": [], "stereo_annotated": [], "double_bond_stereo": [],
           "given_is_canonical": [], "mhfp6_computed_props_cleared": []}
    for fp in FINGERPRINTS:
        run[fp + "_as_given"], run[fp + "_canonical_input"] = [], []
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        as_given = Chem.MolFromSmiles(smiles)
        if as_given is None:
            continue
        canonical_smiles = Chem.MolToSmiles(as_given)
        canonical_input = Chem.MolFromSmiles(canonical_smiles)
        run["ids"].append(chembl_id)
        run["stereo_annotated"].append("@" in canonical_smiles)
        run["double_bond_stereo"].append("/" in canonical_smiles or "\\" in canonical_smiles)
        run["given_is_canonical"].append(smiles == canonical_smiles)
        for fp in FINGERPRINTS:
            run[fp + "_as_given"].append(feature_hash_or_error(fp, as_given))
            run[fp + "_canonical_input"].append(feature_hash_or_error(fp, canonical_input))
        props_cleared = Chem.Mol(canonical_input)
        props_cleared.ClearComputedProps()
        run["mhfp6_computed_props_cleared"].append(feature_hash_or_error("mhfp6", props_cleared))
    json.dump(run, open(out_path, "w"))
    print(run["rdkit"], len(run["ids"]), "molecules")


def compare(results_dir):
    runs = {run["rdkit"]: run for run in (json.load(open(path))
                                          for path in glob.glob(f"{results_dir}/canonical_input_*.json")
                                          if "summary" not in path)}
    summary = {"releases": sorted(runs), "per_release": {}, "changed_with_canonical_input": {}}
    for release in sorted(runs):
        run = runs[release]
        summary["per_release"][release] = {
            "n_molecules": len(run["ids"]),
            "n_given_is_canonical": sum(run["given_is_canonical"]),
            "n_same_features_from_given_and_canonical": {
                fp: sum(a == b for a, b in zip(run[fp + "_as_given"], run[fp + "_canonical_input"]))
                for fp in FINGERPRINTS},
            "n_failed_with_canonical_input": {fp: run[fp + "_canonical_input"].count("ERROR")
                                              for fp in FINGERPRINTS},
            "n_failed_with_double_bond_stereo": {
                fp: sum(marked for value, marked in zip(run[fp + "_canonical_input"], run["double_bond_stereo"])
                        if value == "ERROR")
                for fp in FINGERPRINTS}}
    for old_release, new_release in RELEASE_PAIRS:
        if old_release not in runs or new_release not in runs:
            continue
        old, new = runs[old_release], runs[new_release]
        assert old["ids"] == new["ids"]
        stereo_annotated, double_bond_stereo = old["stereo_annotated"], old["double_bond_stereo"]
        step = {}
        columns = {fp: fp + "_canonical_input" for fp in FINGERPRINTS}
        columns["mhfp6_computed_props_cleared"] = "mhfp6_computed_props_cleared"
        for name, column in columns.items():
            changed = [a != b for a, b in zip(old[column], new[column])]
            step[name] = {
                "n": sum(changed), "pct": round(100 * sum(changed) / len(changed), 1),
                "n_stereo_annotated": sum(c for c, annotated in zip(changed, stereo_annotated) if annotated),
                "n_other": sum(c for c, annotated in zip(changed, stereo_annotated) if not annotated),
                "n_double_bond_stereo": sum(c for c, marked in zip(changed, double_bond_stereo) if marked)}
        summary["changed_with_canonical_input"][f"{old_release} -> {new_release}"] = step
    json.dump(summary, open(f"{results_dir}/canonical_input_summary.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(sys.argv[2])
    else:
        encode_census(*sys.argv[1:4])
