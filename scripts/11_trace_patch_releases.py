"""MHFP6 and MAP4C features of the census under one patch release, and the release at which
they change.

In the article: Section 3.1 and Table S2 (every patch release from 2025.09.4 to 2026.03.6).

Usage: python 11_trace_patch_releases.py SMI OUT_JSON
       python 11_trace_patch_releases.py --compare RESULTS_DIR

    SMI          chembl37_approved_smallmol.smi
    OUT_JSON     results/patch_trace_<release>.json
    RESULTS_DIR  results/

The first call is run under every patch release (2025.09.4 to 2025.09.6 and 2026.03.1 to
2026.03.6). For every census molecule, with its SMILES as given, it writes

    id                   ChEMBL ID
    stereo_annotated     canonical SMILES contains "@"
    double_bond_stereo   canonical SMILES contains "/" or "\\"
    mhfp6                str of 16 hexadecimal characters: the start of the SHA-1 hash of the
                         sorted feature strings of mhfp 1.9.6 shingling_from_mol at its defaults
    mapc                 the same for mapchiral 0.0.7 get_shingles(), radius 2 (MAP4C)
    errors / <fingerprint> / <id>   first line of the message, where the fingerprint code
                         raised an exception; the entry is then the str "ERROR"

The second call only reads the files that the first call wrote. It imports Python's standard
library only, so it needs no RDKit and runs under any Python 3.8 or later. It orders the
patch_trace_<release>.json files by release and writes patch_trace_summary.json:

    releases, n_molecules, n_stereo_annotated, n_double_bond_stereo
    n_failed / <release> / <fingerprint>          molecules that raise an exception
    n_failed_with_double_bond_stereo, error_messages   for the releases with failures
    changed_from_previous / "<release> -> <next>" / <fingerprint>:
        n_encoded_in_both, n_changed, n_changed_stereo_annotated, n_changed_double_bond_stereo
    first_to_last / <fingerprint>: n_changed, n_changed_double_bond_stereo

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import glob
import hashlib
import json
import sys

FINGERPRINTS = ("mhfp6", "mapc")
MAPC_RADIUS = 2


def feature_hash(features):
    features = [f if isinstance(f, bytes) else str(f).encode() for f in features]
    return hashlib.sha1(b"|".join(sorted(features))).hexdigest()[:16]


def first_line_of_message(exc):
    lines = [line.strip() for line in str(exc).splitlines() if line.strip()]
    return (lines[1] if len(lines) > 1 else lines[0] if lines else type(exc).__name__)[:80]


def encode_census(smi_path, out_path):
    import warnings

    import rdkit
    from mapchiral import mapchiral
    from mhfp.encoder import MHFPEncoder
    from rdkit import Chem, RDLogger

    warnings.simplefilter("ignore")
    RDLogger.DisableLog("rdApp.*")
    features_of = {"mhfp6": lambda mol: MHFPEncoder.shingling_from_mol(mol),
                   "mapc": lambda mol: mapchiral.get_shingles(Chem.Mol(mol), MAPC_RADIUS)}
    run = {"rdkit": rdkit.__version__, "ids": [], "stereo_annotated": [], "double_bond_stereo": [],
           "mhfp6": [], "mapc": [], "errors": {fp: {} for fp in FINGERPRINTS}}
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        run["ids"].append(chembl_id)
        run["stereo_annotated"].append("@" in canonical_smiles)
        run["double_bond_stereo"].append("/" in canonical_smiles or "\\" in canonical_smiles)
        for fp in FINGERPRINTS:
            try:
                run[fp].append(feature_hash(features_of[fp](mol)))
            except Exception as exc:  # recorded, not hidden
                run[fp].append("ERROR")
                run["errors"][fp][chembl_id] = first_line_of_message(exc)
    json.dump(run, open(out_path, "w"))
    print(run["rdkit"], len(run["ids"]), "molecules;", {fp: len(run["errors"][fp]) for fp in FINGERPRINTS}, "errors")


def compare(results_dir):
    runs = sorted((json.load(open(path)) for path in glob.glob(f"{results_dir}/patch_trace_*.json")
                   if "summary" not in path), key=lambda run: run["rdkit"])
    first, last = runs[0], runs[-1]
    double_bond_stereo, stereo_annotated = first["double_bond_stereo"], first["stereo_annotated"]
    summary = {"releases": [run["rdkit"] for run in runs], "n_molecules": len(first["ids"]),
               "n_stereo_annotated": sum(stereo_annotated), "n_double_bond_stereo": sum(double_bond_stereo),
               "n_failed": {run["rdkit"]: {fp: len(run["errors"][fp]) for fp in FINGERPRINTS} for run in runs},
               "n_failed_with_double_bond_stereo": {}, "error_messages": {},
               "changed_from_previous": {}, "first_to_last": {}}
    for run in runs:
        failed = {fp: [i for i, value in enumerate(run[fp]) if value == "ERROR"] for fp in FINGERPRINTS}
        if any(failed.values()):
            summary["n_failed_with_double_bond_stereo"][run["rdkit"]] = {
                fp: sum(run["double_bond_stereo"][i] for i in failed[fp]) for fp in FINGERPRINTS}
            summary["error_messages"][run["rdkit"]] = {
                fp: sorted(set(run["errors"][fp].values())) for fp in FINGERPRINTS}
    for previous, current in zip(runs, runs[1:]):
        assert previous["ids"] == current["ids"]
        step = {}
        for fp in FINGERPRINTS:
            encoded_in_both = [(a, b, annotated, marked) for a, b, annotated, marked
                               in zip(previous[fp], current[fp], stereo_annotated, double_bond_stereo)
                               if a != "ERROR" and b != "ERROR"]
            changed = [(annotated, marked) for a, b, annotated, marked in encoded_in_both if a != b]
            step[fp] = {"n_encoded_in_both": len(encoded_in_both), "n_changed": len(changed),
                        "n_changed_stereo_annotated": sum(annotated for annotated, _ in changed),
                        "n_changed_double_bond_stereo": sum(marked for _, marked in changed)}
        summary["changed_from_previous"][f"{previous['rdkit']} -> {current['rdkit']}"] = step
    for fp in FINGERPRINTS:
        changed = [marked for a, b, marked in zip(first[fp], last[fp], double_bond_stereo) if a != b]
        summary["first_to_last"][fp] = {"n_changed": len(changed), "n_changed_double_bond_stereo": sum(changed)}
    json.dump(summary, open(f"{results_dir}/patch_trace_summary.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(sys.argv[2])
    else:
        encode_census(sys.argv[1], sys.argv[2])
