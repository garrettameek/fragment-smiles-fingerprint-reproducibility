"""Locate the change in the Morgan fingerprint with chirality between RDKit 2023.09.6 and 2024.09.6.

In the article: the Morgan control with chirality (Section 3.1).

Usage: python 07_trace_morgan_chirality.py SMI OUT_JSON
       python 07_trace_morgan_chirality.py --compare RESULTS_DIR

    SMI          data/chembl37_approved_smallmol.smi
    OUT_JSON     results/morgan_chirality_<release>.json
    RESULTS_DIR  results/

The first call is run under each intermediate RDKit release of interest (2024.09.2
and 2024.09.3 were used). For every census molecule it writes, for each of the
two Morgan controls, a str of 16 hexadecimal characters (the start of the SHA-1 hash of the
bit string), and for the control with chirality a list of its on bits (int). The controls
are computed exactly as in 03_generality.py: radius 2, 2048 bits, without and with
includeChirality.

The second call reads generality_2023.09.6.json, the morgan_chirality_<release>.json
files and generality_2024.09.6.json, orders them by release, and writes
morgan_chirality_summary.json: for each consecutive pair of releases, the number of
census molecules whose fingerprint differs ("n_changed", and "pct_changed" of the census),
and how many of those are stereo-annotated ("n_changed_stereo_annotated").

The change falls between 2024.09.2 and 2024.09.3. The RDKit release notes for
2024.09.3 list the bug fix "Morgan fingerprints with chirality distinguish chiral
atoms too early".

Pinned: Python 3.11, NumPy 1.26.4.
"""
import glob
import hashlib
import json
import statistics
import sys


def fingerprint_hash(fingerprint):
    return hashlib.sha1(fingerprint.ToBitString().encode()).hexdigest()[:16]


def compute(smi_path, out_path):
    import rdkit
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    plain = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    chiral = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    out = {"rdkit": rdkit.__version__, "ids": [], "morgan": [], "morgan_chiral": [],
           "morgan_chiral_bits": []}
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        out["ids"].append(chembl_id)
        out["morgan"].append(fingerprint_hash(plain.GetFingerprint(mol)))
        with_chirality = chiral.GetFingerprint(mol)
        out["morgan_chiral"].append(fingerprint_hash(with_chirality))
        out["morgan_chiral_bits"].append(list(with_chirality.GetOnBits()))
    json.dump(out, open(out_path, "w"))
    print(out["rdkit"], len(out["ids"]), "molecules")


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else 1.0


def spread(values):
    values = sorted(values)
    return {"n": len(values), "median": round(statistics.median(values), 3),
            "q10": round(values[int(0.1 * (len(values) - 1))], 3), "min": round(values[0], 3)}


def compare(results_dir):
    paths = [f"{results_dir}/generality_2023.09.6.json", f"{results_dir}/generality_2024.09.6.json"]
    paths += [path for path in glob.glob(f"{results_dir}/morgan_chirality_*.json") if "summary" not in path]
    runs = sorted((json.load(open(path)) for path in paths), key=lambda run: run["rdkit"])
    first = json.load(open(f"{results_dir}/generality_2023.09.6.json"))
    is_stereo = dict(zip(first["ids"], first["stereo_annotated"]))
    out = {"releases": [run["rdkit"] for run in runs], "n_molecules": len(first["ids"]),
           "n_stereo_annotated": sum(first["stereo_annotated"]), "changed_from_previous": {}}
    for previous, current in zip(runs, runs[1:]):
        assert previous["ids"] == current["ids"]
        row = {}
        for fingerprint in ("morgan", "morgan_chiral"):
            changed_ids = [chembl_id for chembl_id, a, b in
                           zip(previous["ids"], previous[fingerprint], current[fingerprint]) if a != b]
            row[fingerprint] = {
                "n_changed": len(changed_ids),
                "n_changed_stereo_annotated": sum(is_stereo[chembl_id] for chembl_id in changed_ids),
                "pct_changed": round(100 * len(changed_ids) / len(previous["ids"]), 1)}
        if "morgan_chiral_bits" in previous and "morgan_chiral_bits" in current:
            per_molecule = [(is_stereo[chembl_id], a != b, jaccard(bits_a, bits_b))
                            for chembl_id, a, b, bits_a, bits_b in zip(
                                previous["ids"], previous["morgan_chiral"], current["morgan_chiral"],
                                previous["morgan_chiral_bits"], current["morgan_chiral_bits"])]
            row["morgan_chiral"]["J_with_own_bits_in_other_release"] = {
                "changed": (spread([j for _, changed, j in per_molecule if changed])
                            if any(changed for _, changed, _ in per_molecule) else None),
                "stereo_annotated": spread([j for stereo, _, j in per_molecule if stereo])}
        out["changed_from_previous"][f"{previous['rdkit']} -> {current['rdkit']}"] = row
    json.dump(out, open(f"{results_dir}/morgan_chirality_summary.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(out["changed_from_previous"], indent=1))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(sys.argv[2])
    else:
        compute(sys.argv[1], sys.argv[2])
