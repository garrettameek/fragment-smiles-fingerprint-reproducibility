"""Test whether a set of molecules still gets the fragment-SMILES features that were stored for it.

The set of molecules is the "reference set", and the file of stored features is the "reference".

In the article: the reference-set check (Table 1).

Usage: python 18_check_reference.py write   SMI REFERENCE_GZ
       python 18_check_reference.py compare SMI REFERENCE_GZ [REPORT_JSON]

    SMI           one molecule per line: SMILES and an identifier, separated by a tab or a space
    REFERENCE_GZ  the reference file (gzip-compressed JSON), written by the first call
    REPORT_JSON   optional file for the report of the second call

The first call is run once, in the environment whose fingerprints are stored (a
library, an index, a model). It records the versions of RDKit, mhfp and mapchiral and,
for every molecule of SMI, its canonical SMILES, its MHFP6 feature strings (mhfp
shingling_from_mol, defaults) and, for its MAP4C features, a str of 16 hexadecimal
characters, the start of the SHA-1 hash of the sorted feature strings (mapchiral
get_shingles, max_radius=2; skipped if mapchiral is not installed). Features are
computed from canonical input: each molecule is parsed, written as canonical SMILES by
the running RDKit and parsed again.

The second call is run in the environment about to be used. It computes the same
features and compares them with the reference. Exit status: 0 if every feature set is
the same, 1 if any differs, 2 if the two runs cannot be compared.

The check says whether the features are the same as the stored ones. It does not say
which of two sets of features is correct. When they differ, the report says what it can
establish about the cause:

    versions      the versions of RDKit, mhfp and mapchiral in the two environments
    input         molecules whose canonical SMILES differs between the two
    how           for each molecule whose MHFP6 features differ, the least that has to
                  be ignored for the two feature sets to agree: chiral tags only;
                  double-bond marks as well; or the order in which the atoms
                  of a fragment are written (the fragments have the same atoms and
                  bonds). This is a description of the strings, not a cause
    cause         the MHFP6 features of the differing molecules are rebuilt in the
                  running environment in two more ways and compared with the reference:
                  with the _StereochemDone property removed from each fragment, and
                  with each fragment built by a Python port of RDKit's pathToSubmol as
                  it was before RDKit 2025.09.4 (pull request 8811). A molecule that
                  either variant restores is attributed to that change. The test can
                  only attribute a difference when the running RDKit is the later one.

MAP4 is not covered. For MAP4C only the number of differing molecules is reported.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import gzip
import hashlib
import json
import os
import re
import sys
import warnings

import rdkit
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fragment_builders import (fragment_from_earlier_function, fragment_without_stereochem_done,  # noqa: E402
                               mhfp_features_with as rebuilt_features)

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

FORMAT = 1
TAG = re.compile(r"\[([A-Za-z][a-z]?)@{1,2}(H\d?)?\]")      # [C@H], [C@@], [N@@H]: no charge, no isotope
N_EXAMPLES = 5


def feature_hash(items):
    items = [s if isinstance(s, bytes) else str(s).encode() for s in items]
    return hashlib.sha1(b"|".join(sorted(items))).hexdigest()[:16]


def version_of(module_name):
    try:
        from importlib.metadata import version
        return version(module_name)
    except Exception:
        return None


def release(version):
    """(2025, 9, 4) for '2025.09.4', so that RDKit versions can be ordered."""
    return tuple(int(x) for x in re.findall(r"\d+", version)[:3])


def read_smi(path):
    rows = []
    for line in open(path).read().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            rows.append((parts[0], parts[1]))
    return rows


def encode(smi_path):
    """The record of the running environment for the molecules of smi_path."""
    from mhfp.encoder import MHFPEncoder
    try:
        from mapchiral import mapchiral
    except ImportError:
        mapchiral = None
    out = {"format": FORMAT, "rdkit": rdkit.__version__, "mhfp": version_of("mhfp"),
           "mapchiral": version_of("mapchiral") if mapchiral else None,
           "python": ".".join(str(x) for x in sys.version_info[:3]),
           "ids": [], "canonical_smiles": [], "input_is_canonical": [], "mhfp6": [],
           "mapc": [] if mapchiral else None, "errors": {}}
    for smi, cid in read_smi(smi_path):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            out["errors"][cid] = "RDKit does not parse the SMILES"
            continue
        can = Chem.MolToSmiles(mol)
        mol = Chem.MolFromSmiles(can)
        out["ids"].append(cid)
        out["canonical_smiles"].append(can)
        out["input_is_canonical"].append(smi == can)
        try:
            out["mhfp6"].append(sorted(s.decode() if isinstance(s, bytes) else str(s)
                                       for s in MHFPEncoder.shingling_from_mol(mol)))
        except Exception as exc:        # recorded, not hidden
            out["mhfp6"].append(None)
            out["errors"][cid] = f"mhfp: {str(exc).strip().splitlines()[-1][:80] if str(exc).strip() else type(exc).__name__}"
        if mapchiral:
            try:
                out["mapc"].append(feature_hash(mapchiral.get_shingles(Chem.Mol(mol), 2)))
            except Exception as exc:
                out["mapc"].append(None)
                out["errors"].setdefault(
                    cid, f"mapchiral: {str(exc).strip().splitlines()[-1][:80] if str(exc).strip() else type(exc).__name__}")
    return out


def without_tags(s):
    return TAG.sub(r"\1", s).replace("@", "")


def without_marks(s):
    return without_tags(s).replace("/", "").replace("\\", "")


def as_graph(s):
    """A fragment string as a description of its graph that does not depend on the order
    in which the atoms are written or on stereochemistry: the sorted labels of its atoms
    after four rounds of neighbor refinement (element, aromaticity and charge of the
    atom, bond orders and labels of its neighbors). Fragment strings are often not valid
    molecules, so the string is parsed without sanitization, and RDKit's own canonical
    SMILES is not unique for such fragments. A string that cannot be parsed stands for
    itself. Equal descriptions mean the same atoms and bonds up to this refinement."""
    mol = Chem.MolFromSmiles(s, sanitize=False)
    if mol is None:
        return without_marks(s)
    labels = [(a.GetAtomicNum(), a.GetIsAromatic(), a.GetFormalCharge()) for a in mol.GetAtoms()]
    for _ in range(4):
        labels = [hashlib.sha1(repr((labels[a.GetIdx()], sorted(
            (str(b.GetBondType()), labels[b.GetOtherAtomIdx(a.GetIdx())]) for b in a.GetBonds()
        ))).encode()).hexdigest()[:12] for a in mol.GetAtoms()]
    return " ".join(sorted(labels))


LEVELS = (("chiral tags only", without_tags),
          ("double-bond marks, with or without chiral tags", without_marks),
          ("the order in which the atoms of a fragment are written, with or without tags", as_graph))


def how_they_differ(old, new):
    """The first level at which two feature sets agree, and one pair of strings to show."""
    only_old, only_new = sorted(set(old) - set(new)), sorted(set(new) - set(old))
    for k, (name, norm) in enumerate(LEVELS):
        if {norm(s) for s in old} == {norm(s) for s in new}:
            earlier = [f for _n, f in LEVELS[:k]]
            fallback = None
            for a in only_old:
                for b in only_new:
                    if norm(b) == norm(a):
                        fallback = fallback or [a, b]
                        if not any(f(a) == f(b) for f in earlier):
                            return name, [a, b]
            return name, fallback
    return "other ways (the fragments differ)", None


def compare(ref, run):
    report = {"reference": {k: ref.get(k) for k in ("rdkit", "mhfp", "mapchiral", "python")},
              "running": {k: run.get(k) for k in ("rdkit", "mhfp", "mapchiral", "python")},
              "n_molecules": len(run["ids"]), "errors_running": run["errors"]}
    if ref.get("format") != FORMAT:
        return None, f"the reference has format {ref.get('format')}, this script writes {FORMAT}"
    if ref["ids"] != run["ids"]:
        return None, ("the molecules differ: the reference has "
                      f"{len(ref['ids'])}, this run {len(run['ids'])}. Use the SMI file of the reference")
    n = len(run["ids"])
    stereo = ["@" in s for s in run["canonical_smiles"]]
    marks = ["/" in s or "\\" in s for s in run["canonical_smiles"]]
    report["n_stereo_annotated"] = sum(stereo)
    report["n_input_not_canonical"] = n - sum(run["input_is_canonical"])
    report["n_canonical_smiles_differ"] = sum(a != b for a, b in zip(ref["canonical_smiles"], run["canonical_smiles"]))

    differ = [i for i in range(n) if ref["mhfp6"][i] != run["mhfp6"][i]]
    m = {"n_differ": len(differ), "n_differ_stereo_annotated": sum(stereo[i] for i in differ),
         "n_differ_other": sum(not stereo[i] for i in differ),
         "n_differ_with_double_bond_mark": sum(marks[i] for i in differ),
         "n_not_encoded": sum(run["mhfp6"][i] is None for i in range(n)), "how": {}, "examples": {}}
    comparable = [i for i in differ if ref["mhfp6"][i] is not None and run["mhfp6"][i] is not None]
    for i in comparable:
        name, pair = how_they_differ(ref["mhfp6"][i], run["mhfp6"][i])
        m["how"][name] = m["how"].get(name, 0) + 1
        if pair and len(m["examples"].setdefault(name, [])) < N_EXAMPLES:
            m["examples"][name].append({"id": run["ids"][i], "reference": pair[0], "running": pair[1]})

    # The cause, tested in the running environment on the molecules that differ.
    flag = port = 0
    unexplained = []
    for i in comparable:
        mol = Chem.MolFromSmiles(run["canonical_smiles"][i])
        want = frozenset(ref["mhfp6"][i])
        by_flag = rebuilt_features(mol, fragment_without_stereochem_done) == want
        by_port = by_flag or rebuilt_features(mol, fragment_from_earlier_function) == want
        flag += by_flag
        port += by_port
        if not by_port:
            unexplained.append(i)
    m["cause"] = {"n_tested": len(comparable),
                  "n_restored_by_removing_StereochemDone": flag,
                  "n_restored_by_port_of_earlier_pathToSubmol": port,
                  "n_not_restored": len(unexplained),
                  "n_not_restored_with_double_bond_mark": sum(marks[i] for i in unexplained),
                  "not_restored_ids": [run["ids"][i] for i in unexplained[:50]]}
    report["mhfp6"] = m

    if ref.get("mapc") is not None and run.get("mapc") is not None:
        d = [i for i in range(n) if ref["mapc"][i] != run["mapc"][i]]
        report["mapc"] = {"n_differ": len(d), "n_differ_stereo_annotated": sum(stereo[i] for i in d),
                          "n_differ_other": sum(not stereo[i] for i in d),
                          "n_not_encoded": sum(run["mapc"][i] is None for i in range(n))}
    else:
        report["mapc"] = None
    report["identical"] = not differ and not (report["mapc"] or {}).get("n_differ")
    report["findings"] = findings(report)
    return report, None


def findings(r):
    """Plain statements of what the comparison establishes, most specific first."""
    out = []
    ref, run, m = r["reference"], r["running"], r["mhfp6"]
    if r["identical"]:
        return [f"All feature sets are the same as in the reference (RDKit {ref['rdkit']} "
                f"and {run['rdkit']})."]
    for package in ("mhfp", "mapchiral"):
        if ref[package] != run[package] and ref[package] and run[package]:
            out.append(f"{package} differs between the two environments ({ref[package]} and "
                       f"{run[package]}). A difference in features may come from the package, and "
                       f"the test of the cause below does not separate the two.")
    if r["n_canonical_smiles_differ"]:
        out.append(f"RDKit's canonical SMILES differs for {r['n_canonical_smiles_differ']} molecules. "
                   f"Their features were computed from different input strings.")
    if m["n_differ"]:
        c = m["cause"]
        out.append(f"MHFP6 features differ for {m['n_differ']} of {r['n_molecules']} molecules "
                   f"({m['n_differ_stereo_annotated']} stereo-annotated, {m['n_differ_other']} other).")
        for name, count in sorted(m["how"].items(), key=lambda kv: -kv[1]):
            out.append(f"  {count} differ{'s' if count == 1 else ''} in {name}.")
        if c["n_restored_by_port_of_earlier_pathToSubmol"]:
            out.append(f"Cause: {c['n_restored_by_port_of_earlier_pathToSubmol']} of {c['n_tested']} are "
                       f"restored when each fragment is built by a port of pathToSubmol as it was "
                       f"before RDKit 2025.09.4 (pull request 8811), {c['n_restored_by_removing_StereochemDone']} "
                       f"of them by removing the _StereochemDone property from each fragment alone. "
                       f"These differences come from the reimplementation of pathToSubmol in RDKit 2025.09.4.")
        if c["n_not_restored"]:
            line = (f"{c['n_not_restored']} of {c['n_tested']} are not restored by either variant")
            if release(run["rdkit"]) < (2025, 9, 4) <= release(ref["rdkit"]):
                line += (". The reference was written under the later RDKit, and the test can only "
                         "attribute a difference when the running RDKit is the later one. Write the "
                         "reference under the earlier release and compare under the later one")
            elif c["n_not_restored_with_double_bond_mark"]:
                line += (f"; {c['n_not_restored_with_double_bond_mark']} of them carry a double-bond "
                         f"stereo mark")
                if release(ref["rdkit"]) < (2026, 3, 3) and release(run["rdkit"]) >= (2026, 3, 1):
                    line += (". The RDKit 2026.03.1 release notes announce a new algorithm for "
                             "canonicalizing double bonds in SMILES output, which was not tested here")
            out.append(line + ".")
        if m["n_not_encoded"]:
            out.append(f"mhfp raises an exception for {m['n_not_encoded']} molecules in this environment.")
    if r["mapc"] and r["mapc"]["n_differ"]:
        out.append(f"MAP4C features differ for {r['mapc']['n_differ']} molecules "
                   f"({r['mapc']['n_differ_stereo_annotated']} stereo-annotated, "
                   f"{r['mapc']['n_differ_other']} other). Their cause was not tested.")
    if r["n_input_not_canonical"]:
        out.append(f"{r['n_input_not_canonical']} SMILES of the input file are not RDKit's canonical "
                   f"SMILES. The features here were computed from canonical input.")
    out.append("Fingerprints, indexes and models stored under the reference environment should be "
               "recomputed before they are used with this one.")
    return out


def main():
    if len(sys.argv) < 4 or sys.argv[1] not in ("write", "compare"):
        print(__doc__)
        return 2
    mode, smi_path, ref_path = sys.argv[1:4]
    run = encode(smi_path)
    if mode == "write":
        with gzip.open(ref_path, "wt") as fh:
            json.dump(run, fh)
        print(f"{ref_path}: {len(run['ids'])} molecules, RDKit {run['rdkit']}, mhfp {run['mhfp']}, "
              f"mapchiral {run['mapchiral']}; {len(run['errors'])} not encoded")
        return 0
    with gzip.open(ref_path, "rt") as fh:
        ref = json.load(fh)
    report, problem = compare(ref, run)
    if problem:
        print(f"cannot compare: {problem}")
        return 2
    print(f"reference: RDKit {ref['rdkit']}, mhfp {ref['mhfp']}, mapchiral {ref['mapchiral']}")
    print(f"running:   RDKit {run['rdkit']}, mhfp {run['mhfp']}, mapchiral {run['mapchiral']}")
    for line in report["findings"]:
        print(line)
    for name, rows in report["mhfp6"]["examples"].items():
        for e in rows[:2]:
            print(f"  example ({name}): {e['id']}  {e['reference']}  ->  {e['running']}")
    if len(sys.argv) > 4:
        json.dump(report, open(sys.argv[4], "w"), indent=1, sort_keys=True)
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
