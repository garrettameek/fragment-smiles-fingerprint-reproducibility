"""Compare the MHFP6 and MAP4C features of the census under two RDKit releases.

In the article: the current release (2026.09.2) against 2026.03.6.

Usage: python 16_compare_current_release.py OLD_JSON NEW_JSON OUT_JSON

    OLD_JSON  results/patch_trace_2026.03.6.json (from 11_trace_patch_releases.py)
    NEW_JSON  results/current_release_<release>.json, written by the first call of
              11_trace_patch_releases.py under the later release
    OUT_JSON  results/current_release_summary.json

Keys written:

    old_release, new_release, n_molecules, n_stereo_annotated
    n_canonical_stereo_flags_differ   molecules whose canonical SMILES gains or loses "@",
                                      "/" or "\\" between the releases
    <fingerprint>: n_failed (exceptions under the later release), n_changed, n_identical,
                   changed_ids, n_changed_stereo_annotated, n_changed_double_bond_stereo

This script imports Python's standard library only. It needs no RDKit or other installed
package, so it runs under any Python 3.8 or later and its output does not depend on the
RDKit release in use.
"""
import json
import sys

old, new = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
assert old["ids"] == new["ids"]
summary = {"old_release": old["rdkit"], "new_release": new["rdkit"], "n_molecules": len(new["ids"]),
           "n_stereo_annotated": sum(new["stereo_annotated"]),
           "n_canonical_stereo_flags_differ":
               sum(a != b for a, b in zip(old["stereo_annotated"], new["stereo_annotated"]))
               + sum(a != b for a, b in zip(old["double_bond_stereo"], new["double_bond_stereo"]))}
for fp in ("mhfp6", "mapc"):
    changed = [i for i, (a, b) in enumerate(zip(old[fp], new[fp])) if a != b]
    summary[fp] = {"n_failed": len(new["errors"][fp]), "n_changed": len(changed),
                   "n_identical": len(new["ids"]) - len(changed),
                   "changed_ids": [new["ids"][i] for i in changed],
                   "n_changed_stereo_annotated": sum(new["stereo_annotated"][i] for i in changed),
                   "n_changed_double_bond_stereo": sum(new["double_bond_stereo"][i] for i in changed)}
json.dump(summary, open(sys.argv[3], "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
