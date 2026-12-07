"""Count, for each fingerprint, the census molecules that changed from one release to the next.

In the article: the census comparison (Table 1). generality_summary.json is the source of
Table 2 and of Table S1.

Usage: python 03_compare_generality.py RESULTS_DIR

Reads generality_<release>.json (from 03_generality.py) and features_<release>.json.gz (from
01_census_analysis.py, for MHFP6) for every release that has the first, and writes
generality_summary.json:

    releases               in order
    n_molecules, n_stereo_annotated
    changed_from_previous  for each release after the first and each fingerprint (mhfp6, mapc,
                           map4, morgan, morgan_chiral): the molecules whose fingerprint differs
                           from that under the release before ("n"), as a percentage of the
                           census ("pct"), and split into "n_stereo_annotated" and "n_other"
    n_order_dependent      per release, from 03_generality.py
    n_mapc_errors          per release, the molecules for which mapchiral raised an exception

This script imports Python's standard library only. It needs no RDKit or other installed
package, so it runs under any Python 3.8 or later and its output does not depend on the
RDKit release in use.
"""
import glob
import gzip
import json
import os
import sys

results_dir = sys.argv[1]
releases = sorted(os.path.basename(path)[len("generality_"):-len(".json")]
                  for path in glob.glob(f"{results_dir}/generality_*.json") if "summary" not in path)
per_release = {release: json.load(open(f"{results_dir}/generality_{release}.json")) for release in releases}
for release in releases:      # MHFP6 comes from 01_census_analysis.py
    per_release[release]["mhfp6"] = json.load(
        gzip.open(f"{results_dir}/features_{release}.json.gz", "rt"))["mhfp"]

first = per_release[releases[0]]
n_molecules = len(first["ids"])
stereo_annotated = first["stereo_annotated"]

summary = {
    "releases": releases,
    "n_molecules": n_molecules,
    "n_stereo_annotated": sum(stereo_annotated),
    "changed_from_previous": {},
    "n_order_dependent": {release: per_release[release]["n_order_dependent"] for release in releases},
    "n_mapc_errors": {release: sum(str(d).startswith("ERROR") for d in per_release[release]["mapc"])
                      for release in releases},
}
for previous, current in zip(releases, releases[1:]):
    summary["changed_from_previous"][current] = {}
    for fingerprint in ("mhfp6", "mapc", "map4", "morgan", "morgan_chiral"):
        changed = [a != b for a, b in zip(per_release[previous][fingerprint], per_release[current][fingerprint])]
        summary["changed_from_previous"][current][fingerprint] = {
            "n": sum(changed),
            "pct": round(100 * sum(changed) / n_molecules, 1),
            "n_stereo_annotated": sum(c for c, s in zip(changed, stereo_annotated) if s),
            "n_other": sum(c for c, s in zip(changed, stereo_annotated) if not s)}

json.dump(summary, open(f"{results_dir}/generality_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
