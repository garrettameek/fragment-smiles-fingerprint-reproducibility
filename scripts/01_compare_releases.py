"""Gather the census counts of every release into one file.

In the article: the census comparison for MHFP6 (Table 1).

Usage: python 01_compare_releases.py RESULTS_DIR

Reads census_<release>.json (from 01_census_analysis.py) for every release present and writes
release_summary.json: the releases in order, and the counts of each under "per_release".
"""
import glob
import json
import os
import sys

results_dir = sys.argv[1]
per_release = {}
for path in sorted(glob.glob(f"{results_dir}/census_*.json")):
    counts = json.load(open(path))
    release = counts.pop("rdkit")
    assert os.path.basename(path) == f"census_{release}.json", path
    per_release[release] = counts

summary = {"releases": sorted(per_release), "per_release": per_release}
json.dump(summary, open(f"{results_dir}/release_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summary, indent=1, sort_keys=True))
