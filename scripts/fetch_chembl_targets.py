"""Fetch labeled compound sets for the model-drift test from the ChEMBL web services.

In the article: the compounds of the model test (Table 1).

Usage: python fetch_chembl_targets.py OUT_TSV OUT_SOURCE_JSON

For each target in TARGETS, every activity record with a pChEMBL value is retrieved,
and those with standard type IC50 or Ki and relation "=" are kept. Records are grouped by compound; a
compound's value is the median of its pChEMBL values, and it is labeled active when
that median is at least 6.0 (1 micromolar). Compounds whose SMILES contains "." are
dropped. Output columns: target, compound, SMILES as given by ChEMBL, median pChEMBL,
label.

The target list was fixed before any model was trained: six targets whose ligands
are often stereo-annotated and two kinases whose ligands mostly are not.

This script imports Python's standard library only, so it needs no installed package and
runs under any Python 3.8 or later. It documents how data/drift_targets.tsv was made and
is not run by run_all.sh.
"""
import json
import statistics
import sys
import time
import urllib.parse
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGETS = ["CHEMBL233", "CHEMBL243", "CHEMBL204", "CHEMBL284", "CHEMBL4822", "CHEMBL2034",
           "CHEMBL203", "CHEMBL279"]
THRESHOLD = 6.0


def get(url):
    for attempt in range(12):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception as exc:
            print("retry", attempt, type(exc).__name__, file=sys.stderr, flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(url)


def main():
    out_tsv, out_prov = sys.argv[1:3]
    status = get(f"{BASE}/status.json")
    prov = {"chembl_db_version": status.get("chembl_db_version"),
            "chembl_release_date": status.get("chembl_release_date"),
            "retrieved": time.strftime("%Y-%m-%d"), "active_threshold_pchembl": THRESHOLD,
            "query": "activity: target_chembl_id, standard_type in (IC50, Ki), "
                     "standard_relation '=', pchembl_value not null", "targets": {}}
    rows = []
    for t in TARGETS:
        info = get(f"{BASE}/target/{t}.json")
        q = urllib.parse.urlencode({
            "target_chembl_id": t, "pchembl_value__isnull": "false", "limit": 1000,
            "only": "molecule_chembl_id,canonical_smiles,pchembl_value,standard_type,standard_relation"})
        url, vals, smi, n_rec = f"{BASE}/activity.json?{q}", {}, {}, 0
        while url:
            page = get(url)
            for a in page["activities"]:
                if a.get("standard_type") not in ("IC50", "Ki") or a.get("standard_relation") != "=":
                    continue
                n_rec += 1
                if not a.get("canonical_smiles") or "." in a["canonical_smiles"]:
                    continue
                vals.setdefault(a["molecule_chembl_id"], []).append(float(a["pchembl_value"]))
                smi[a["molecule_chembl_id"]] = a["canonical_smiles"]
            nxt = page["page_meta"]["next"]
            url = ("https://www.ebi.ac.uk" + nxt) if nxt else None
        n_act = 0
        for c in sorted(vals, key=lambda x: int(x[6:])):
            med = statistics.median(vals[c])
            n_act += med >= THRESHOLD
            rows.append((t, c, smi[c], f"{med:.2f}", str(int(med >= THRESHOLD))))
        prov["targets"][t] = {"name": info["pref_name"], "organism": info["organism"],
                              "activity_records": n_rec, "compounds": len(vals), "active": n_act}
        print(t, info["pref_name"], n_rec, len(vals), n_act, file=sys.stderr, flush=True)
    with open(out_tsv, "w") as f:
        f.write("target\tcompound\tsmiles\tpchembl_median\tactive\n")
        f.writelines("\t".join(r) + "\n" for r in rows)
    json.dump(prov, open(out_prov, "w"), indent=1)


if __name__ == "__main__":
    main()
