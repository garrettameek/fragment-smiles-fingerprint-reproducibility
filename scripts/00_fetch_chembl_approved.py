"""Build the census: approved small-molecule drugs of a ChEMBL release, one record per drug.

In the article: the census (Data, and Additional file 1).

Usage: python 00_fetch_chembl_approved.py              (run from data/)
       python 00_fetch_chembl_approved.py --from-raw   (run from data/; no network)
       python 00_fetch_chembl_approved.py --check      (run from data/; no network)

The first call asks the ChEMBL web services for every molecule with max_phase = 4,
writes the records as returned to chembl37_approved_raw.json (one record per line), and
then writes the census from them. The web services answer from the current ChEMBL release,
which the script prints and stores in the 'raw' file. The files in data/ were retrieved on
2026-11-23 from ChEMBL_37 (release date 2026-05-01). A later run retrieves a later release
under the same file names.

The second call skips the retrieval and writes the census from the stored
chembl37_approved_raw.json. It reproduces the three files below byte for byte.

The third call writes nothing. It builds the census from the stored raw file and
compares it with the three files on disk. Exit status is 1 if a file differs or is
missing. run_all.sh starts with this call.

Every call prints the number of records that satisfy each criterion.

Five criteria are applied in this order. A record passes when

    1. its molecule type is "Small molecule";
    2. it has a canonical SMILES;
    3. it is not flagged inorganic;
    4. ChEMBL's molecule hierarchy does not give it another record as its parent
       (parent_chembl_id is its own ID, or the record has no hierarchy entry);
    5. its SMILES has one component (it contains no ".").

Criteria 1 to 3 give the approved small-molecule records, in which a drug and each of its
salt forms are separate records. Criterion 4 removes the records that ChEMBL assigns to a
parent: salt forms, isotopically labeled forms and a few others. Criterion 5 removes the
parents that are themselves salts or mixtures. No structure is changed: every SMILES is
written as ChEMBL gives it. Records keep the order in which the web services return
them:

    chembl37_approved_raw.json      release, release date, query, and every record
                                    returned (4225 for ChEMBL_37)
    chembl37_approved_records.smi   SMILES and ChEMBL ID (tab-separated) of the records
                                    that pass criteria 1 to 3 (3253 for ChEMBL_37)
    chembl37_approved_smallmol.smi  SMILES and ChEMBL ID (tab-separated) of the census:
                                    the records that pass all five criteria (2110 for
                                    ChEMBL_37); the input of scripts called by run_all.sh
    chembl37_approved_smallmol.csv  the census with ChEMBL ID, preferred name, year of
                                    first approval, ChEMBL chirality code, SMILES. A
                                    comma in a name is written as a space. The
                                    chirality code is stored as ChEMBL gives it and is
                                    not used.

This script imports Python's standard library only. It needs no RDKit or other installed
package, so it runs under any Python 3.8 or later.
"""
import json
import sys
import time
import urllib.error
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data"
RAW = "chembl37_approved_raw.json"
RECORDS = "chembl37_approved_records.smi"
SMI = "chembl37_approved_smallmol.smi"
CSV = "chembl37_approved_smallmol.csv"
TRIES = 8


def get_json(url):
    """The JSON answer of one request. The web services sometimes answer with an error
    for a few minutes, so a failed request is repeated up to TRIES times."""
    for attempt in range(1, TRIES + 1):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "mhfp-serialization-study/1.0"})
            with urllib.request.urlopen(request, timeout=120) as response:
                return json.load(response)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as err:
            if attempt == TRIES:
                raise
            print(f"  request failed ({err}); attempt {attempt} of {TRIES}", flush=True)
            time.sleep(10 * attempt)


def fetch():
    """Every molecule with max_phase = 4 of the current ChEMBL release, written to RAW."""
    status = get_json(BASE + "/status.json")
    print("ChEMBL release:", status["chembl_db_version"], "dated", status["chembl_release_date"])
    records, offset, page_size = [], 0, 1000
    while True:
        page = get_json(f"{BASE}/molecule.json?max_phase=4&limit={page_size}&offset={offset}")
        molecules = page.get("molecules", [])
        for molecule in molecules:
            records.append({
                "chembl_id": molecule.get("molecule_chembl_id"),
                "pref_name": molecule.get("pref_name"),
                "smiles": (molecule.get("molecule_structures") or {}).get("canonical_smiles"),
                "molecule_type": molecule.get("molecule_type"),
                "chirality": molecule.get("chirality"),
                "first_approval": molecule.get("first_approval"),
                "inorganic_flag": molecule.get("inorganic_flag"),
                "parent_chembl_id": (molecule.get("molecule_hierarchy") or {}).get("parent_chembl_id"),
            })
        print(f"  offset {offset}: {len(molecules)} records (total {len(records)})", flush=True)
        if len(molecules) < page_size:
            break
        offset += page_size
        time.sleep(0.3)
    write_raw({"release": status["chembl_db_version"], "release_date": status["chembl_release_date"],
               "query": "molecule.json?max_phase=4", "n_records": len(records), "records": records})
    print("raw records:", len(records))


def write_raw(raw):
    """Write RAW as JSON with one record per line, so that the file can be searched and compared."""
    header = {key: value for key, value in raw.items() if key != "records"}
    lines = ["{"] + [f" {json.dumps(key)}: {json.dumps(value)}," for key, value in header.items()]
    lines.append(' "records": [')
    lines += ["  " + json.dumps(record) + ("," if i < len(raw["records"]) - 1 else "")
              for i, record in enumerate(raw["records"])]
    lines += [" ]", "}"]
    with open(RAW, "w") as fh:
        fh.write("\n".join(lines) + "\n")


# The five criteria of the docstring, in order. Each one sees only the records that pass the criteria
# before it.
CRITERIA = [
    ('1. molecule type is "Small molecule"', lambda r: r["molecule_type"] == "Small molecule"),
    ("2. has a canonical SMILES", lambda r: bool(r["smiles"])),
    ("3. is not flagged inorganic", lambda r: r["inorganic_flag"] != 1),
    ("4. has no other record as its parent",
     lambda r: r["parent_chembl_id"] in (None, r["chembl_id"])),
    ("5. has one component", lambda r: "." not in r["smiles"]),
]


def census():
    """The records of RAW after each criterion, and the text of the three files made from them.

    Returns (raw, steps, files): steps is a list of (label, records that pass the criterion
    and every criterion before it), and files maps a file name to its content."""
    raw = json.load(open(RAW))
    steps, passing = [], raw["records"]
    for label, criterion in CRITERIA:
        passing = [r for r in passing if criterion(r)]
        steps.append((label, passing))
    records, census_records = steps[2][1], steps[4][1]     # after criterion 3, and after all five
    text = lambda value: "" if value is None else str(value)
    files = {
        RECORDS: "".join(f"{r['smiles']}\t{r['chembl_id']}\n" for r in records),
        SMI: "".join(f"{r['smiles']}\t{r['chembl_id']}\n" for r in census_records),
        CSV: "chembl_id,pref_name,first_approval,chirality,smiles\n" + "".join(
            ",".join([r["chembl_id"], text(r["pref_name"]).replace(",", " "),
                      text(r["first_approval"]), text(r["chirality"]), r["smiles"]]) + "\n"
            for r in census_records),
    }
    return raw, steps, files


def report(raw, steps):
    """Print the number of records that pass each criterion, and the number each one removes."""
    print(f"Census from {raw['release']} (release date {raw['release_date']}), "
          f"query {raw['query']}")
    width = max(len(label) for label, _ in steps)
    before = len(raw["records"])
    print(f"  {'records returned':<{width}}  {before:>5}")
    notes = {2: RECORDS, 4: SMI + " (the census)"}
    for i, (label, passed) in enumerate(steps):
        note = f"  -> {notes[i]}" if i in notes else ""
        print(f"  {label:<{width}}  {len(passed):>5}  ({before - len(passed)} removed){note}")
        before = len(passed)
    census_records = steps[-1][1]
    n_stereo_annotated = sum("@" in r["smiles"] for r in census_records)
    print(f"  census: {len(census_records)} records, {n_stereo_annotated} with '@' in the SMILES")


def write_census():
    """The record list and the census files, from the records of RAW."""
    raw, steps, files = census()
    for name, content in files.items():
        with open(name, "w") as fh:
            fh.write(content)
    report(raw, steps)


def check_census():
    """Compare the census built from RAW with the files on disk. Returns the exit status."""
    raw, steps, files = census()
    report(raw, steps)
    differ = []
    for name, content in files.items():
        try:
            same = open(name).read() == content
        except FileNotFoundError:
            same = False
        if not same:
            differ.append(name)
    if differ:
        print(f"ERROR: not the files that {RAW} gives: {', '.join(differ)}", file=sys.stderr)
        return 1
    print(f"  the three files on disk are the ones that {RAW} gives")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--from-raw"], ["--check"]):
        sys.exit(__doc__)
    if sys.argv[1:] == ["--check"]:
        sys.exit(check_census())
    if not sys.argv[1:]:
        fetch()
    write_census()
