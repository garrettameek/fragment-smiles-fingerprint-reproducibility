"""Draw the 50,000-compound library and 2,000 queries for the stored-library test.

In the article: the library of the library test (Table 1).

Usage: python make_library.py CHEMREPS_GZ OUT_TSV [SOURCE_JSON]

    CHEMREPS_GZ      chembl_37_chemreps.txt.gz from the ChEMBL 37 release directory
                     (sha256 ea6181ce8dc7af41974e35b92e1febb0c9dcbe2c62f7ccc4a5d983ac19f696e7)
    OUT_TSV          library_50k.tsv: ChEMBL ID, SMILES, stereo (1/0), query (1/0)
    SOURCE_JSON      optional: library_50k_source.json, the size of the pool the library
                     was drawn from

Eligible records: single-component SMILES (no '.') of at most 200 characters that
RDKit parses and that have at least two heavy atoms. A record is "stereo-annotated"
if its ChEMBL SMILES contains '@'. With a fixed seed, 25,000 stereo-annotated and
25,000 other records are drawn, and 1,000 of each are marked as queries.

The article defines "stereo-annotated" on RDKit's canonical SMILES. The script stops
if the two definitions disagree for any record it has drawn, so the stereo column of
OUT_TSV follows the article's definition under the RDKit release that runs the script.

The draw shuffles the records that pass the two string tests and takes the first
25,000 of each kind that pass the two RDKit tests, so it does not need the RDKit tests
on the whole file. With SOURCE_JSON, every record is tested after the draw, and
the file records the SHA-256 hash of the input (a str of 64 hexadecimal characters), the RDKit version, the seed, and the
number of records at each stage: all, single-component, of at most 200 characters,
and eligible, the last two split into stereo-annotated and other.

Run once (RDKit 2025.09.3 was used); the output is committed so that every
release sees the same library.
"""
import gzip
import hashlib
import json
import os
import random
import sys

import rdkit
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
SEED, N_DRAWN, N_QUERIES, MAX_LENGTH = 20261120, 25000, 1000, 200
src, out = sys.argv[1:3]
provenance = sys.argv[3] if len(sys.argv) > 3 else None


def eligible(smi):
    mol = Chem.MolFromSmiles(smi)
    return mol is not None and mol.GetNumHeavyAtoms() >= 2


stereo, other = [], []
n_records = n_single = 0
with gzip.open(src, "rt") as fh:
    next(fh)
    for line in fh:
        cid, smi = line.split("\t")[:2]
        n_records += 1
        if "." in smi:
            continue
        n_single += 1
        if len(smi) > MAX_LENGTH:
            continue
        (stereo if "@" in smi else other).append((cid, smi))
rng = random.Random(SEED)
rows = []
for flag, pool in ((1, stereo), (0, other)):
    rng.shuffle(pool)
    kept = []
    for cid, smi in pool:
        if eligible(smi):
            kept.append((cid, smi))
            if len(kept) == N_DRAWN:
                break
    rows += [(cid, smi, flag, 1 if k < N_QUERIES else 0) for k, (cid, smi) in enumerate(kept)]
disagree = [cid for cid, smi, flag, _query in rows
            if ("@" in Chem.MolToSmiles(Chem.MolFromSmiles(smi))) != bool(flag)]
if disagree:
    sys.exit(f"{len(disagree)} drawn records have '@' in the ChEMBL SMILES but not in RDKit's "
             f"canonical SMILES, or the reverse (first: {disagree[0]}); the stereo column would "
             f"not follow the article's definition")
with open(out, "w") as fh:
    for cid, smi, flag, query in rows:
        fh.write(f"{cid}\t{smi}\t{flag}\t{query}\n")
print("of at most", MAX_LENGTH, "characters: stereo", len(stereo), "other", len(other), "written", len(rows))

if provenance:
    file_hash = hashlib.sha256()
    with open(src, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            file_hash.update(block)
    n_eligible = {"stereo_annotated": sum(eligible(smi) for _cid, smi in stereo),
                  "other": sum(eligible(smi) for _cid, smi in other)}
    record = {
        "source": os.path.basename(src),
        "sha256": file_hash.hexdigest(),
        "rdkit": rdkit.__version__,
        "seed": SEED,
        "n_records": n_records,
        "n_single_component": n_single,
        "n_single_component_max_length": {"stereo_annotated": len(stereo), "other": len(other),
                                          "all": len(stereo) + len(other)},
        "n_eligible": dict(n_eligible, all=sum(n_eligible.values())),
        "n_drawn": {"stereo_annotated": sum(r[2] == 1 for r in rows), "other": sum(r[2] == 0 for r in rows)},
        "n_queries": {"stereo_annotated": sum(r[2] == 1 and r[3] == 1 for r in rows),
                      "other": sum(r[2] == 0 and r[3] == 1 for r in rows)},
        "n_drawn_with_stereo_flag_equal_on_canonical_smiles": len(rows) - len(disagree),
    }
    with open(provenance, "w") as fh:
        json.dump(record, fh, indent=1)
        fh.write("\n")
    print("eligible: stereo", n_eligible["stereo_annotated"], "other", n_eligible["other"])
