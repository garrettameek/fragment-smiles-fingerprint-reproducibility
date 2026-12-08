# The reference-set check: its report, its results and its tests

`scripts/18_check_reference.py`; README.md shows how to call it.

## What it reports

The check says whether the features are the same as the stored ones, not which features are
correct. When they differ, it reports the versions of RDKit, mhfp and mapchiral in the two
environments, how many molecules differ, and how the MHFP6 strings differ (chiral tags, double-bond
marks, or the order in which the atoms of a fragment are written). It then rebuilds the MHFP6
features of the differing molecules with a port of RDKit's `pathToSubmol` as it was before
2025.09.4 and reports how many of them that restores, which attributes those differences to the
change described in the article. That attribution works only when the running RDKit is the later
one. Differences that the port does not restore are counted and not explained, apart from a note
when they carry a double-bond stereo mark. MAP4 is not covered, and for MAP4C only the number of
differing molecules is reported.

The two parts of the report answer different questions and do not agree molecule by molecule. The
first describes how the strings look. The second tests a cause. A chiral tag can change the order
in which the writer puts the atoms of a fragment, and the atom numbering can change which tags are
written. For the census at 2025.09.4, 704 molecules differ in the order of the atoms by the look of
their strings, and 508 need the earlier function to get their earlier features back. Read the
counts by look as a description, and take the cause from the second part.

The report file (the optional third argument of `compare`) holds:

- `reference`, `running`: the versions of RDKit, mhfp, mapchiral and Python in the two environments
- `n_canonical_smiles_differ`, `n_input_not_canonical`: molecules whose canonical SMILES differs
  between the two, and input SMILES that are not canonical
- `mhfp6` / `n_differ`, with the counts by group
- `mhfp6` / `how`: for each molecule whose MHFP6 features differ, the least that has to be ignored
  for the two feature sets to agree: chiral tags only, double-bond marks as well, or the order in
  which the atoms of a fragment are written. `examples` gives pairs of strings for each
- `mhfp6` / `cause`: how many of these molecules get their stored features back with the
  `_StereochemDone` property removed from each fragment, and with the port of the earlier function
- `mapc`: the number of molecules whose MAP4C features differ
- `findings`: the same in sentences, as printed

## Results in this repository

Step 18 of `run_all.sh` runs it on the census: identical under 2025.09.3, 1030 molecules different
under 2025.09.4, all of them restored by the port. The same step runs it on the 3253 records from
which the census is taken, where a drug and each of its salt forms are separate records: 1579
different under 2025.09.4, all of them restored by the port.

## Tests

`tests/test_check_reference.py` tests the script on twelve molecules
(`tests/data/reference_set.smi`) under RDKit 2025.09.3, 2025.09.4 and 2026.09.2:

- the usage message, the three exit statuses, and the content of the reference file and of the report
- a reference compared under the release that wrote it is identical
- one change made by hand to a stored reference is found and classed (chiral tags, double-bond
  marks, atom order, other), for MHFP6 and for MAP4C
- the molecules that change between the releases, the cause that the check reports, and the
  feature strings of dexamphetamine in Figure 1 of the article

Step 18 runs the tests. To run them alone, with the environments of those three releases in
`build/` (step 0 of `run_all.sh` makes them):

    uv venv -p 3.11.15 build/env_test
    uv pip install --python build/env_test/bin/python --no-deps -r environments/env_test.txt
    build/env_test/bin/python -m pytest tests -v

pytest runs in an environment of its own and starts the script with the interpreter of each
release. A missing environment fails the test and does not skip it, so a run without failures means
that the check was exercised under all three releases.
