# Fragment-SMILES fingerprint reproducibility

Data, scripts and results for the article

> Meek GA. Fingerprints built from fragment SMILES depend on the toolkit release: a case study
> with RDKit 2025.09.4. Manuscript in preparation, 2026.

Every release of this repository is archived at Zenodo: 
https://doi.org/10.5281/zenodo.25355367. That DOI covers all releases.

MHFP6, MAP4 and MAP4C describe a molecule by SMILES strings written for its fragments. This
repository measures how those features depend on the RDKit release and on the way the input
SMILES is written, with the fingerprint packages held at fixed versions (mhfp 1.9.6, MAP4 at a
pinned commit, mapchiral 0.0.7).

## Check stored fingerprints before using them under another RDKit release

`scripts/18_check_reference.py` tests whether a set of molecules still gets the features that
were stored for it. It needs RDKit and mhfp, and uses mapchiral if it is installed.
`requirements.txt` gives a default environment for it. With Python 3.11 or 3.12 as `python3`:

    python3 -m venv .venv && source .venv/bin/activate && python -m pip install -r requirements.txt

This is one line on purpose: if the environment cannot be made, nothing is installed into the
environment that is already active.

To try the check on the twelve molecules of `tests/data/reference_set.smi`:

    python scripts/18_check_reference.py write   tests/data/reference_set.smi reference.json.gz
    python scripts/18_check_reference.py compare tests/data/reference_set.smi reference.json.gz

Both lines run in one environment here, so the second prints "All feature sets are the same as in
the reference" and exits with status 0. For another set of molecules and two environments:

    python scripts/18_check_reference.py write   reference.smi reference.json.gz
    python scripts/18_check_reference.py compare reference.smi reference.json.gz report.json

Run the first line once, in the environment that produced the stored fingerprints, and the second
in the environment about to be used. The input file has one molecule per line: SMILES and an
identifier, separated by a tab or a space. The exit status is 0 when every feature set is the
same, 1 when any differs and 2 when the two runs cannot be compared.

The check says whether the features are the same as the stored ones, not which features are
correct. When they differ, the report gives the software versions of both environments, how many
molecules differ, and how the MHFP6 strings differ. `docs/reference_check.md` describes the
report, the results for the census and the tests of the script.

## Reproduce the results

Requirements: [uv](https://docs.astral.sh/uv/), `curl`, `git` and network access.

    ./run_all.sh

`run_all.sh` builds one environment per RDKit release from the files in `environments/` and runs the
nineteen steps below. A complete run
takes four to four and a half hours on one node, with about 5 GB of memory and a few gigabytes under
`build/`. `docs/environments.md` lists the releases, the pinned packages and how to change an
environment.

## Layout

    scripts/       analysis scripts; each takes its inputs and outputs as arguments
    data/          input molecules, with notes on how they were made
    results/       one JSON file per release and test; results/tables/ holds some of them as CSV
    environments/  one file per environment: every installed package with its version
    tests/         tests of scripts/18_check_reference.py (pytest)
    run_all.sh     rebuilds results/ from the pinned environments
    slurm/         batch scripts for run_all.sh and for two of its steps alone
    manuscript/    the figures and the sources of the tables of the article, written by steps
                   17 and 19
    docs/          names used in the code, the environments and the reference-set check
    build/         created by run_all.sh; environments and intermediates, not stored

## Steps of `run_all.sh`

A script carries the number of the step that first runs it. Step 12 reruns the scripts of step 8
for the Morgan control, so no script is numbered 12. `map4_tools.py` and
`fragment_builders.py` are helpers. The docstring of each script lists its arguments and the keys
of the file it writes. Where the article and the code name a quantity differently,
`docs/names.md` gives both names.

| Step | Test of the article, or what the step does | Scripts | Result files |
|---|---|---|---|
| 0 | Setup: environments, MAP4, the benchmarking platform; check of the census | `00_fetch_chembl_approved.py --check` | none |
| 1 | Census comparison across releases, MHFP6; input atom order | `01_census_analysis.py`, `01_self_similarity.py`, `01_compare_releases.py` | `census_*`, `self_similarity_*`, `release_summary.json` |
| 2 | Cause test, MHFP6 | `02_trace_submol_change.py` | `trace_*` |
| 3 | Census comparison across releases and cause test, MAP4, MAP4C, Morgan controls | `03_generality.py`, `03_compare_generality.py`, `03_trace_submol_change_map.py` | `generality_*`, `trace_map_*` |
| 4 | Library test | `04_featurize_library_mhfp.py`, `04_stored_library.py` | `stored_library_*` |
| 5 | Benchmark check | `05_benchmark_check.py` | `benchmark_check_*` |
| 6 | Worked examples (Figure 1) | `06_worked_examples.py`, `06_compare_worked_examples.py` | `worked_examples_*` |
| 7 | Release at which the Morgan control with chirality changed | `07_trace_morgan_chirality.py` | `morgan_chirality_*` |
| 8, 12 | Model test, and the same for the Morgan control across 2024.09.3 | `08_featurize_for_drift_analysis.py`, `08_model_drift.py`, `08_tree_sensitivity.py` | `model_drift_*` |
| 9 | Content of the features | `09_feature_character.py` | `feature_character_*` |
| 10 | Entry points of mhfp | `10_entry_points.py` | `entry_points_*` |
| 11 | Patch releases from 2025.09.4 to 2026.03.6 | `11_trace_patch_releases.py`, `11_trace_bond_stereo.py`, `11_trace_rooting.py` | `patch_trace_*`, `bond_stereo_*`, `rooting_summary.json` |
| 13 | Canonical input | `13_canonical_input.py` | `canonical_input_*` |
| 14 | Amphetamine series and analog pairs | `14_analog_tags.py` | `analog_tags_*` |
| 15 | Tag test, with the graph test as a check | `15_roundtrip_tags.py`, `15_tag_audit.py` | `roundtrip_tags_*`, `tag_audit_*` |
| 16 | RDKit 2026.09.2 against 2026.03.6, and 2026.09.3 against 2026.09.2 | `16_compare_current_release.py`, and scripts of steps 11 and 15 | `current_release_*` |
| 17 | Figures | `17_make_figures.py` | `manuscript/figures/` |
| 18 | Reference-set check, and the tests of its script | `18_check_reference.py`, `tests/` | `reference_check_*`, `record_check_*` |
| 19 | Table sources | `19_manuscript_tables.py` | `manuscript/tables/`, `results/tables/` |

## Data

| File in `data/` | Content | Made by |
|---|---|---|
| `chembl37_approved_smallmol.smi`, `.csv` | census: 2110 approved small-molecule drugs of ChEMBL 37, one record per drug | `00_fetch_chembl_approved.py` |
| `chembl37_approved_records.smi` | the 3253 approved small-molecule records from which the census is taken | `00_fetch_chembl_approved.py` |
| `chembl37_approved_raw.json`, `chembl37_approved_source.md` | the 4225 records as returned, the retrieval query and the five criteria of the census | `00_fetch_chembl_approved.py`; the note by hand |
| `library_50k.tsv`, `library_50k_source.json` | 50,000 ChEMBL 37 compounds, the 2,000 used as queries, and the pool they were drawn from | `make_library.py` |
| `random_smiles_500x5.tsv` | five equivalent SMILES for each of 500 census molecules | `make_random_smiles.py`, under RDKit 2026.09.2 |
| `drift_targets.tsv`, `drift_targets_source.json` | compounds with IC50 or Ki values for eight ChEMBL 37 targets, and the retrieval query | `fetch_chembl_targets.py` |

`run_all.sh` reads these files and does not rebuild them. Step 0 checks that the census follows
from the stored ChEMBL records and prints the number of records that pass each criterion. The
same check runs without an environment:

    cd data && python3 ../scripts/00_fetch_chembl_approved.py --check

The library was drawn from `chembl_37_chemreps.txt.gz`
(sha256 `ea6181ce8dc7af41974e35b92e1febb0c9dcbe2c62f7ccc4a5d983ac19f696e7`). `make_library.py`
under RDKit 2025.09.3 rewrites `library_50k.tsv` from that file byte for byte. The benchmark
compound lists come from <https://github.com/rdkit/benchmarking_platform>. Neither source is
stored here.

## Software studied

mhfp 1.9.6, MAP4 (<https://github.com/reymond-group/map4>), mapchiral 0.0.7 and RDKit. None of
them is redistributed here.

## License

The scripts and the result files are released under the MIT License (`LICENSE`). The files in
`data/` are derived from ChEMBL 37, which is distributed under the Creative Commons
Attribution-ShareAlike 4.0 license.

## Author

Garrett A. Meek. The article gives the address for correspondence.
