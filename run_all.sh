#!/usr/bin/env bash
# Rebuild every file in results/, the figures and the sources of the tables. Where the checks on
# the manuscript are present (check_consistency.py, kept with the manuscript sources and not part
# of the public repository), the article and Additional file 1 are then checked against them.
#
#   ./run_all.sh      from the repository root; needs uv, curl, git and network access
#
# The two full runs before the model test had two designs took a little over four hours.
# Environments, downloads and large intermediates go to build/, which is not stored. The inputs
# in data/ are read and not rebuilt (README.md names the script that made each). Each step is a test of
# the article (Table 1) or a part of Additional file 1, and its comment names the section and
# the tables that report it. README.md lists the scripts and result files of every step.
#
# A script with two calls is run once per release, in the environment of that release, and
# once more to compare the files of those runs. The second call does not use RDKit, so the
# environment it runs in does not matter.
set -euo pipefail

SMI=data/chembl37_approved_smallmol.smi       # the census
RECORDS=data/chembl37_approved_records.smi    # the ChEMBL records the census is drawn from
RAND=data/random_smiles_500x5.tsv             # reordered SMILES of 500 census molecules
LIB=data/library_50k.tsv                      # the library and its queries
TARGETS=data/drift_targets.tsv                # the compounds of the model test
MAP4=build/third_party/map4.py
PLATFORM=build/third_party/benchmarking_platform

MAIN="2022.9.5 2023.9.6 2024.9.6 2025.3.6 2025.9.3 2025.9.4 2025.9.6 2026.3.6"
PATCHES="2025.9.4 2025.9.5 2025.9.6 2026.3.1 2026.3.2 2026.3.3 2026.3.4 2026.3.5 2026.3.6"
PYTHON=3.11.15
MAP4_COMMIT=ea88e77605f7dc9517b3cb769a7c535413b81823
PLATFORM_COMMIT=f37fc620cd9d74e3ccb89b778d54770b6c6080d7

py()  { echo "build/env_$1/bin/python"; }                               # interpreter of a release
tag() { "$(py "$1")" -c "import rdkit; print(rdkit.__version__)"; }     # 2025.9.3 -> 2025.09.3
run() { local v=$1 script=$2; shift 2; "$(py "$v")" "scripts/$script.py" "$@"; }

# 0. Setup: one environment per file in environments/, MAP4 and the benchmarking platform at
#    pinned commits, and a check that the census in data/ follows from the stored ChEMBL records,
#    with the number of records that pass each criterion (Section S2).
mkdir -p results build/third_party build/library build/feature_character
for f in environments/env_*.txt; do
  v=${f#environments/env_}; v=${v%.txt}
  uv venv -q --clear -p "$PYTHON" "build/env_$v"
  uv pip install -q --python "$(py "$v")" --no-deps -r "$f"
done
curl -sS -o "$MAP4" "https://raw.githubusercontent.com/reymond-group/map4/$MAP4_COMMIT/map4/map4.py"
if [ ! -d "$PLATFORM" ]; then
  git clone -q https://github.com/rdkit/benchmarking_platform "$PLATFORM"
  git -C "$PLATFORM" checkout -q "$PLATFORM_COMMIT"
fi
(cd data && "../$(py 2025.9.3)" ../scripts/00_fetch_chembl_approved.py --check)

# 1. Census comparison, MHFP6, with mhfp and with RDKit's own MHFP6 (Section 3.1, Sections S1
#    and S3). It also stores the features of each release in results/features_*.json.gz, which
#    step 2 reads and git does not store. Then the input atom order (Section S8).
for V in $MAIN; do
  T=$(tag "$V")
  run "$V" 01_census_analysis "$SMI" "$RAND" results
  run "$V" 01_self_similarity "$RAND" "results/self_similarity_$T.json"
done
run 2026.3.6 01_compare_releases results

# 2. Cause test, MHFP6 (Section 3.2, Section S3): the fragments rebuilt in three ways, against
#    the features stored in step 1.
for V in 2025.9.3 2025.9.4 2025.9.6; do
  run "$V" 02_trace_submol_change "$SMI" results/features_2025.03.6.json.gz "results/trace_$(tag "$V").json"
done

# 3. Census comparison for MAP4, MAP4C and the Morgan controls (Section 3.1, Table 2, Table S1),
#    then the cause test for MAP4 and MAP4C and the fragment strings of MAP4C (Section 3.2,
#    Section S3).
for V in $MAIN; do
  run "$V" 03_generality "$SMI" "$RAND" "$MAP4" "results/generality_$(tag "$V").json"
done
run 2025.9.3 03_compare_generality results
run 2025.9.4 03_trace_submol_change_map "$SMI" "$MAP4" \
  results/generality_2025.09.3.json results/generality_2025.09.4.json results/trace_map_2025.09.4.json

# 4. Library test (Section 3.4, Table 4, Section S2): a library under 2025.09.3 and queries under
#    later releases, with the SMILES as given and with canonical input.
run 2025.9.3 04_featurize_library_mhfp "$LIB" build/library/db_2025.09.3.json.gz
for V in 2025.9.3 2025.9.4 2026.3.6; do
  run "$V" 04_featurize_library_mhfp "$LIB" "build/library/q_$(tag "$V").json.gz" --queries-only
done
for Q in 2025.09.4 2026.03.6; do
  for VARIANT in as_given canonical; do
    run 2025.9.3 04_stored_library build/library/db_2025.09.3.json.gz build/library/q_2025.09.3.json.gz \
      "build/library/q_$Q.json.gz" "$VARIANT" "results/stored_library_2025.09.3_to_${Q}_${VARIANT}.json"
  done
done

# 5. Benchmark check (Section 3.4, Section S9).
for V in 2025.9.3 2025.9.4; do
  run "$V" 05_benchmark_check "$PLATFORM" "results/benchmark_check_$(tag "$V").json"
done

# 6. Worked examples (Figure 1, Section S8).
for V in 2025.9.3 2025.9.4; do
  run "$V" 06_worked_examples "results/worked_examples_$(tag "$V").json"
done
run 2025.9.4 06_compare_worked_examples results/worked_examples_2025.09.3.json \
  results/worked_examples_2025.09.4.json results/worked_examples_summary.json

# 7. The release at which the Morgan control with chirality changed (Section 3.1, Section S1).
for V in 2024.9.2 2024.9.3; do
  run "$V" 07_trace_morgan_chirality "$SMI" "results/morgan_chirality_$(tag "$V").json"
done
run 2024.9.3 07_trace_morgan_chirality --compare results

# 8. Model test with scaffold-grouped folds (Section 3.5, Figure 2, Section S10, Tables S8 to S10),
#    and its earlier form with random splits (Section S11, Tables S11 and S12). The compounds are
#    encoded under each release. 08_model_drift.py then reads those files and does not use RDKit:
#    it runs in the 2025.9.3 environment for the pinned NumPy, SciPy and scikit-learn.
for V in 2025.9.3 2025.9.4; do
  run "$V" 08_featurize_for_drift_analysis "$TARGETS" "$MAP4" "build/drift/$(tag "$V")"
done
run 2025.9.3 08_model_drift build/drift/2025.09.3 build/drift/2025.09.4 \
  results/model_drift_2025.09.3_to_2025.09.4.json
run 2025.9.3 08_model_drift build/drift/2025.09.3 build/drift/2025.09.4 \
  results/model_drift_random_splits_2025.09.3_to_2025.09.4.json --random-splits
#    The test with scaffold-grouped folds again, with 100 and with 500 trees in the random forest
#    in place of 200 (MHFP6 and MAP4C), and the comparison of the three (Section S2, Models).
for N in 100 500; do
  run 2025.9.3 08_model_drift build/drift/2025.09.3 build/drift/2025.09.4 \
    "results/model_drift_trees_${N}_2025.09.3_to_2025.09.4.json" --trees "$N" mhfp6 mapc
done
run 2025.9.3 08_tree_sensitivity results/model_drift_2025.09.3_to_2025.09.4.json \
  results/model_drift_trees_summary.json \
  results/model_drift_trees_100_2025.09.3_to_2025.09.4.json \
  results/model_drift_trees_500_2025.09.3_to_2025.09.4.json

# 9. Content of the features (Section 3.3, Section S1).
for V in 2025.9.3 2025.9.4; do
  T=$(tag "$V")
  run "$V" 09_feature_character "$SMI" "results/feature_character_$T.json" "build/feature_character/$T.json.gz"
done
run 2025.9.4 09_feature_character --compare build/feature_character/2025.09.3.json.gz \
  build/feature_character/2025.09.4.json.gz results/feature_character_2025.09.3_to_2025.09.4.json

# 10. The two entry points of mhfp, a molecule and a SMILES string (Section S3).
for V in 2025.9.3 2025.9.4; do
  run "$V" 10_entry_points "$SMI" "results/entry_points_$(tag "$V").json"
done
run 2025.9.4 10_entry_points --compare results/entry_points_2025.09.3.json \
  results/entry_points_2025.09.4.json results/entry_points_summary.json

# 11. Every patch release from 2025.09.4 to 2026.03.6: the change at 2026.03.6, and the fragments
#     that raise an exception under 2026.03.1 and 2026.03.2 (Section 3.1, Section S4, Table S2).
#     The fragments are also counted under 2025.09.3, before the change. Last, the fragment
#     strings of the molecules with a double-bond stereo mark are written rooted and unrooted
#     under the first and the last of these releases and compared.
for V in $PATCHES; do
  run "$V" 11_trace_patch_releases "$SMI" "results/patch_trace_$(tag "$V").json"
done
run 2026.3.6 11_trace_patch_releases --compare results
for V in 2025.9.3 $PATCHES; do
  run "$V" 11_trace_bond_stereo "$SMI" "results/bond_stereo_$(tag "$V").json"
done
run 2026.3.6 11_trace_bond_stereo --compare results
mkdir -p build/rooting
for V in 2025.9.4 2026.3.6; do
  run "$V" 11_trace_rooting "$SMI" "build/rooting/rooting_$(tag "$V").json.gz"
done
run 2026.3.6 11_trace_rooting --compare build/rooting/rooting_2025.09.4.json.gz \
  build/rooting/rooting_2026.03.6.json.gz results/rooting_summary.json

# 12. Model test for the Morgan control, across its own change at 2024.09.3, in both designs
#     (Section 3.5, Sections S10 and S11).
for V in 2024.9.2 2024.9.3; do
  run "$V" 08_featurize_for_drift_analysis "$TARGETS" --morgan-only "build/drift/$(tag "$V")"
done
run 2025.9.3 08_model_drift build/drift/2024.09.2 build/drift/2024.09.3 \
  results/model_drift_2024.09.2_to_2024.09.3.json morgan_chiral
run 2025.9.3 08_model_drift build/drift/2024.09.2 build/drift/2024.09.3 \
  results/model_drift_random_splits_2024.09.2_to_2024.09.3.json --random-splits morgan_chiral

# 13. Canonical input: what it removes and what it does not (Sections S1, S3 and S4).
for V in 2025.9.3 2025.9.4 2026.3.1 2026.3.2 2026.3.6; do
  run "$V" 13_canonical_input "$SMI" "$MAP4" "results/canonical_input_$(tag "$V").json"
done
run 2026.3.6 13_canonical_input --compare results

# 14. Amphetamine series and analog pairs (Section 3.3, Table 3, Section S7, Table S7).
for V in 2025.9.3 2025.9.4; do
  run "$V" 14_analog_tags "$SMI" "results/analog_tags_$(tag "$V").json"
done
run 2025.9.4 14_analog_tags --compare results/analog_tags_2025.09.3.json \
  results/analog_tags_2025.09.4.json results/analog_tags_summary.json

# 15. Tag test (15_roundtrip_tags.py) and graph test (15_tag_audit.py) (Section 3.3, Section S6,
#     Tables S3, S4 and S6).
for V in 2025.9.3 2025.9.4; do
  run "$V" 15_roundtrip_tags "$SMI" "results/roundtrip_tags_$(tag "$V").json"
  run "$V" 15_tag_audit "$SMI" "results/tag_audit_$(tag "$V").json"
done

# 16. RDKit 2026.09.2: features against 2026.03.6, then the tag test and the graph test
#     (Section S5).
run 2026.9.2 11_trace_patch_releases "$SMI" results/current_release_2026.09.2.json
run 2026.9.2 16_compare_current_release results/patch_trace_2026.03.6.json \
  results/current_release_2026.09.2.json results/current_release_summary.json
run 2026.9.2 15_roundtrip_tags "$SMI" results/roundtrip_tags_2026.09.2.json
run 2026.9.2 15_tag_audit "$SMI" results/tag_audit_2026.09.2.json
#     RDKit 2026.09.3, the first release with the correction of pull request 9894: features against
#     2026.09.2, then the tag test and the graph test.
run 2026.9.3 11_trace_patch_releases "$SMI" results/current_release_2026.09.3.json
run 2026.9.3 16_compare_current_release results/current_release_2026.09.2.json \
  results/current_release_2026.09.3.json results/current_release_2026.09.3_summary.json
run 2026.9.3 15_roundtrip_tags "$SMI" results/roundtrip_tags_2026.09.3.json
run 2026.9.3 15_tag_audit "$SMI" results/tag_audit_2026.09.3.json

# 17. Figures: the drawings of dexamphetamine and menadione in Figure 1, and Figure 2.
run 2025.9.4 17_make_figures results manuscript/figures

# 18. Reference-set check (Section 3.1): features stored under 2025.09.3 and compared under later
#     releases, for the census and for the ChEMBL records it is drawn from (Section S2). Exit
#     status 1 means that features differ, which is the expected result. Then the tests of the
#     script itself (pytest, in the environment "test").
REF=build/reference_2025.09.3.json.gz
run 2025.9.3 18_check_reference write "$SMI" "$REF"
run 2025.9.3 18_check_reference compare "$SMI" "$REF"
for V in 2025.9.4 2026.9.2 2026.9.3; do
  run "$V" 18_check_reference compare "$SMI" "$REF" \
    "results/reference_check_2025.09.3_to_$(tag "$V").json" || [ $? -eq 1 ]
done
RECREF=build/records_2025.09.3.json.gz
run 2025.9.3 18_check_reference write "$RECORDS" "$RECREF"
run 2025.9.4 18_check_reference compare "$RECORDS" "$RECREF" \
  results/record_check_2025.09.3_to_2025.09.4.json || [ $? -eq 1 ]
"$(py test)" -m pytest -q -p no:cacheprovider tests

# 19. The sources of the tables, written from results/ to manuscript/tables/ and results/tables/.
#     Then, where check_consistency.py is present, every number and table cell of the article and
#     of Additional file 1 against them. A nonzero exit status means that the text and the results
#     disagree, or that a placeholder is still in the text.
run 2025.9.4 19_manuscript_tables results manuscript/tables
if [ -f check_consistency.py ]; then
  "$(py 2025.9.4)" check_consistency.py
fi
