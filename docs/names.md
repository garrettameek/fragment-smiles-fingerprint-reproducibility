# Names in the article and in the code

The article cites its Supporting Information as "Additional file 1". The names of the tests are
those of Table 1 of the article.

Script names, result file names and the keys of the result files keep the names under which the
results were first written. The article uses the names on the left.

| In the article | In the code and the result files |
|---|---|
| census | `data/chembl37_approved_smallmol.smi` |
| the ChEMBL records the census is drawn from | `data/chembl37_approved_records.smi`; `record_check_*` |
| library and its queries | `data/library_50k.tsv` |
| compounds of the model test | `data/drift_targets.tsv`; "drift" means across releases |
| stereo-annotated, other | `stereo_annotated`, `other` (`stereo` in files not yet renamed) |
| MHFP6 from mhfp; from RDKit's own implementation | `mhfp`; `rdkit_mhfp6` in `features_*` |
| cause test: as released; with `_StereochemDone` removed; with all computed properties cleared; with the port of the earlier function | `as_released`; `stereochem_done_removed`; `computed_props_cleared`; `earlier_function_port` in `trace_*` and `trace_map_*` |
| cause test: with all computed properties cleared and the fragment atoms in the order of the earlier function | `computed_props_cleared_earlier_atom_order` in `trace_*` |
| cause test by kind of molecule (stereo-annotated or other, with or without a double-bond mark) | `by_group` in `trace_*` |
| cause test: how the MAP4C fragment strings of the stereo-annotated molecules differ | `mapc_fragment_strings` in `trace_map_*` |
| model test: median J of a compound across the change, and its rank correlation with the loss over the targets | `median_J_across`; `loss_against_J_across` in `model_drift_*` |
| MAP4C | `mapc` |
| census comparison across releases for MAP4, MAP4C and the Morgan controls | `generality` |
| J of a molecule across the two releases (J with subscripts v and v' in the article) | `J_with_own_features_in_other_release` in `feature_character_2025.09.3_to_2025.09.4.json`; `median_J_with_own_entry` in `stored_library_*` |
| J with the mirror image | `J_with_mirror_image` in `feature_character_*` |
| a double bond with a stereo label and no stereo atoms | `stereo_label_without_atoms` in `bond_stereo_*` |
| tag test; unsupported tag | `roundtrip_tags`; `n_unsupported`, `pct_unsupported` |
| graph test | `tag_audit` |
| inverted tags (analog pairs) | `n_with_inverted_tags` in `analog_tags_summary.json` |
| model test: same, across, rebuilt | `same`, `across`, `rebuilt` in `model_drift_*` |
| loss of a model; its standard deviation over the folds; its 95% bootstrap interval | `paired` / `loss`: `mean`, `sd`, `bootstrap_interval_95` |
| shortfall of the rebuilt forest | `paired` / `rebuilt_shortfall` |
| percent of held-out compounds whose predicted class differs between two encodings; mean change of their score | `prediction_change` / `across` or `rebuilt`: `pct_class_changed`, `mean_score_change` |
| Tables 2, 3 and 4 and Tables S1 to S4 and S6 to S12 | `manuscript/tables/table2_change.csv`, `table3_amphetamines.csv`, `table4_library.csv`, `tableS1_releases.csv` to `tableS12_loss_random_splits.csv` |

Table 1 of the article lists the tests and has no source file.
