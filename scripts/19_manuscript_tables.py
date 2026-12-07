#!/usr/bin/env python3
"""Rebuild the source tables of the manuscript from the result files.

Usage: python3 scripts/19_manuscript_tables.py [RESULTS_DIR [OUT_DIR [RESULT_TABLES_DIR]]]

    RESULTS_DIR        folder with the JSON result files (default: results)
    OUT_DIR            folder for the sources of the tables of the article
                       (default: manuscript/tables)
    RESULT_TABLES_DIR  folder for the result files that read better as tables
                       (default: RESULTS_DIR/tables)

Every table of the article and of the Supporting Information, and the string table of
Figure 1, is written as one CSV file with one row per table row. The first column,
``key``, is the row label as the table prints it. The checks on the manuscript, which are
kept with the manuscript sources, compare each printed cell with these files and rebuild
them in memory first, so a CSV file that no longer follows from results/ fails the check.

Values are copied from the result files without rounding. Two kinds of column are
derived: the mean number of shared neighbors in ``table4_library.csv``, which is ten
times the stored mean overlap, and the two ``frac_`` columns of ``table2_change.csv``,
which are a stored count divided by the stored size of its group (the table prints them
as percents). A cell the table leaves empty is an empty field.

Some result files hold a table inside nested JSON. For a reader, the same values are also
written as CSV files to RESULT_TABLES_DIR, one row per record and nothing derived:

    model_drift_<old>_to_<new>_auc_by_fold.csv   the ROC AUC of every fold of the model test
    model_drift_random_splits_..._auc_by_fold.csv  (and of its earlier form with random splits):
                                                 target, fingerprint, model, encoding of the
                                                 held-out compounds, group of compounds, fold
    analog_pairs_<release>.csv                   the analog pairs: ChEMBL ID of the census
                                                 molecule, edit, SMILES of the analog, J of the
                                                 pair, number of features with inverted tags
    benchmark_check_by_target.csv                the benchmark check: one row per target, with
                                                 the mean AUC and enrichment under each release

The JSON files stay the results of record. The checks on the manuscript rebuild both sets of CSV files
in memory and compare them with the files on disk.

This script imports Python's standard library only. It needs no RDKit or other installed
package, so it runs under any Python 3.8 or later.
"""
import csv
import json
import os
import sys

FINGERPRINTS = [("MHFP6", "mhfp6"), ("MAP4C", "mapc"), ("MAP4", "map4"),
                ("Morgan, radius 2", "morgan"), ("Morgan, radius 2, chirality", "morgan_chiral")]

# Atom of each row of Figure 1, as "rank<canonical rank>_r<radius>" in
# worked_examples_summary.json. The ranks are those of Chem.CanonicalRankAtoms on
# C[C@H](N)Cc1ccccc1 and CC1=CC(=O)c2ccccc2C1=O (scripts/06_worked_examples.py).
FIGURE1 = [("(a) methyl C, 1", "dexamphetamine_a", "rank0_r1"),
           ("methyl C, 2", "dexamphetamine_a", "rank0_r2"),
           ("stereocenter, 1", "dexamphetamine_a", "rank9_r1"),
           ("N, 1", "dexamphetamine_a", "rank1_r1"),
           ("N, 2", "dexamphetamine_a", "rank1_r2"),
           ("CH_2, 1", "dexamphetamine_a", "rank7_r1"),
           ("ring C bearing the chain, 2", "dexamphetamine_a", "rank8_r2"),
           ("ring C next to it, 3", "dexamphetamine_a", "rank5_r3"),
           ("(b) carbonyl C, 1", "menadione", "rank9_r1"),
           ("carbonyl O, 2", "menadione", "rank2_r2")]

# Rows of Table 3. The (S) or (R) that the table prints before each name is not typed here: it
# is the Cahn-Ingold-Prelog descriptor that RDKit assigns (key "cip" of
# analog_tags_summary.json), so the table gate fails if a printed descriptor is not the stored one.
AMPHETAMINES = [("Amphetamine", "series", "dexamphetamine"),
                ("4-Fluoro", "series", "4-fluoro"),
                ("4-Methoxy", "series", "4-methoxy"),
                ("N-Methyl", "series", "N-methyl"),
                ("Amphetamine", "enantiomer", "(R)-amphetamine")]

EDITS = [("Aromatic F to Cl", "F_to_Cl"), ("Aromatic Cl to Br", "Cl_to_Br"),
         ("Hydroxyl to methoxy", "OH_to_OMe"), ("Primary amine to N-methyl", "NH2_to_NHMe"),
         ("All", "all")]

# Names of the targets of the model test, by ChEMBL target identifier (as in
# scripts/17_make_figures.py). The rows of Tables S9, S10 and S12 are not in this order: they are
# ordered by the loss under MHFP6, as Figure 2 is (targets_by_loss below).
TARGETS = [("HIV-1 protease", "CHEMBL243"), ("Glucocorticoid receptor", "CHEMBL2034"),
           ("μ-Opioid receptor", "CHEMBL233"), ("β-Secretase 1", "CHEMBL4822"),
           ("Dipeptidyl peptidase 4", "CHEMBL284"), ("Thrombin", "CHEMBL204"),
           ("VEGFR2", "CHEMBL279"), ("EGFR", "CHEMBL203")]

ARMS = ("same", "across", "rebuilt")


def targets_by_loss(drift):
    """TARGETS ordered by the loss of the random forest under MHFP6 on stereo-annotated compounds
    in the result file drift, largest first. Figure 2 orders its targets by the same quantity."""
    def loss(target):
        auc = drift["targets"][target[1]]["fingerprints"]["mhfp6"]["auc"]["random_forest"]
        return auc["same"]["stereo_annotated"] - auc["across"]["stereo_annotated"]
    return sorted(TARGETS, key=loss, reverse=True)


def build_all(results="results"):
    """{file name: (column names, rows)} for every table, from the JSON files in `results`."""
    def load(name):
        with open(os.path.join(results, name)) as fh:
            return json.load(fh)

    out = {}

    # Table 2: change at 2025.09.4 (census comparison)
    gen = load("generality_summary.json")
    at = gen["changed_from_previous"]["2025.09.4"]
    group_size = {"n_stereo_annotated": gen["n_stereo_annotated"],
                  "n_other": gen["n_molecules"] - gen["n_stereo_annotated"]}

    def fraction_of_group(fp, group):
        """Changed molecules of one group as a fraction of the group; empty when none changed."""
        return at[fp][group] / group_size[group] if at[fp][group] else ""

    out["table2_change.csv"] = (
        ["key", "n", "pct", "n_stereo_annotated", "frac_stereo_annotated", "n_other", "frac_other"],
        [{"key": label, "n": at[fp]["n"], "pct": at[fp]["pct"] if at[fp]["n"] else "",
          "n_stereo_annotated": at[fp]["n_stereo_annotated"],
          "frac_stereo_annotated": fraction_of_group(fp, "n_stereo_annotated"),
          "n_other": at[fp]["n_other"], "frac_other": fraction_of_group(fp, "n_other")}
         for label, fp in FINGERPRINTS])

    # Figure 1: feature strings that differ
    worked = load("worked_examples_summary.json")["across_releases"]
    rows = []
    for label, mol, env in FIGURE1:
        _symbol, old, new = worked[mol]["differing_environments"][env]
        rows.append({"key": label, "old": old, "new": new})
    out["figure1_strings.csv"] = (["key", "old", "new"], rows)

    # Table 3: amphetamine series
    analogs = load("analog_tags_summary.json")
    rows = []
    for label, group, name in AMPHETAMINES:
        e = analogs[group][name]
        rows.append({"key": f"({','.join(e['cip'])})-{label}", "canonical_smiles": e["canonical_smiles"],
                     "methyl_old": e["methyl_feature"][0], "methyl_new": e["methyl_feature"][1],
                     "J_S_old": e["J_to_dexamphetamine"][0], "J_S_new": e["J_to_dexamphetamine"][1],
                     "J_R_old": e["J_to_R_amphetamine"][0], "J_R_new": e["J_to_R_amphetamine"][1]})
    out["table3_amphetamines.csv"] = (list(rows[0]), rows)

    # Table 4: library test
    lib = load("stored_library_2025.09.3_to_2025.09.4_canonical.json")
    spec = [("J_v,v' of a query, median", "exact", "median_J_with_own_entry", 1),
            ("Feature set identical to its own entry, % of queries", "exact", "pct_J_with_own_entry_is_1", 1),
            ("Own entry ranked first, % of queries", "exact", "pct_own_entry_first", 1),
            ("Nearest neighbors shared with a 2025.09.3 query, mean of ten", "exact",
             "top10_mean_overlap_with_control", 10),
            ("All ten nearest neighbors shared, % of queries", "exact", "top10_pct_identical_to_control", 1),
            ("Own entry returned by the LSH forest, % of queries", "lsh", "pct_own_entry_returned", 1)]
    out["table4_library.csv"] = (
        ["key", "stereo_annotated", "other"],
        [{"key": label, "stereo_annotated": lib["stereo_annotated"][kind][field] * k,
          "other": lib["other"][kind][field] * k} for label, kind, field, k in spec])

    # Table S1: change per release (census comparison)
    releases = list(gen["changed_from_previous"])
    cols = ["key"] + [f"{c}_{r}" for r in releases for c in ("n", "pct")]
    rows = []
    for label, fp in FINGERPRINTS:
        row = {"key": label}
        for r in releases:
            cell = gen["changed_from_previous"][r][fp]
            row[f"n_{r}"] = cell["n"]
            row[f"pct_{r}"] = cell["pct"] if cell["n"] else ""
        rows.append(row)
    out["tableS1_releases.csv"] = (cols, rows)

    # Table S2: patch releases
    patch = load("patch_trace_summary.json")
    rows = []
    for old, new in (("2025.09.6", "2026.03.1"), ("2026.03.1", "2026.03.2"),
                     ("2026.03.2", "2026.03.3")):
        step = patch["changed_from_previous"][f"{old} -> {new}"]
        row = {"key": f"{old} to {new}"}
        for fp in ("mhfp6", "mapc"):
            row[f"{fp}_changed"] = step[fp]["n_changed"]
            row[f"{fp}_encoded"] = step[fp]["n_encoded_in_both"]
            row[f"{fp}_exceptions"] = patch["n_failed"][new][fp]
        rows.append(row)
    out["tableS2_patch.csv"] = (list(rows[0]), rows)

    # Table S3: unsupported tags (tag test)
    tags = {v: load(f"roundtrip_tags_{v}.json")["mhfp_features"] for v in ("2025.09.3", "2025.09.4")}
    rows = []
    for label, group in (("1", "1"), ("2 or 3", "2-3"), ("4 or more", "4+"), ("All", "all")):
        row = {"key": label, "n_molecules": tags["2025.09.3"][group]["n_molecules"]}
        for tag, v in (("old", "2025.09.3"), ("new", "2025.09.4")):
            g = tags[v][group]
            row[f"{tag}_unsupported"] = g["n_unsupported"]
            row[f"{tag}_tagged"] = g["n_tagged_features"]
            row[f"{tag}_pct"] = g["pct_unsupported"]
        rows.append(row)
    out["tableS3_tags.csv"] = (list(rows[0]), rows)

    # Table S4: unsupported tags of the per-atom fragments, as built and after the reset (tag test)
    rows = []
    for v in ("2025.09.3", "2025.09.4"):
        fragments = load(f"roundtrip_tags_{v}.json")["per_atom_fragments"]
        for label, arm in (("as built", "as_built"), ("after the reset", "terminal_hydrogen_state_reset")):
            rows.append({"key": f"{v}, {label}", "n_tagged": fragments[arm]["n_tagged_features"],
                         "n_unsupported": fragments[arm]["n_unsupported"], "pct": fragments[arm]["pct_unsupported"]})
    out["tableS4_reset.csv"] = (list(rows[0]), rows)

    # Table S6: tags that RDKit removes from feature strings, by the group that the graph test gives
    # to the tagged atom (the tag test and the graph test compared tag by tag)
    removed = {v: load(f"tag_audit_{v}.json")["feature_strings"]["tags_removed_by_perception"]
               for v in ("2025.09.3", "2025.09.4")}
    rows = []
    for label, group in (("Cannot be a stereocenter", "cannot"),
                         ("Neighbors differ only in the aromatic flag", "inherited_only"),
                         ("Undecided", "undecided"), ("Possible ring center", "can")):
        row = {"key": label}
        for tag, v in (("old", "2025.09.3"), ("new", "2025.09.4")):
            row[f"{tag}_n"] = removed[v]["by_group"][group]
            row[f"{tag}_pct"] = round(100.0 * removed[v]["by_group"][group] / removed[v]["n"], 4)
        rows.append(row)
    out["tableS6_removed_tags.csv"] = (list(rows[0]), rows)

    # Table S7: analog pairs
    rows = []
    for label, edit in EDITS:
        p = analogs["pairs"][edit]
        row = {"key": label, "n": p["n"]}
        for tag in ("old", "new"):
            row[f"{tag}_n"] = p[tag]["n_with_inverted_tags"]
            row[f"{tag}_pct"] = p[tag]["pct_with_inverted_tags"]
        row["old_J_median"], row["new_J_median"] = p["old"]["median_J"], p["new"]["median_J"]
        rows.append(row)
    out["tableS7_pairs.csv"] = (list(rows[0]), rows)

    # Tables S8 to S10: model test with scaffold-grouped folds. Tables S11 and S12: the same with
    # random splits (the means and the loss by target).
    def model_test_tables(drift, morgan, targets):
        """The tables of means, of AUC by target and of loss by target, for one split design.
        targets gives the order of the rows by target."""
        rows = []
        for label, fp, src in [(lab, fp, drift) for lab, fp in FINGERPRINTS if fp != "morgan"] + \
                              [("Morgan, radius 2, chirality, across 2024.09.3", "morgan_chiral", morgan)]:
            mean = src["mean_over_targets"][fp]
            row = {"key": label}
            for model in ("random_forest", "nearest_neighbors"):
                for group in ("stereo_annotated", "other"):
                    for arm in ARMS:
                        row[f"{model}_{group}_{arm}"] = mean[model][group][arm]
            rows.append(row)
        means = (list(rows[0]), rows)

        rows = []
        for label, cid in targets:
            row = {"key": label, "n": drift["targets"][cid]["n"], "n_stereo_annotated": drift["targets"][cid]["n_stereo_annotated"]}
            for tag, fp, src in (("mhfp6", "mhfp6", drift), ("mapc", "mapc", drift),
                                 ("morgan_chiral", "morgan_chiral", morgan)):
                auc = src["targets"][cid]["fingerprints"][fp]["auc"]["random_forest"]
                for arm in ARMS:
                    row[f"{tag}_{arm}"] = auc[arm]["stereo_annotated"]
            rows.append(row)
        by_target = (list(rows[0]), rows)

        # Tables S10 and S12: loss of the random forest on stereo-annotated held-out compounds, by target and
        # for the mean over the targets: mean and standard deviation over the folds, and the
        # bootstrap interval (scripts/08_model_drift.py, "paired")
        series = (("mhfp6", "mhfp6", drift), ("mapc", "mapc", drift), ("morgan_chiral", "morgan_chiral", morgan))
        rows = []
        for label, cid in targets + [("Mean of the eight targets", None)]:
            row = {"key": label}
            for tag, fp, src in series:
                if cid is None:
                    loss = src["mean_over_targets"][fp]["random_forest"]["stereo_annotated"]["paired"]["loss"]
                else:
                    loss = src["targets"][cid]["fingerprints"][fp]["paired"]["random_forest"]["loss"]["stereo_annotated"]
                row[f"{tag}_loss"], row[f"{tag}_sd"] = loss["mean"], loss["sd"]
                row[f"{tag}_lo"], row[f"{tag}_hi"] = loss["bootstrap_interval_95"]
            rows.append(row)
        loss = (list(rows[0]), rows)
        return means, by_target, loss

    main = load("model_drift_2025.09.3_to_2025.09.4.json")
    targets = targets_by_loss(main)   # one order for both designs, so that Tables S10 and S12 read alike
    out["tableS8_means.csv"], out["tableS9_targets.csv"], out["tableS10_loss.csv"] = model_test_tables(
        main, load("model_drift_2024.09.2_to_2024.09.3.json"), targets)
    out["tableS11_means_random_splits.csv"], _, out["tableS12_loss_random_splits.csv"] = model_test_tables(
        load("model_drift_random_splits_2025.09.3_to_2025.09.4.json"),
        load("model_drift_random_splits_2024.09.2_to_2024.09.3.json"), targets)
    return out


def build_result_tables(results="results"):
    """{file name: (column names, rows)} for the result files that are also written as tables."""
    def load(name):
        with open(os.path.join(results, name)) as fh:
            return json.load(fh)

    out = {}
    target_name = {cid: label for label, cid in TARGETS}

    # Model test: the AUC of every fold, in long form
    for name in ("model_drift_2025.09.3_to_2025.09.4", "model_drift_2024.09.2_to_2024.09.3",
                 "model_drift_random_splits_2025.09.3_to_2025.09.4",
                 "model_drift_random_splits_2024.09.2_to_2024.09.3"):
        drift = load(name + ".json")
        rows = []
        for cid, target in drift["targets"].items():
            for fingerprint, values in target["fingerprints"].items():
                for model, by_arm in values["auc_per_fold"].items():
                    for arm, by_group in by_arm.items():
                        for group, aucs in by_group.items():
                            for fold, auc in enumerate(aucs):
                                rows.append({"target": cid, "target_name": target_name[cid],
                                             "fingerprint": fingerprint, "model": model,
                                             "held_out_encoding": arm, "group": group, "fold": fold,
                                             "auc": "" if auc is None else auc})
        out[name + "_auc_by_fold.csv"] = (list(rows[0]), rows)

    # Analog pairs: one row per pair, under each release
    for release in ("2025.09.3", "2025.09.4"):
        pairs = load(f"analog_tags_{release}.json")["pairs"]
        cols = ["chembl_id", "edit", "analog_smiles", "J", "n_features_with_inverted_tags"]
        rows = [{"chembl_id": pair["id"], **{col: pair[col] for col in cols[1:]}} for pair in pairs]
        out[f"analog_pairs_{release}.csv"] = (cols, rows)

    # Benchmark check: one row per target, both releases side by side
    releases = ("2025.09.3", "2025.09.4")
    benchmark = {release: load(f"benchmark_check_{release}.json")["targets"] for release in releases}
    counts = ("n_actives", "n_decoys", "n_stereo_annotated", "n_unparsed_dropped")
    rows = []
    for target, first in benchmark[releases[0]].items():
        row = {"target": target}
        for count in counts:
            assert all(benchmark[release][target][count] == first[count] for release in releases), (target, count)
            row[count] = first[count]
        for measure in ("mean_auc", "mean_enrichment_factor_1pct"):
            for release in releases:
                row[f"{measure}_{release}"] = benchmark[release][target][measure]
        rows.append(row)
    out["benchmark_check_by_target.csv"] = (list(rows[0]), rows)
    return out


def as_text(cols, rows):
    """The CSV text of one table, so that a file on disk can be compared with a rebuild."""
    import io
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({c: r.get(c, "") for c in cols})
    return buf.getvalue()


def main():
    results = sys.argv[1] if len(sys.argv) > 1 else "results"
    out_dir = sys.argv[2] if len(sys.argv) > 2 else os.path.join("manuscript", "tables")
    result_tables_dir = sys.argv[3] if len(sys.argv) > 3 else os.path.join(results, "tables")
    for folder, tables in ((out_dir, build_all(results)), (result_tables_dir, build_result_tables(results))):
        os.makedirs(folder, exist_ok=True)
        for name, (cols, rows) in tables.items():
            with open(os.path.join(folder, name), "w", newline="", encoding="utf-8") as fh:
                fh.write(as_text(cols, rows))
            print(f"{os.path.join(folder, name)}: {len(rows)} rows")


if __name__ == "__main__":
    main()
