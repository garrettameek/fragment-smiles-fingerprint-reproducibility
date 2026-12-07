"""Does the model test depend on the number of trees of the random forest?

In the article: the sentence on the number of trees in Additional file 1 (Models).

Usage: python 08_tree_sensitivity.py MAIN_JSON OUT_JSON TREES_JSON [TREES_JSON ...]

    MAIN_JSON   results/model_drift_2025.09.3_to_2025.09.4.json, the model test as reported
                (N_TREES trees, read from 08_model_drift.py)
    TREES_JSON  the same test rerun with another number of trees
                (08_model_drift.py ... --trees N), which holds the key n_trees
    OUT_JSON    results/model_drift_trees_summary.json

The runs differ only in the number of trees: the folds, the seed of each forest, the held-out
compounds and the bootstrap resamples are the same. Only the random forest is compared, on the
stereo-annotated held-out compounds, for every fingerprint that all runs hold. The
nearest-neighbor predictor has no trees, so its values must be identical in every run, and the
script stops if they are not.

Keys written:

    old_release, new_release, split_design, n_trees_reported, n_trees_compared
    fingerprints / <fingerprint>:
        mean_over_targets / <difference> / <number of trees>:
            mean, bootstrap_interval_95     the difference (loss or rebuilt_shortfall, as in
                                            08_model_drift.py), mean over the targets
        by_target / <target> / <difference> / <number of trees>     mean over the folds
        max_abs_change_by_target / <difference> / <number of trees>
            largest absolute change of a target's mean difference against the reported run
        max_abs_change_of_mean / <difference>
            largest absolute change of the mean over the targets against the reported run

Pinned: Python 3.11. Standard library only.
"""
import importlib.util
import json
import os
import sys

MODEL, GROUP = "random_forest", "stereo_annotated"
DIFFERENCES = ("loss", "rebuilt_shortfall")
SAME_IN_EVERY_RUN = ("split_design", "n_folds", "fold_seed", "n_bootstrap_resamples", "bootstrap_seed",
                     "old_release", "new_release")


def reported_number_of_trees():
    """N_TREES of 08_model_drift.py, read from the script without running it."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "08_model_drift.py")
    for line in open(path, encoding="utf-8"):
        if line.startswith("N_BITS, N_TREES, N_NEIGHBORS, N_FOLDS = "):
            return int(line.split("=")[1].split(",")[1])
    raise LookupError(f"N_TREES not found in {path}")


def main():
    main_path, out_path, other_paths = sys.argv[1], sys.argv[2], sys.argv[3:]
    assert other_paths, "give at least one result file of a run with --trees"
    reported = reported_number_of_trees()
    main_run = json.load(open(main_path))
    assert "n_trees" not in main_run or main_run["n_trees"] == reported, main_path
    runs = {reported: main_run}
    for path in other_paths:
        run = json.load(open(path))
        assert "n_trees" in run, f"{path} holds no n_trees: it is not a run with --trees"
        assert run["n_trees"] not in runs, f"{path}: {run['n_trees']} trees are given twice"
        for key in SAME_IN_EVERY_RUN:
            assert run[key] == main_run[key], f"{path}: {key} differs from {main_path}"
        assert set(run["targets"]) == set(main_run["targets"]), f"{path}: other targets than {main_path}"
        runs[run["n_trees"]] = run
    order = sorted(runs)
    compared = [n for n in order if n != reported]
    fingerprints = [fp for fp in main_run["mean_over_targets"]
                    if all(fp in run["mean_over_targets"] for run in runs.values())]
    assert fingerprints, "the runs share no fingerprint"

    summary = {"old_release": main_run["old_release"], "new_release": main_run["new_release"],
               "split_design": main_run["split_design"], "n_trees_reported": reported,
               "n_trees_compared": compared, "fingerprints": {}}
    for fp in fingerprints:
        # the predictor without trees must not move
        for n in compared:
            for target, values in runs[n]["targets"].items():
                assert (values["fingerprints"][fp]["auc"]["nearest_neighbors"]
                        == main_run["targets"][target]["fingerprints"][fp]["auc"]["nearest_neighbors"]), \
                    f"{fp}, {target}: the nearest-neighbor predictor differs with {n} trees"
        over_targets = {difference: {} for difference in DIFFERENCES}
        by_target = {target: {difference: {} for difference in DIFFERENCES} for target in main_run["targets"]}
        for n in order:
            for difference in DIFFERENCES:
                cell = runs[n]["mean_over_targets"][fp][MODEL][GROUP]["paired"][difference]
                over_targets[difference][str(n)] = {"mean": cell["mean"],
                                                    "bootstrap_interval_95": cell["bootstrap_interval_95"]}
                for target in by_target:
                    paired = runs[n]["targets"][target]["fingerprints"][fp]["paired"][MODEL][difference][GROUP]
                    by_target[target][difference][str(n)] = paired["mean"]
        max_by_target = {
            difference: {str(n): round(max(abs(values[difference][str(n)] - values[difference][str(reported)])
                                           for values in by_target.values()), 4) for n in compared}
            for difference in DIFFERENCES}
        max_of_mean = {
            difference: round(max(abs(over_targets[difference][str(n)]["mean"]
                                      - over_targets[difference][str(reported)]["mean"]) for n in compared), 4)
            for difference in DIFFERENCES}
        summary["fingerprints"][fp] = {"mean_over_targets": over_targets, "by_target": by_target,
                                       "max_abs_change_by_target": max_by_target,
                                       "max_abs_change_of_mean": max_of_mean}
        for difference in DIFFERENCES:
            print(fp, difference, json.dumps(over_targets[difference]), flush=True)
    json.dump(summary, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
