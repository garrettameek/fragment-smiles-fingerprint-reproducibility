"""Models trained on fingerprints from one RDKit release and applied to another.

In the article: the model test (Table 1, Figure 2, Tables S8 to S10), and its earlier form with
random splits (Tables S11 and S12).

Usage: python 08_model_drift.py OLD_DIR NEW_DIR OUT_JSON [--random-splits] [--trees N] [FINGERPRINT ...]

    OLD_DIR      build/drift/<old release>/ (from 08_featurize_for_drift_analysis.py)
    NEW_DIR      build/drift/<new release>/
    FINGERPRINT  optional: restrict the run to these fingerprints (mhfp6, mapc, map4,
                 morgan_chiral). "morgan_chiral" alone is used for the releases on
                 either side of the change in the control (2024.09.2 and 2024.09.3).
    --random-splits  optional: the earlier design of the test, kept for comparison (see below)
    --trees N        optional: N trees in the random forest in place of N_TREES. Used only to
                     test whether the results depend on the number of trees
                     (step 8 of run_all.sh, 08_tree_sensitivity.py). The result file
                     then also holds the key n_trees

For each target, the compounds are divided into five folds (five-fold cross-validation with
scaffold-grouped folds). The folds are grouped by scaffold and stratified by activity class:
every compound with a given Bemis-Murcko scaffold is in one fold, so stereoisomers and close
analogs of a held-out compound are not among the training compounds, and each fold has about
the target's share of actives (StratifiedGroupKFold of scikit-learn, shuffled with
FOLD_SEED). No scaffold is divided between the training and the held-out compounds. The
folds differ from the scaffold split of MoleculeNet, which is a single partition with the
largest scaffolds in the training set: here every compound is held out once. The scaffolds
are those stored under the old release, so both releases use the same folds. Each fold is
held out once.

With --random-splits the folds are instead five random 80/20 splits, stratified by activity
class (StratifiedShuffleSplit, seeds 0 to 4; repeated random holdout, not cross-validation).
Each of these "folds" holds out a fresh random fifth of the compounds, so held-out sets
overlap between folds, and a stereoisomer or close analog of a held-out compound can be among
the training compounds. The result file has the same keys in both designs, and "split_design"
names the one used: "scaffold_grouped_folds" or "random_splits".

For each fingerprint and model, the model is trained on the training compounds of a fold
encoded with the old release and scores the held-out compounds three ways:

    same      held-out compounds encoded with the old release
    across    held-out compounds encoded with the new release
    rebuilt   model retrained on the new release, held-out compounds on the new release

"Encoded with a release" means that the fingerprint code was run under that RDKit release
(08_featurize_for_drift_analysis.py). The hashing and the folding of the features that
follow are the same for every release.

Models:

    random_forest      200 trees on the features folded to 2048 bits, as mhfp folds
                       SECFP (feature value modulo 2048). The other settings are the
                       defaults of scikit-learn, and no setting is tuned: the test asks what
                       a release change does to a model as commonly built
    nearest_neighbors  mean activity label of the five training compounds with the highest
                       exact Jaccard similarity on the unfolded feature sets, weighted by
                       similarity

Groups of held-out compounds: all, stereo_annotated, other.

Two paired differences are taken within a fold, on the same model seed and the same
held-out compounds:

    loss               same - across
    rebuilt_shortfall  same - rebuilt

ROC AUC depends only on the order of the scores, so it does not move when the scores of a
whole group move together. Two further measures compare the scores themselves, for the arms
"across" and "rebuilt", each against "same" and compound by compound:

    pct_class_changed  percent of the held-out compounds whose predicted class differs. A
                       compound is predicted active when its score is above CLASS_CUTOFF
    mean_score_change  mean of the score in the arm minus the score in "same"

These two need no activity label.

Keys written:

    old_release, new_release, split_design, n_folds, fold_seed (null for random splits),
    n_bootstrap_resamples, bootstrap_seed
    n_trees                     only with --trees: the number of trees of the random forest
    n_canonical_smiles_differ   compounds whose canonical SMILES differs between the releases
    targets / <target>:
        n, n_active, n_stereo_annotated, n_scaffolds
        held_out_per_fold / <group>         n and n_active: the held-out compounds of the
                                            group in each fold, and the actives among them
        fingerprints / <fingerprint>:
            pct_feature_set_changed / <group>   compounds whose feature set differs
            median_J_across / <group>           median, over the compounds, of the Jaccard
                                                coefficient of a compound's stored features
                                                under the old and under the new release (on
                                                the 32-bit hashes that
                                                08_featurize_for_drift_analysis.py writes)
            auc / <model> / <arm> / <group>     ROC AUC, mean over the folds
            auc_per_fold                        the same, one value per fold
            paired / <model> / <difference> / <group>:
                folds, mean, sd, min, max       the difference over the folds (sd: the sample
                                                standard deviation, n - 1 in the denominator)
                bootstrap_interval_95           see below
            prediction_change / <model> / <arm> / <group>     arm: across or rebuilt
                pct_class_changed, mean_score_change    each with folds, mean, sd, min, max
                                                        and bootstrap_interval_95, as "paired"
                pct_predicted_active_same       percent predicted active in "same", and
                pct_predicted_active            in the arm: mean over the folds
    mean_over_targets / <fingerprint> / <model> / <group>:
        n_targets, same, across, rebuilt, paired / <difference>,
        prediction_change / <arm> / pct_class_changed and mean_score_change
    loss_against_J_across / <fingerprint> / <model>:
        n_targets, spearman   rank correlation, over the targets, of the mean loss on
                              stereo-annotated compounds with their median_J_across

With scaffold-grouped folds each compound is held out once, but any two folds share three
quarters of their training compounds. With random splits the held-out sets overlap as well.
In both designs the five values are not independent: "sd" is a spread over the folds and
not a standard error.

"bootstrap_interval_95" is a paired bootstrap over the held-out compounds, for the models as
built: in every fold the held-out compounds are resampled N_BOOTSTRAP times, actives and
inactives separately, and both AUCs of a difference are computed on the same resample. The
resample differences are averaged over the folds (and, in "mean_over_targets", over the
targets), and the interval is their 2.5th and 97.5th percentiles (a percentile bootstrap
interval). These two percentiles give a 95% interval with equal tails: 5% of the resample
differences lie outside it, 2.5% below the lower bound and 2.5% above the upper bound. The
level of 95% is the convention, and the interval is two-sided although the loss has an
expected sign, which is the more cautious choice. The resamples depend only
on BOOTSTRAP_SEED, the fold and the group of compounds, so they are the same for every
fingerprint and model. The interval covers the sampling of held-out compounds and not the
choice of training compounds. The intervals of "prediction_change" use the same resamples.

Pinned: Python 3.11, NumPy 1.26.4, SciPy 1.13.1, scikit-learn 1.5.2. RDKit is not used.
"""
import glob
import gzip
import json
import os
import sys

import numpy as np
import scipy.sparse as sp
from scipy.stats import rankdata, spearmanr
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedShuffleSplit

FINGERPRINTS = ("mhfp6", "mapc", "map4", "morgan_chiral")
N_BITS, N_TREES, N_NEIGHBORS, N_FOLDS = 2048, 200, 5, 5
FOLD_SEED = 0
HELD_OUT_FRACTION_OF_RANDOM_SPLITS = 0.2
N_BOOTSTRAP, BOOTSTRAP_SEED = 2000, 20261124
MODELS = ("random_forest", "nearest_neighbors")
ARMS = ("same", "across", "rebuilt")
GROUPS = ("all", "stereo_annotated", "other")
DIFFERENCES = {"loss": ("same", "across"), "rebuilt_shortfall": ("same", "rebuilt")}
CLASS_CUTOFF = 0.5                    # a compound is predicted active when its score is above this
CHANGED_ARMS = ("across", "rebuilt")  # each compared with "same" in "prediction_change"
CHANGE_MEASURES = ("pct_class_changed", "mean_score_change")


def fold_to_bits(feature_sets):
    """One row of N_BITS bits per compound: bit (feature modulo N_BITS) is on."""
    bits = np.zeros((len(feature_sets), N_BITS), dtype=np.uint8)
    for row, features in enumerate(feature_sets):
        if features:
            bits[row, np.asarray(features, dtype=np.int64) % N_BITS] = 1
    return bits


def membership_matrix(feature_sets, column_of):
    """Sparse 0/1 matrix, one row per compound and one column per feature in column_of."""
    rows, columns = [], []
    for row, features in enumerate(feature_sets):
        for feature in features:
            column = column_of.get(feature)
            if column is not None:
                rows.append(row)
                columns.append(column)
    return sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, columns)),
                         shape=(len(feature_sets), len(column_of)))


def nearest_neighbor_scores(train_sets, train_active, test_sets):
    """For each test compound, the similarity-weighted mean label of its N_NEIGHBORS nearest
    training compounds by exact Jaccard similarity."""
    column_of = {}
    for features in train_sets:
        for feature in features:
            column_of.setdefault(feature, len(column_of))
    train = membership_matrix(train_sets, column_of)
    test = membership_matrix(test_sets, column_of)
    n_shared = (test @ train.T).toarray()
    n_train = np.array([len(features) for features in train_sets], dtype=np.float32)
    n_test = np.array([len(features) for features in test_sets], dtype=np.float32)
    jaccard = n_shared / np.maximum(n_test[:, None] + n_train[None, :] - n_shared, 1.0)
    nearest = np.argpartition(-jaccard, N_NEIGHBORS - 1, axis=1)[:, :N_NEIGHBORS]
    weights = np.take_along_axis(jaccard, nearest, axis=1)
    return (weights * train_active[nearest]).sum(1) / np.maximum(weights.sum(1), 1e-9)


def roc_auc(active, scores, in_group):
    """ROC AUC over the compounds in the group; None if the group lacks actives or inactives."""
    active, scores = active[in_group], scores[in_group]
    if len(active) == 0 or active.min() == active.max():
        return None
    return float(roc_auc_score(active, scores))


def rounded_mean(values):
    values = [value for value in values if value is not None]
    return round(float(np.mean(values)), 4) if values else None


def bootstrap_resamples(active, in_group, rng):
    """N_BOOTSTRAP resamples of the compounds in the group: (actives, inactives), one resample
    per row.

    Actives and inactives are drawn separately, so every resample has both classes.
    None if the group lacks one of them.
    """
    members = np.flatnonzero(in_group)
    actives, inactives = members[active[members] == 1], members[active[members] != 1]
    if len(actives) == 0 or len(inactives) == 0:
        return None
    return (actives[rng.integers(0, len(actives), (N_BOOTSTRAP, len(actives)))],
            inactives[rng.integers(0, len(inactives), (N_BOOTSTRAP, len(inactives)))])


def roc_auc_of_resamples(scores, actives, inactives):
    """ROC AUC of each resample, from the rank sum of the actives (ties get the mean rank)."""
    ranks = rankdata(np.concatenate([scores[actives], scores[inactives]], axis=1), axis=1)
    n_actives, n_inactives = actives.shape[1], inactives.shape[1]
    return (ranks[:, :n_actives].sum(1) - n_actives * (n_actives + 1) / 2) / (n_actives * n_inactives)


def prediction_change(same, other, in_group, drawn):
    """How the scores of the compounds in the group differ between the arm "same" and another arm.

    Returns (values, resamples): the CHANGE_MEASURES and the percent predicted active in each
    arm, and the CHANGE_MEASURES on each bootstrap resample in drawn (None without resamples).
    (None, None) if the group is empty.
    """
    members = np.flatnonzero(in_group)
    if len(members) == 0:
        return None, None
    active_same, active_other = same > CLASS_CUTOFF, other > CLASS_CUTOFF
    class_changed = 100.0 * (active_same != active_other)
    score_change = other - same
    values = {"pct_class_changed": float(class_changed[members].mean()),
              "mean_score_change": float(score_change[members].mean()),
              "pct_predicted_active_same": float(100.0 * active_same[members].mean()),
              "pct_predicted_active": float(100.0 * active_other[members].mean())}
    if drawn is None:
        return values, None
    resample = np.concatenate(drawn, axis=1)
    return values, {"pct_class_changed": class_changed[resample].mean(1),
                    "mean_score_change": score_change[resample].mean(1)}


def summarize_difference(per_fold, resample_differences):
    """Summary of one paired difference: one value per fold, and one per bootstrap resample."""
    if any(value is None for value in per_fold) or len(per_fold) == 0:
        return None
    values = np.array(per_fold, dtype=float)
    summary = {"folds": [round(float(value), 4) + 0.0 for value in values],
               "mean": round(float(values.mean()), 4) + 0.0,
               "sd": round(float(values.std(ddof=1)), 4) if len(values) > 1 else None,
               "min": round(float(values.min()), 4) + 0.0, "max": round(float(values.max()), 4) + 0.0}
    summary["bootstrap_interval_95"] = (
        None if resample_differences is None else
        [round(float(bound), 4) + 0.0 for bound in np.percentile(resample_differences, [2.5, 97.5])])
    return summary


def mean_over_targets(targets, fingerprints, resample_differences):
    """Mean over the targets of each AUC and of each paired difference.

    resample_differences holds the bootstrap differences of every target, from main().
    """
    summary = {}
    for fp in fingerprints:
        summary[fp] = {}
        for model in MODELS:
            summary[fp][model] = {}
            for group in GROUPS:
                names = [name for name, target in targets.items()
                         if target["fingerprints"][fp]["auc"][model]["same"][group] is not None]
                aucs = [targets[name]["fingerprints"][fp]["auc"][model] for name in names]
                cell = {"n_targets": len(names)}
                for arm in ARMS:
                    cell[arm] = rounded_mean([auc[arm][group] for auc in aucs])
                cell["paired"] = {}
                for difference in DIFFERENCES:
                    per_target = [targets[name]["fingerprints"][fp]["paired"][model][difference][group]
                                  for name in names]
                    if not per_target or any(one is None for one in per_target):
                        cell["paired"][difference] = None
                        continue
                    per_fold = np.mean([one["folds_unrounded"] for one in per_target], axis=0)
                    resampled = [resample_differences.get((name, fp, model, difference, group))
                                 for name in names]
                    resampled = None if any(one is None for one in resampled) else np.mean(resampled, axis=0)
                    cell["paired"][difference] = summarize_difference(list(per_fold), resampled)
                cell["prediction_change"] = {}
                for arm in CHANGED_ARMS:
                    cell["prediction_change"][arm] = {}
                    for measure in CHANGE_MEASURES:
                        per_target = [targets[name]["fingerprints"][fp]["prediction_change"][model][arm][group]
                                      for name in names]
                        if not per_target or any(one is None or one[measure] is None for one in per_target):
                            cell["prediction_change"][arm][measure] = None
                            continue
                        per_fold = np.mean([one[measure]["folds_unrounded"] for one in per_target], axis=0)
                        resampled = [resample_differences.get((name, fp, model, (arm, measure), group))
                                     for name in names]
                        resampled = None if any(one is None for one in resampled) else np.mean(resampled, axis=0)
                        cell["prediction_change"][arm][measure] = summarize_difference(list(per_fold), resampled)
                summary[fp][model][group] = cell
    return summary


def median_jaccard(old_sets, new_sets, in_group):
    """Median Jaccard coefficient of the old and new feature set, over the compounds of a group."""
    values = []
    for old_set, new_set, wanted in zip(old_sets, new_sets, in_group):
        if wanted:
            old_set, new_set = set(old_set), set(new_set)
            union = len(old_set | new_set)
            values.append(len(old_set & new_set) / union if union else 1.0)
    return round(float(np.median(values)), 4) if values else None


def loss_against_j_across(targets, fingerprints):
    """Rank correlation over the targets of the loss on stereo-annotated compounds with median_J_across."""
    summary = {}
    for fp in fingerprints:
        summary[fp] = {}
        for model in MODELS:
            pairs = []
            for target in targets.values():
                loss = target["fingerprints"][fp]["paired"][model]["loss"]["stereo_annotated"]
                median_j = target["fingerprints"][fp]["median_J_across"]["stereo_annotated"]
                if loss is not None and median_j is not None:
                    pairs.append((loss["mean"], median_j))
            constant = len(pairs) < 3 or len({j for _, j in pairs}) < 2 or len({loss for loss, _ in pairs}) < 2
            summary[fp][model] = {
                "n_targets": len(pairs),
                "spearman": None if constant else round(float(spearmanr(*zip(*pairs))[0]), 3)}
    return summary


def without_unrounded(result):
    """A copy without the unrounded per-fold values, which only mean_over_targets() needs."""
    if isinstance(result, dict):
        return {key: without_unrounded(value) for key, value in result.items() if key != "folds_unrounded"}
    return result


def fitted_forest(bits, active, seed, n_trees=N_TREES):
    """A random forest of n_trees trees that predicts on one thread.

    The trees are trained in parallel, and each has its own seed, so the forest does not depend
    on the number of threads. Prediction does: with several threads scikit-learn adds the
    probabilities of the trees in the order in which the threads finish, and the last bit of
    the sum varies between runs. On one thread the trees are added in a fixed order.
    """
    forest = RandomForestClassifier(n_trees, n_jobs=-1, random_state=seed).fit(bits, active)
    forest.set_params(n_jobs=1)
    return forest


def scores_of_fold(old_sets, new_sets, old_bits, new_bits, active, train, held_out, seed, n_trees=N_TREES):
    """Scores of the held-out compounds: scores[model][arm]."""
    forest_old = fitted_forest(old_bits[train], active[train], seed, n_trees)
    forest_new = fitted_forest(new_bits[train], active[train], seed, n_trees)
    train_old, train_new = [old_sets[i] for i in train], [new_sets[i] for i in train]
    held_out_old, held_out_new = [old_sets[i] for i in held_out], [new_sets[i] for i in held_out]
    return {
        "random_forest": {"same": forest_old.predict_proba(old_bits[held_out])[:, 1],
                          "across": forest_old.predict_proba(new_bits[held_out])[:, 1],
                          "rebuilt": forest_new.predict_proba(new_bits[held_out])[:, 1]},
        "nearest_neighbors": {"same": nearest_neighbor_scores(train_old, active[train], held_out_old),
                              "across": nearest_neighbor_scores(train_old, active[train], held_out_new),
                              "rebuilt": nearest_neighbor_scores(train_new, active[train], held_out_new)}}


def pct(flags):
    return round(100 * float(flags.mean()), 1) if len(flags) else None


def chembl_number(path):
    return int(os.path.basename(path)[len("CHEMBL"):-len(".json.gz")])


def main():
    old_dir, new_dir, out_path = sys.argv[1:4]
    options = sys.argv[4:]
    random_splits = "--random-splits" in options
    n_trees = N_TREES
    if "--trees" in options:
        at = options.index("--trees")
        n_trees = int(options[at + 1])
        assert n_trees > 0, n_trees
        del options[at:at + 2]
    fingerprints = tuple(arg for arg in options if arg != "--random-splits") or FINGERPRINTS
    assert set(fingerprints) <= set(FINGERPRINTS), fingerprints
    result = {"old_release": None, "new_release": None,
              "split_design": "random_splits" if random_splits else "scaffold_grouped_folds",
              "n_folds": N_FOLDS, "fold_seed": None if random_splits else FOLD_SEED,
              "n_bootstrap_resamples": N_BOOTSTRAP, "bootstrap_seed": BOOTSTRAP_SEED,
              "n_canonical_smiles_differ": 0, "targets": {}}
    if "--trees" in sys.argv[4:]:
        result["n_trees"] = n_trees
    resample_differences = {}
    for path in sorted(glob.glob(os.path.join(old_dir, "*.json.gz")), key=chembl_number):
        old = json.load(gzip.open(path, "rt"))
        new = json.load(gzip.open(os.path.join(new_dir, os.path.basename(path)), "rt"))
        target_name = old["target"]
        result["old_release"], result["new_release"] = old["rdkit"], new["rdkit"]
        assert old["ids"] == new["ids"]
        result["n_canonical_smiles_differ"] += sum(
            a != b for a, b in zip(old["canonical_smiles"], new["canonical_smiles"]))
        active = np.array(old["active"])
        stereo_annotated = np.array(old["stereo_annotated"], bool)
        target = {"n": len(active), "n_active": int(active.sum()),
                  "n_stereo_annotated": int(stereo_annotated.sum()), "fingerprints": {}}
        scaffolds = np.array(old["scaffold"])
        if random_splits:
            folds = [next(StratifiedShuffleSplit(1, test_size=HELD_OUT_FRACTION_OF_RANDOM_SPLITS, random_state=seed)
                          .split(active, active)) for seed in range(N_FOLDS)]
        else:
            folds = list(StratifiedGroupKFold(n_splits=N_FOLDS, shuffle=True, random_state=FOLD_SEED)
                         .split(np.zeros(len(active)), active, groups=scaffolds))
        in_group_of_all = {"all": np.ones(len(active), bool), "stereo_annotated": stereo_annotated,
                           "other": ~stereo_annotated}
        target["n_scaffolds"] = len(set(old["scaffold"]))
        target["held_out_per_fold"] = {
            group: {"n": [int(members[held_out].sum()) for _, held_out in folds],
                    "n_active": [int((members[held_out] & (active[held_out] == 1)).sum()) for _, held_out in folds]}
            for group, members in in_group_of_all.items()}
        for fp in fingerprints:
            old_sets, new_sets = old[fp], new[fp]
            changed = np.array([a != b for a, b in zip(old_sets, new_sets)])
            old_bits, new_bits = fold_to_bits(old_sets), fold_to_bits(new_sets)
            auc_per_fold = {model: {arm: {group: [] for group in GROUPS} for arm in ARMS} for model in MODELS}
            resampled = {model: {difference: {group: [] for group in GROUPS} for difference in DIFFERENCES}
                         for model in MODELS}
            change_per_fold = {model: {arm: {group: [] for group in GROUPS} for arm in CHANGED_ARMS}
                               for model in MODELS}
            change_resampled = {model: {arm: {group: [] for group in GROUPS} for arm in CHANGED_ARMS}
                                for model in MODELS}
            for seed, (train, held_out) in enumerate(folds):
                in_group = {"all": np.ones(len(held_out), bool),
                            "stereo_annotated": stereo_annotated[held_out],
                            "other": ~stereo_annotated[held_out]}
                scores = scores_of_fold(old_sets, new_sets, old_bits, new_bits, active, train, held_out, seed, n_trees)
                for model in MODELS:
                    for arm in ARMS:
                        for group in GROUPS:
                            auc_per_fold[model][arm][group].append(
                                roc_auc(active[held_out], scores[model][arm], in_group[group]))
                # Paired bootstrap over the held-out compounds. The generator is seeded by the
                # fold alone and the groups are drawn in a fixed order, so every fingerprint and
                # model sees the same resamples.
                rng = np.random.default_rng([BOOTSTRAP_SEED, seed])
                for group in GROUPS:
                    drawn = bootstrap_resamples(active[held_out], in_group[group], rng)
                    for model in MODELS:
                        same = np.asarray(scores[model]["same"], dtype=float)
                        for arm in CHANGED_ARMS:
                            values, resamples = prediction_change(
                                same, np.asarray(scores[model][arm], dtype=float), in_group[group], drawn)
                            change_per_fold[model][arm][group].append(values)
                            if resamples is not None:
                                change_resampled[model][arm][group].append(resamples)
                    if drawn is None:
                        continue
                    for model in MODELS:
                        auc = {arm: roc_auc_of_resamples(np.asarray(scores[model][arm], dtype=float), *drawn)
                               for arm in ARMS}
                        for difference, (first, second) in DIFFERENCES.items():
                            resampled[model][difference][group].append(auc[first] - auc[second])
            paired = {model: {difference: {} for difference in DIFFERENCES} for model in MODELS}
            for model in MODELS:
                for difference, (first, second) in DIFFERENCES.items():
                    for group in GROUPS:
                        per_fold = [None if a is None or b is None else a - b
                                     for a, b in zip(auc_per_fold[model][first][group],
                                                     auc_per_fold[model][second][group])]
                        over_folds = (np.mean(resampled[model][difference][group], axis=0)
                                       if len(resampled[model][difference][group]) == N_FOLDS else None)
                        summary = summarize_difference(per_fold, over_folds)
                        if summary is not None:
                            summary["folds_unrounded"] = [float(value) for value in per_fold]
                            if over_folds is not None:
                                resample_differences[(target_name, fp, model, difference, group)] = over_folds
                        paired[model][difference][group] = summary
            changes = {model: {arm: {} for arm in CHANGED_ARMS} for model in MODELS}
            for model in MODELS:
                for arm in CHANGED_ARMS:
                    for group in GROUPS:
                        per_fold = change_per_fold[model][arm][group]
                        if any(values is None for values in per_fold):
                            changes[model][arm][group] = None
                            continue
                        cell = {}
                        for measure in CHANGE_MEASURES:
                            from_resamples = change_resampled[model][arm][group]
                            over_folds = (np.mean([one[measure] for one in from_resamples], axis=0)
                                          if len(from_resamples) == N_FOLDS else None)
                            cell[measure] = summarize_difference([values[measure] for values in per_fold], over_folds)
                            cell[measure]["folds_unrounded"] = [values[measure] for values in per_fold]
                            if over_folds is not None:
                                resample_differences[(target_name, fp, model, (arm, measure), group)] = over_folds
                        for key in ("pct_predicted_active_same", "pct_predicted_active"):
                            cell[key] = rounded_mean([values[key] for values in per_fold])
                        changes[model][arm][group] = cell
            target["fingerprints"][fp] = {
                "pct_feature_set_changed": {"all": pct(changed), "stereo_annotated": pct(changed[stereo_annotated]),
                                            "other": pct(changed[~stereo_annotated])},
                "median_J_across": {
                    "all": median_jaccard(old_sets, new_sets, np.ones(len(active), bool)),
                    "stereo_annotated": median_jaccard(old_sets, new_sets, stereo_annotated),
                    "other": median_jaccard(old_sets, new_sets, ~stereo_annotated)},
                "auc": {model: {arm: {group: rounded_mean(values) for group, values in by_group.items()}
                                for arm, by_group in by_arm.items()} for model, by_arm in auc_per_fold.items()},
                "auc_per_fold": {model: {arm: {group: [None if value is None else round(value, 4) for value in values]
                                                for group, values in by_group.items()}
                                          for arm, by_group in by_arm.items()}
                                  for model, by_arm in auc_per_fold.items()},
                "paired": paired,
                "prediction_change": changes}
            print(target_name, fp, json.dumps(target["fingerprints"][fp]["auc"]), flush=True)
        result["targets"][target_name] = target
        result["mean_over_targets"] = mean_over_targets(result["targets"], fingerprints, resample_differences)
        result["loss_against_J_across"] = loss_against_j_across(result["targets"], fingerprints)
        json.dump(without_unrounded(result), open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
