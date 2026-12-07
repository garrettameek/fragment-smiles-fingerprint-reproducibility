"""Does MHFP6 retrieval on a published benchmark move with the RDKit release?

In the article: the benchmark check (Table 1).

Usage: python 05_benchmark_check.py PLATFORM_DIR OUT_JSON

    PLATFORM_DIR  clone of https://github.com/rdkit/benchmarking_platform at the commit pinned
                  in run_all.sh
    OUT_JSON      results/benchmark_check_<release>.json

Run under 2025.09.3 and 2025.09.4 (step 5 of run_all.sh). Twelve targets are drawn with a
fixed seed from the compound lists of the platform, four each from its DUD, MUV and ChEMBL
sets. For each target, N_QUERY_DRAWS seeded draws of N_QUERIES query actives are made. In each
draw the other actives and all decoys are ranked by their highest exact Jaccard coefficient
with a query, on the MHFP6 features of mhfp, and the ROC AUC and the enrichment factor at 1%
are computed. A compound that RDKit cannot parse is dropped and counted. The compound lists
are used as distributed.

OUT_JSON holds, for each target under "targets":

    n_actives, n_decoys          compounds used
    n_unparsed_dropped           compounds dropped
    n_stereo_annotated           compounds with "@" in their SMILES
    mean_auc                     mean ROC AUC over the draws
    mean_enrichment_factor_1pct  mean enrichment factor at 1% over the draws

This is a check with its own query draws, not a reproduction of the published benchmark.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import glob
import gzip
import json
import os
import random
import sys
import warnings

import numpy as np
import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

TARGET_SEED, DRAW_SEED = 88, 0
N_TARGETS_PER_SET = 4
N_QUERY_DRAWS, N_QUERIES = 50, 5


def read_compounds(path):
    """(compound ID, SMILES) of every compound in one list of the platform."""
    compounds = []
    for line in gzip.open(path, "rt"):
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split()
        compounds.append((fields[1], fields[-1]))
    return compounds


def choose_targets(platform_dir):
    """{target name: (path of its actives, path of its decoys)} for the twelve targets."""
    compounds_dir = os.path.join(platform_dir, "compounds")
    rng = random.Random(TARGET_SEED)
    targets = {}
    for data_set in ("DUD", "MUV", "ChEMBL"):
        actives_paths = sorted(glob.glob(os.path.join(compounds_dir, data_set, "*_actives.dat.gz")))
        for actives_path in rng.sample(actives_paths, N_TARGETS_PER_SET):
            name = os.path.basename(actives_path)[len("cmp_list_"):-len("_actives.dat.gz")]
            if data_set == "ChEMBL":      # the ChEMBL targets share one list of decoys
                decoys_path = os.path.join(compounds_dir, data_set, "cmp_list_ChEMBL_zinc_decoys.dat.gz")
            else:
                decoys_path = actives_path.replace("_actives", "_decoys")
            targets[name] = (actives_path, decoys_path)
    return targets


_features_of = {}


def mhfp_features(smiles):
    """The MHFP6 features of a SMILES, or None if RDKit cannot parse it. Kept for reuse."""
    if smiles not in _features_of:
        mol = Chem.MolFromSmiles(smiles)
        _features_of[smiles] = None if mol is None else frozenset(MHFPEncoder.shingling_from_mol(mol))
    return _features_of[smiles]


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def evaluate(active_features, decoy_features):
    """Mean ROC AUC and mean enrichment factor at 1% over the query draws of one target."""
    rng = random.Random(DRAW_SEED)
    aucs, enrichment_factors = [], []
    n_actives = len(active_features)
    for _ in range(N_QUERY_DRAWS):
        drawn = set(rng.sample(range(n_actives), N_QUERIES))
        queries = [active_features[i] for i in drawn]
        ranked_pool = ([(1, active_features[i]) for i in range(n_actives) if i not in drawn]
                       + [(0, features) for features in decoy_features])
        scores = np.array([max(jaccard(features, query) for query in queries) for _, features in ranked_pool])
        labels = np.array([label for label, _ in ranked_pool])
        ranked = labels[np.argsort(-scores, kind="stable")]
        n_ranked_actives, n_ranked_decoys = ranked.sum(), len(ranked) - ranked.sum()
        decoys_before = np.cumsum(1 - ranked) - (1 - ranked)
        aucs.append(1.0 - float((decoys_before * ranked).sum()) / (n_ranked_actives * n_ranked_decoys))
        n_top = max(1, int(round(0.01 * len(ranked))))
        enrichment_factors.append(float(ranked[:n_top].sum() / n_top) / (n_ranked_actives / len(ranked)))
    return round(float(np.mean(aucs)), 4), round(float(np.mean(enrichment_factors)), 2)


def main():
    platform_dir, out_path = sys.argv[1:3]
    out = {"rdkit": rdkit.__version__, "targets": {}}
    for name, (actives_path, decoys_path) in sorted(choose_targets(platform_dir).items()):
        listed_actives, listed_decoys = read_compounds(actives_path), read_compounds(decoys_path)
        actives = [smiles for _, smiles in listed_actives if mhfp_features(smiles) is not None]
        decoys = [smiles for _, smiles in listed_decoys if mhfp_features(smiles) is not None]
        mean_auc, mean_enrichment_factor = evaluate([mhfp_features(s) for s in actives],
                                                    [mhfp_features(s) for s in decoys])
        out["targets"][name] = {
            "n_actives": len(actives), "n_decoys": len(decoys),
            "n_unparsed_dropped": len(listed_actives) + len(listed_decoys) - len(actives) - len(decoys),
            "n_stereo_annotated": sum("@" in smiles for smiles in actives + decoys),
            "mean_auc": mean_auc, "mean_enrichment_factor_1pct": mean_enrichment_factor}
        print(name, out["targets"][name], flush=True)
    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
