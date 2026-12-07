"""Search a fingerprint library stored under one RDKit release with queries encoded under another.

In the article: the library test (Table 1, Table 4).

Usage: python 04_stored_library.py LIBRARY_GZ CONTROL_QUERIES_GZ LATER_QUERIES_GZ VARIANT OUT_JSON

    LIBRARY_GZ          the whole library, encoded under the earlier release (04_featurize_library_mhfp.py)
    CONTROL_QUERIES_GZ  the queries, encoded under the same release as the library
    LATER_QUERIES_GZ    the same queries, encoded under the later release
    VARIANT             which features to use: as_given or canonical

Every query is also an entry of the library, its "own entry". Two searches are made, each with
the control queries and with the later queries:

    exact  Jaccard coefficient J of the feature sets. For each query: J with its own entry, the
           rank of that entry (ties count in its favor), and its ten nearest entries.
    lsh    MinHash signatures of mhfp (N_PERMUTATIONS, SEED) in mhfp's LSH forest
           (N_PREFIX_TREES). For each query, the N_NEIGHBORS entries that the forest returns
           with the candidate factor LSH_CANDIDATE_FACTOR.

OUT_JSON gives, for all queries ("all") and for the "stereo_annotated" and "other" ones:

    n                                        number of queries
    exact / median_J_with_own_entry          later queries
    exact / pct_J_with_own_entry_is_1        later queries with the feature set of their entry
    exact / pct_own_entry_first              later queries whose own entry ranks first
    exact / top10_mean_overlap_with_control  mean fraction of the ten nearest entries of a later
                                             query that its control query also has
    exact / top10_pct_identical_to_control   later queries with all ten in common
    lsh / pct_own_entry_returned             later queries whose own entry the forest returns
    exact / control_pct_own_entry_first      the same quantities for the control queries
    lsh / control_pct_own_entry_returned
    lsh / control_pct_own_entry_first

Pinned: Python 3.11, NumPy 1.26.4, SciPy 1.13.1, mhfp 1.9.6. RDKit is imported by mhfp but
is not used for any calculation here.
"""
import gzip
import json
import sys

import numpy as np
import scipy.sparse as sp
from mhfp.encoder import MHFPEncoder
from mhfp.lsh_forest import LSHForestHelper

N_PERMUTATIONS, SEED = 2048, 42
N_PREFIX_TREES = 64
N_NEIGHBORS, LSH_CANDIDATE_FACTOR = 10, 10


def load(path, variant):
    encoded = json.load(gzip.open(path, "rt"))
    return encoded["ids"], np.array(encoded["stereo_annotated"], bool), encoded[variant], encoded["rdkit"]


def main():
    library_path, control_path, later_path, variant, out_path = sys.argv[1:6]
    library_ids, _, library_features, library_release = load(library_path, variant)
    query_ids, query_is_stereo, control_features, control_release = load(control_path, variant)
    later_ids, _, later_features, later_release = load(later_path, variant)
    assert query_ids == later_ids and control_release == library_release
    position = {chembl_id: i for i, chembl_id in enumerate(library_ids)}
    own_entry = np.array([position[chembl_id] for chembl_id in query_ids])

    # one sparse row per compound, one column per feature string
    column_of = {}

    def sparse_rows(feature_sets):
        rows, columns = [], []
        for row, features in enumerate(feature_sets):
            for feature in features:
                rows.append(row)
                columns.append(column_of.setdefault(feature, len(column_of)))
        return rows, columns, len(feature_sets)

    parts = [sparse_rows(library_features), sparse_rows(control_features), sparse_rows(later_features)]
    library, control, later = [
        sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, columns)), shape=(n, len(column_of)))
        for rows, columns, n in parts]
    library_sizes = np.asarray(library.sum(1)).ravel()

    def exact_search(queries):
        """For each query: J with its own entry, the rank of that entry, its nearest entries."""
        shared = (queries @ library.T).toarray()
        jaccard = shared / (np.asarray(queries.sum(1)) + library_sizes[None, :] - shared)
        j_with_own_entry = jaccard[np.arange(len(own_entry)), own_entry]
        rank_of_own_entry = (jaccard > j_with_own_entry[:, None]).sum(1) + 1
        nearest = np.argsort(-jaccard, axis=1, kind="stable")[:, :N_NEIGHBORS]
        return j_with_own_entry, rank_of_own_entry, nearest

    _, control_rank, control_nearest = exact_search(control)
    later_j, later_rank, later_nearest = exact_search(later)
    overlap = np.array([len(set(a) & set(b)) / N_NEIGHBORS for a, b in zip(control_nearest, later_nearest)])

    encoder = MHFPEncoder(N_PERMUTATIONS, SEED)

    def signature(features):
        return encoder.from_molecular_shingling([f.encode() for f in features])

    forest = LSHForestHelper(dims=N_PERMUTATIONS, n_prefix_trees=N_PREFIX_TREES)
    library_signatures = [signature(features) for features in library_features]
    for entry, entry_signature in enumerate(library_signatures):
        forest.add(entry, entry_signature)
    forest.index()

    def lsh_search(feature_sets):
        """For each query: whether the forest returns its own entry, and whether it comes first."""
        returned, first = [], []
        for query, features in enumerate(feature_sets):
            hits = list(forest.query(signature(features), N_NEIGHBORS, library_signatures,
                                     kc=LSH_CANDIDATE_FACTOR))
            returned.append(own_entry[query] in hits)
            first.append(len(hits) > 0 and hits[0] == own_entry[query])
        return np.array(returned), np.array(first)

    control_returned, control_first = lsh_search(control_features)
    later_returned, _ = lsh_search(later_features)

    def summary(group):
        def pct(flags):
            return round(100 * float(np.mean(flags[group])), 1)
        return {
            "n": int(group.sum()),
            "exact": {
                "control_pct_own_entry_first": pct(control_rank == 1),
                "median_J_with_own_entry": round(float(np.median(later_j[group])), 3),
                "pct_J_with_own_entry_is_1": pct(later_j == 1),
                "pct_own_entry_first": pct(later_rank == 1),
                "top10_mean_overlap_with_control": round(float(overlap[group].mean()), 3),
                "top10_pct_identical_to_control": pct(overlap == 1),
            },
            "lsh": {
                "control_pct_own_entry_returned": pct(control_returned),
                "control_pct_own_entry_first": pct(control_first),
                "pct_own_entry_returned": pct(later_returned),
            },
        }

    out = {"library_release": library_release, "query_release": later_release, "variant": variant,
           "n_library": len(library_ids), "all": summary(np.ones(len(query_ids), bool)),
           "stereo_annotated": summary(query_is_stereo), "other": summary(~query_is_stereo)}
    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
