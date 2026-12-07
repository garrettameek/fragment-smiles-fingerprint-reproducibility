"""Compare the worked examples under two RDKit releases.

In the article: Figure 1.

Usage: python 06_compare_worked_examples.py OLD_JSON NEW_JSON OUT_JSON

    OLD_JSON, NEW_JSON  results/worked_examples_<release>.json of the two releases
    OUT_JSON            results/worked_examples_summary.json

OUT_JSON holds:

    old, new          the two releases
    across_releases   for each example: the Jaccard coefficient J of its features under the two
                      releases ("J", and "J_canonical_input" for canonical input), the number
                      of features under each release, the number found only under the old one,
                      and the atom environments whose string differs, as
                      [element, old string, new string]
    within_release    for the two SMILES of dexamphetamine, under each release: J of their
                      features, and the atom environments whose string differs

This script imports Python's standard library only. It needs no RDKit or other installed
package, so it runs under any Python 3.8 or later and its output does not depend on the
RDKit release in use.
"""
import json
import sys

SAME_MOLECULE = [("dexamphetamine_a", "dexamphetamine_b")]


def jaccard(a, b):
    a, b = set(a), set(b)
    return round(len(a & b) / len(a | b), 3)


def differing_environments(first, second):
    return {key: [first[key][0], first[key][1], second[key][1]]
            for key in sorted(first) if key in second and first[key][1] != second[key][1]}


def main():
    old, new = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
    out = {"old": old["rdkit"], "new": new["rdkit"], "across_releases": {}, "within_release": {}}
    for name in old["examples"]:
        before, after = old["examples"][name], new["examples"][name]
        out["across_releases"][name] = {
            "J": jaccard(before["features"], after["features"]),
            "J_canonical_input": jaccard(before["features_canonical_input"], after["features_canonical_input"]),
            "input_is_canonical": {"old": before["smiles"] == before["canonical_smiles"],
                                   "new": after["smiles"] == after["canonical_smiles"]},
            "n_features_old": len(before["features"]),
            "n_features_new": len(after["features"]),
            "n_features_only_old": len(set(before["features"]) - set(after["features"])),
            "differing_environments": differing_environments(before["environments"], after["environments"])}
    for first_name, second_name in SAME_MOLECULE:
        for label, release in (("old", old), ("new", new)):
            first, second = release["examples"][first_name], release["examples"][second_name]
            out["within_release"][f"{first_name}|{second_name}|{label}"] = {
                "same_canonical_smiles": first["canonical_smiles"] == second["canonical_smiles"],
                "J": jaccard(first["features"], second["features"]),
                "J_canonical_input": jaccard(first["features_canonical_input"], second["features_canonical_input"]),
                "differing_environments": differing_environments(first["environments"], second["environments"])}
    json.dump(out, open(sys.argv[3], "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
