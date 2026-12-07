"""Do close analogs with the same configuration get the same chiral tags? One RDKit release.

In the article: the amphetamine series and analog pairs (Table 1, Table 3, Table S7).

Usage: python 14_analog_tags.py SMI OUT_JSON
       python 14_analog_tags.py --compare OLD_JSON NEW_JSON OUT_JSON

    SMI       chembl37_approved_smallmol.smi
    OUT_JSON  results/analog_tags_<release>.json

Canonical input is used throughout: every molecule is parsed from the canonical SMILES that
the running release writes for it. Features are mhfp 1.9.6 shingling_from_mol at its
defaults. Two tests are made.

Series. Eight amphetamines with the (S) configuration at the same stereocenter, and
(R)-amphetamine. For each, under "series" and "enantiomer":

    canonical_smiles, cip
    methyl_feature        the feature string of the methyl carbon at radius 1 (a fragment
                          that truncates the stereocenter)
    J_to_dexamphetamine   exact Jaccard similarity with dexamphetamine
    J_to_R_amphetamine    exact Jaccard similarity with (R)-amphetamine

Analog pairs. For every stereo-annotated census molecule to which it applies, an analog is
made by each of four edits:

    F_to_Cl      every aromatic F changed to Cl
    Cl_to_Br     every aromatic Cl changed to Br
    OH_to_OMe    every hydroxyl on a carbon that is not a carbonyl carbon methylated
    NH2_to_NHMe  every primary amine on such a carbon methylated once

The molecule is edited in place and no stereocenter is touched, so the configuration of
every stereocenter is the same in the molecule and its analog. A pair is kept if both have
the same number of tetrahedral stereo labels in their canonical SMILES. For each pair, under
"pairs":

    id, edit, analog_smiles
    J                              exact Jaccard similarity of the molecule and its analog
    n_features_with_inverted_tags  number of features in which the molecule and its analog
                                   differ only by inverted chiral tags (see below)

A pair has inverted tags (the article's term) when a feature of the molecule appears in the
analog only with every @ exchanged with @@. Such a feature is counted when

    the molecule has a feature with a chiral tag that the analog lacks, and
    the analog has the mirror string of that feature, which the molecule lacks.

Example: the molecule has C[C@H](N)C and not C[C@@H](N)C, and the analog has C[C@@H](N)C and
not C[C@H](N)C. The two molecules then describe the same fragment with opposite tags. The edit
leaves every configuration as it was, so a count above zero means that the tag changed and
the configuration did not.

The second call only reads the files that the first call wrote. It imports Python's standard
library only, so it needs no RDKit and runs under any Python 3.8 or later. It compares two
releases. In the summary, each series value is the pair [old release, new release], and
"pairs" / <edit or "all"> holds

    n, n_molecules
    old, new: median_J, n_with_inverted_tags, pct_with_inverted_tags
    J_new_minus_old: n_lower, n_higher, n_equal, median
    J_new_minus_old_where_inverted_tags: n, median, n_lower
        (over the pairs with inverted tags under the new release)

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import json
import statistics
import sys

SERIES = {
    "dexamphetamine": "C[C@H](N)Cc1ccccc1",
    "4-fluoro": "C[C@H](N)Cc1ccc(F)cc1",
    "4-chloro": "C[C@H](N)Cc1ccc(Cl)cc1",
    "4-hydroxy": "C[C@H](N)Cc1ccc(O)cc1",
    "2-fluoro": "C[C@H](N)Cc1ccccc1F",
    "4-methoxy": "C[C@H](N)Cc1ccc(OC)cc1",
    "3,4-methylenedioxy": "C[C@H](N)Cc1ccc2OCOc2c1",
    "N-methyl": "C[C@H](NC)Cc1ccccc1",
}
ENANTIOMER = ("(R)-amphetamine", "C[C@@H](N)Cc1ccccc1")
METHYL_OF_AMPHETAMINE = "[CH3][CX4;H1]([NX3])[CH2]c"
HALOGEN_SWAPS = {"F_to_Cl": (9, 17), "Cl_to_Br": (17, 35)}  # atomic numbers
METHYLATIONS = {"OH_to_OMe": "[OX2H1][#6;!$([#6]=[O,S,N])]", "NH2_to_NHMe": "[NX3H2][#6;!$([#6]=[O,S,N])]"}
EDITS = tuple(HALOGEN_SWAPS) + tuple(METHYLATIONS)
SERIES_VALUES = ("methyl_feature", "J_to_dexamphetamine", "J_to_R_amphetamine")


def mirror_string(feature):
    """The feature string with every @ exchanged with @@."""
    return feature.replace("@@", "\0").replace("@", "@@").replace("\0", "@")


def n_features_with_inverted_tags(a, b):
    """Number of features with a chiral tag that are only in a and whose mirror string is only in b."""
    only_a, only_b = a - b, b - a
    return sum(1 for feature in only_a if "@" in feature and mirror_string(feature) in only_b)


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 1.0


def encode(smi_path, out_path):
    import warnings

    import rdkit
    from mhfp.encoder import MHFPEncoder
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    warnings.simplefilter("ignore")
    RDLogger.DisableLog("rdApp.*")

    def canonical_input(mol):
        return Chem.MolFromSmiles(Chem.MolToSmiles(mol))

    def mhfp_features(mol):
        return {feature.decode() for feature in MHFPEncoder.shingling_from_mol(mol)}

    def methyl_feature(mol):
        methyl = mol.GetSubstructMatch(Chem.MolFromSmarts(METHYL_OF_AMPHETAMINE))[0]
        atom_map = {}
        fragment = AllChem.PathToSubmol(mol, AllChem.FindAtomEnvironmentOfRadiusN(mol, 1, methyl), atomMap=atom_map)
        return AllChem.MolToSmiles(fragment, rootedAtAtom=atom_map[methyl], canonical=True)

    methylation_patterns = {edit: Chem.MolFromSmarts(smarts) for edit, smarts in METHYLATIONS.items()}
    run = {"rdkit": rdkit.__version__, "series": {}, "enantiomer": {}, "pairs": []}
    dexamphetamine = mhfp_features(canonical_input(Chem.MolFromSmiles(SERIES["dexamphetamine"])))
    r_amphetamine = mhfp_features(canonical_input(Chem.MolFromSmiles(ENANTIOMER[1])))

    def series_entry(smiles):
        mol = canonical_input(Chem.MolFromSmiles(smiles))
        cip = [atom.GetProp("_CIPCode") for atom in mol.GetAtoms() if atom.HasProp("_CIPCode")]
        return {"canonical_smiles": Chem.MolToSmiles(mol), "cip": cip,
                "methyl_feature": methyl_feature(mol),
                "J_to_dexamphetamine": round(jaccard(mhfp_features(mol), dexamphetamine), 3),
                "J_to_R_amphetamine": round(jaccard(mhfp_features(mol), r_amphetamine), 3)}

    for name, smiles in SERIES.items():
        run["series"][name] = series_entry(smiles)
    run["enantiomer"][ENANTIOMER[0]] = series_entry(ENANTIOMER[1])
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        if "@" not in canonical_smiles:
            continue
        mol = Chem.MolFromSmiles(canonical_smiles)
        features = None
        for edit in EDITS:
            editable = Chem.RWMol(mol)
            if edit in HALOGEN_SWAPS:
                old_element, new_element = HALOGEN_SWAPS[edit]
                edited_atoms = [atom.GetIdx() for atom in mol.GetAtoms()
                                if atom.GetAtomicNum() == old_element and atom.GetNeighbors()
                                and atom.GetNeighbors()[0].GetIsAromatic()]
                for i in edited_atoms:
                    editable.GetAtomWithIdx(i).SetAtomicNum(new_element)
            else:
                edited_atoms = [match[0] for match in mol.GetSubstructMatches(methylation_patterns[edit])]
                for i in edited_atoms:
                    editable.AddBond(i, editable.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
            if not edited_atoms:
                continue
            try:
                analog = editable.GetMol()
                Chem.SanitizeMol(analog)
                analog_smiles = Chem.MolToSmiles(analog)
                analog = Chem.MolFromSmiles(analog_smiles)
            except Exception:
                continue
            if analog is None or analog_smiles.count("@") != canonical_smiles.count("@"):
                continue
            if features is None:
                features = mhfp_features(mol)
            analog_features = mhfp_features(analog)
            run["pairs"].append({
                "id": chembl_id, "edit": edit, "analog_smiles": analog_smiles,
                "J": round(jaccard(features, analog_features), 4),
                "n_features_with_inverted_tags": n_features_with_inverted_tags(features, analog_features)})
    json.dump(run, open(out_path, "w"), indent=1)
    print(run["rdkit"], len(run["pairs"]), "pairs,",
          sum(pair["n_features_with_inverted_tags"] > 0 for pair in run["pairs"]),
          "with inverted tags")


def compare(old_path, new_path, out_path):
    old, new = json.load(open(old_path)), json.load(open(new_path))
    old_pairs = {(pair["id"], pair["edit"]): pair for pair in old["pairs"]}
    new_pairs = {(pair["id"], pair["edit"]): pair for pair in new["pairs"]}
    assert old_pairs.keys() == new_pairs.keys()

    def series_entries(group):
        entries = {}
        for name in old[group]:
            entries[name] = {value: [old[group][name][value], new[group][name][value]] for value in SERIES_VALUES}
            entries[name]["cip"] = new[group][name]["cip"]
            entries[name]["canonical_smiles"] = new[group][name]["canonical_smiles"]
        return entries

    summary = {"old_release": old["rdkit"], "new_release": new["rdkit"],
               "series": series_entries("series"), "enantiomer": series_entries("enantiomer"), "pairs": {}}
    for edit in EDITS + ("all",):
        keys = [key for key in old_pairs if edit in ("all", key[1])]
        if not keys:
            continue
        row = {"n": len(keys), "n_molecules": len({chembl_id for chembl_id, _ in keys})}
        for label, pairs in (("old", old_pairs), ("new", new_pairs)):
            n_differences = [pairs[key]["n_features_with_inverted_tags"] for key in keys]
            n_with_difference = sum(n > 0 for n in n_differences)
            row[label] = {"median_J": round(statistics.median([pairs[key]["J"] for key in keys]), 3),
                          "n_with_inverted_tags": n_with_difference,
                          "pct_with_inverted_tags": round(100 * n_with_difference / len(keys), 1)}
        changes = [new_pairs[key]["J"] - old_pairs[key]["J"] for key in keys]
        row["J_new_minus_old"] = {"n_lower": sum(x < -1e-9 for x in changes), "n_higher": sum(x > 1e-9 for x in changes),
                                  "n_equal": sum(abs(x) <= 1e-9 for x in changes),
                                  "median": round(statistics.median(changes), 3)}
        changes = [new_pairs[key]["J"] - old_pairs[key]["J"] for key in keys
                   if new_pairs[key]["n_features_with_inverted_tags"] > 0]
        row["J_new_minus_old_where_inverted_tags"] = {
            "n": len(changes), "median": round(statistics.median(changes), 3) if changes else None,
            "n_lower": sum(x < -1e-9 for x in changes)}
        summary["pairs"][edit] = row
    json.dump(summary, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(*sys.argv[2:5])
    else:
        encode(*sys.argv[1:3])
