"""What the MHFP6 features of stereo-annotated molecules contain, for one RDKit release.

In the article: the content of the features (Table 1).

Usage: python 09_feature_character.py SMI OUT_JSON FEATURES_GZ
       python 09_feature_character.py --compare OLD_FEATURES_GZ NEW_FEATURES_GZ OUT_JSON

    SMI          chembl37_approved_smallmol.smi
    OUT_JSON     results/feature_character_<release>.json
    FEATURES_GZ  build/feature_character/<release>.json.gz (feature sets, not stored)

The first call is run under 2025.09.3 and under 2025.09.4. Every census molecule is rewritten
as RDKit canonical SMILES and encoded with mhfp 1.9.6 shingling_from_mol at its defaults.
Over the stereo-annotated molecules it writes

    fraction_of_features_with_tag   the fraction of a molecule's features that contain "@"
    J_with_mirror_image             exact Jaccard similarity of a molecule with its mirror
                                    image, made by inverting every tetrahedral tag
    n_equal_to_mirror_image         molecules that equal their mirror image; they are left
                                    out of J_with_mirror_image

each distribution as n, median, percentile_10 and percentile_90, with n_molecules and
n_stereo_annotated.

The second call only reads the files that the first call wrote. It imports Python's standard
library only, so it needs no RDKit and runs under any Python 3.8 or later. It compares the two
releases and writes

    n_changed                              molecules whose feature set differs
    J_with_own_features_in_other_release   exact Jaccard similarity of a molecule's features
                                           under the two releases (J with subscripts v and
                                           v' in the article), for the stereo_annotated
                                           and other molecules

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import gzip
import json
import statistics
import sys

MIRRORED_TAG = {"CHI_TETRAHEDRAL_CW": "CHI_TETRAHEDRAL_CCW", "CHI_TETRAHEDRAL_CCW": "CHI_TETRAHEDRAL_CW"}


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b) if (a | b) else 1.0


def distribution(values):
    """n, median and the 10th and 90th percentile, rounded to three places."""
    values = sorted(values)

    def percentile(fraction):
        return round(values[int(fraction * (len(values) - 1))], 3)

    return {"n": len(values), "median": round(statistics.median(values), 3),
            "percentile_10": percentile(0.1), "percentile_90": percentile(0.9)}


def encode_census(smi_path, out_path, features_path):
    import warnings

    import rdkit
    from mhfp.encoder import MHFPEncoder
    from rdkit import Chem, RDLogger

    warnings.simplefilter("ignore")
    RDLogger.DisableLog("rdApp.*")

    def mhfp_features(mol):
        return sorted(feature.decode() for feature in MHFPEncoder.shingling_from_mol(mol))

    def mirror_image_smiles(mol):
        mirror = Chem.Mol(mol)
        for atom in mirror.GetAtoms():
            tag = str(atom.GetChiralTag())
            if tag in MIRRORED_TAG:
                atom.SetChiralTag(getattr(Chem.ChiralType, MIRRORED_TAG[tag]))
        return Chem.MolToSmiles(mirror)

    ids, stereo_annotated, feature_sets = [], [], []
    fraction_with_tag, j_with_mirror_image, n_equal_to_mirror_image = [], [], 0
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        smiles, chembl_id = line.split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        mol = Chem.MolFromSmiles(canonical_smiles)
        features = mhfp_features(mol)
        ids.append(chembl_id)
        stereo_annotated.append("@" in canonical_smiles)
        feature_sets.append(features)
        if "@" not in canonical_smiles or not features:
            continue
        fraction_with_tag.append(sum("@" in feature for feature in features) / len(features))
        mirror_smiles = mirror_image_smiles(mol)
        if mirror_smiles == canonical_smiles:
            n_equal_to_mirror_image += 1
        else:
            j_with_mirror_image.append(jaccard(features, mhfp_features(Chem.MolFromSmiles(mirror_smiles))))
    summary = {"rdkit": rdkit.__version__, "n_molecules": len(ids), "n_stereo_annotated": sum(stereo_annotated),
               "n_equal_to_mirror_image": n_equal_to_mirror_image,
               "fraction_of_features_with_tag": distribution(fraction_with_tag),
               "J_with_mirror_image": distribution(j_with_mirror_image)}
    json.dump(summary, open(out_path, "w"), indent=1, sort_keys=True)
    json.dump({"rdkit": rdkit.__version__, "ids": ids, "stereo_annotated": stereo_annotated,
               "features": feature_sets}, gzip.open(features_path, "wt"))
    print(json.dumps(summary, sort_keys=True))


def compare(old_path, new_path, out_path):
    old, new = json.load(gzip.open(old_path, "rt")), json.load(gzip.open(new_path, "rt"))
    assert old["ids"] == new["ids"] and old["stereo_annotated"] == new["stereo_annotated"]
    molecules = list(zip(old["stereo_annotated"], old["features"], new["features"]))
    summary = {"old_release": old["rdkit"], "new_release": new["rdkit"], "n_molecules": len(molecules),
               "n_changed": sum(a != b for _, a, b in molecules),
               "J_with_own_features_in_other_release": {
                   "stereo_annotated": distribution([jaccard(a, b) for annotated, a, b in molecules if annotated]),
                   "other": distribution([jaccard(a, b) for annotated, a, b in molecules if not annotated])}}
    json.dump(summary, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(*sys.argv[2:5])
    else:
        encode_census(*sys.argv[1:4])
