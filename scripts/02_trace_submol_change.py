"""Which change to RDKit's fragment code accounts for the change in MHFP6 features at 2025.09.4?

In the article: the cause test for MHFP6 (Table 1).

Usage: python 02_trace_submol_change.py SMI BASELINE_FEATURES_GZ OUT_JSON

    SMI                   data/chembl37_approved_smallmol.smi
    BASELINE_FEATURES_GZ  results/features_2025.03.6.json.gz (from 01_census_analysis.py)
    OUT_JSON              results/trace_<release>.json

Run under 2025.09.3, 2025.09.4 and 2025.09.6 (step 2 of run_all.sh). For every census
molecule, the features of mhfp 1.9.6 are rebuilt with the fragments made in five ways, and
compared with the baseline features. OUT_JSON holds:

    n_molecules
    n_with_baseline_features  molecules that get their baseline features, for each way of
                              making the fragment:
        as_released              Chem.PathToSubmol of the running release (what mhfp does)
        stereochem_done_removed  the same, with the fragment's _StereochemDone property removed
        computed_props_cleared   the same, with every computed property of the fragment cleared
        computed_props_cleared_earlier_atom_order
                                 the same, with the atoms of the fragment also renumbered
                                 into the order in which the earlier function added them
        earlier_function_port    a Python port of Subgraphs::pathToSubmol as it was before
                                 RDKit pull request 8811: bonds in sorted order, atoms added
                                 as first met, computed properties cleared
    by_group                  the same comparison by kind of molecule. The first level is
                              stereo_annotated (canonical SMILES contains "@") or other, the
                              second is double_bond_mark (canonical SMILES contains "/" or "\\")
                              or no_double_bond_mark. Each cell holds:
        n                                    molecules of the kind
        n_changed                            features as released that differ from the baseline
        n_restored_without_stereochem_done   of those, baseline features returned when the
                                             property is removed
        n_still_changed                      those not restored when the property is removed
    nicotine_fragment_smiles  the feature that the running release writes for the ring CH2
                              group next to the stereocenter of nicotine, at radius 1

The fragment builders are in fragment_builders.py.

Pinned: Python 3.11, NumPy 1.26.4.
"""
import gzip
import json
import sys
import warnings

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

from fragment_builders import FRAGMENT_BUILDERS, fragment_as_released, mhfp_features_with

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

NICOTINE = "CN1CCC[C@H]1c1cccnc1"
NICOTINE_RING_CH2 = 4                     # atom index of the CH2 group next to the stereocenter


def main():
    smi_path, baseline_path, out_path = sys.argv[1:4]
    baseline = [frozenset(f) for f in json.load(gzip.open(baseline_path, "rt"))["mhfp"]]
    smiles_column = [line.split("\t")[0] for line in open(smi_path).read().splitlines() if line.strip()]
    mols = [mol for mol in map(Chem.MolFromSmiles, smiles_column) if mol is not None]
    assert len(mols) == len(baseline)

    nicotine = Chem.MolFromSmiles(NICOTINE)
    fragment, atom_map = fragment_as_released(
        nicotine, list(AllChem.FindAtomEnvironmentOfRadiusN(nicotine, 1, NICOTINE_RING_CH2)))

    has_baseline_features = {
        name: [mhfp_features_with(mol, build_fragment) == expected for mol, expected in zip(mols, baseline)]
        for name, build_fragment in FRAGMENT_BUILDERS.items()}

    by_group = {annotation: {mark: {"n": 0, "n_changed": 0, "n_restored_without_stereochem_done": 0,
                                    "n_still_changed": 0}
                             for mark in ("double_bond_mark", "no_double_bond_mark")}
                for annotation in ("stereo_annotated", "other")}
    for index, mol in enumerate(mols):
        canonical_smiles = Chem.MolToSmiles(mol)
        cell = by_group["stereo_annotated" if "@" in canonical_smiles else "other"][
            "double_bond_mark" if "/" in canonical_smiles or "\\" in canonical_smiles
            else "no_double_bond_mark"]
        changed = not has_baseline_features["as_released"][index]
        restored = changed and has_baseline_features["stereochem_done_removed"][index]
        cell["n"] += 1
        cell["n_changed"] += changed
        cell["n_restored_without_stereochem_done"] += restored
        cell["n_still_changed"] += changed and not restored

    out = {
        "rdkit": rdkit.__version__,
        "n_molecules": len(mols),
        "nicotine_fragment_smiles": AllChem.MolToSmiles(
            fragment, rootedAtAtom=atom_map[NICOTINE_RING_CH2], canonical=True),
        "n_with_baseline_features": {name: sum(flags) for name, flags in has_baseline_features.items()},
        "by_group": by_group,
    }
    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(out, sort_keys=True))


if __name__ == "__main__":
    main()
