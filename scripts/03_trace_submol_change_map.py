"""The cause test of 02_trace_submol_change.py, repeated for MAP4 and MAP4C.

In the article: the cause test for MAP4 and MAP4C (Table 1).

Usage: python 03_trace_submol_change_map.py SMI MAP4_PY BEFORE_JSON AFTER_JSON OUT_JSON

    SMI          data/chembl37_approved_smallmol.smi
    MAP4_PY      map4.py from reymond-group/map4 at the commit pinned in run_all.sh
    BEFORE_JSON  results/generality_2025.09.3.json (from 03_generality.py)
    AFTER_JSON   results/generality_2025.09.4.json
    OUT_JSON     results/trace_map_<release>.json

Run under RDKit 2025.09.4 (step 3 of run_all.sh). MAP4 and mapchiral 0.0.7 both build their
fragments with Chem.PathToSubmol. Their published code is run unmodified, with that one RDKit
function replaced in turn by three of the fragment builders of fragment_builders.py, and the
feature sets are compared with those stored for 2025.09.3. OUT_JSON holds:

    baseline                  the release of BEFORE_JSON
    n_molecules
    n_with_baseline_features  for as_released, stereochem_done_removed and
                              earlier_function_port: the molecules whose MAP4 ("map4") and
                              MAP4C ("mapc") features equal those of the baseline
    mapc_fragment_strings     for the stereo-annotated molecules, how the fragment strings of
                              mapchiral differ between the function as released and the port
                              of the earlier function. mapchiral writes each string and then
                              replaces "[C@H]" and "[C@@H]" by "C", and the strings compared
                              are those after the replacement (get_atom_env, radius 1 and 2
                              around every atom):
        n_stereo_annotated
        n_tag_after_replacement   a string that differs carries a chiral tag as released
        n_reordered_only          strings differ, and none of them carries a chiral tag as
                                  released: the atoms are written in another order
        n_identical_strings       no string differs
        n_identical_strings_with_baseline_features
                                  of these, the molecules whose MAP4C features equal those of
                                  the baseline

The run stops if the features made with the function as released differ from AFTER_JSON.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import json
import re
import sys
import warnings

import rdkit
from rdkit import Chem, RDLogger

from map4_tools import feature_hash, load_map4_calculator
from fragment_builders import (PATH_TO_SUBMOL, fragment_from_earlier_function,
                               fragment_without_stereochem_done)

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")


def as_path_to_submol(build_fragment):
    """A stand-in for Chem.PathToSubmol that makes the fragment with build_fragment."""
    def path_to_submol(mol, path, useQuery=False, atomMap=None):
        fragment, atom_map = build_fragment(mol, path)
        if atomMap is not None:
            atomMap.update(atom_map)
        return fragment
    return path_to_submol


CHIRAL_TAG = re.compile(r"\[[^\]]*@[^\]]*\]")     # a bracket atom with @ or @@
MAPC_RADII = (1, 2)


def mapc_fragment_strings(mapchiral, mol):
    """The fragment strings of mapchiral for every atom and radius, after its replacement."""
    return [mapchiral.get_atom_env(mol, radius, atom_index)
            for atom_index in range(mol.GetNumAtoms()) for radius in MAPC_RADII]


def kind_of_difference(strings_as_released, strings_from_port):
    """How the strings of one molecule differ: tag_after_replacement, reordered_only or identical."""
    differing = [released for released, earlier in zip(strings_as_released, strings_from_port)
                 if released != earlier]
    if not differing:
        return "identical_strings"
    if any(CHIRAL_TAG.search(string) for string in differing):
        return "tag_after_replacement"
    return "reordered_only"


REPLACEMENTS = {"as_released": PATH_TO_SUBMOL,
                "stereochem_done_removed": as_path_to_submol(fragment_without_stereochem_done),
                "earlier_function_port": as_path_to_submol(fragment_from_earlier_function)}


def main():
    smi_path, map4_path, before_path, after_path, out_path = sys.argv[1:6]
    map4_calculator = load_map4_calculator(map4_path)
    from mapchiral import mapchiral

    def map4_feature_hash(mol):
        return feature_hash(map4_calculator._calculate(mol))

    def map4c_feature_hash(mol):
        try:
            return feature_hash(mapchiral.get_shingles(Chem.Mol(mol), 2))
        except Exception as exc:        # recorded, not hidden
            return "ERROR " + type(exc).__name__

    before = json.load(open(before_path))
    after = json.load(open(after_path))
    smiles_column = [line.split("\t")[0] for line in open(smi_path).read().splitlines() if line.strip()]
    mols = [mol for mol in map(Chem.MolFromSmiles, smiles_column) if mol is not None]
    assert len(mols) == len(before["ids"]) == len(after["ids"])
    assert after["rdkit"] == rdkit.__version__

    out = {"rdkit": rdkit.__version__, "baseline": before["rdkit"], "n_molecules": len(mols),
           "n_with_baseline_features": {}}
    stereo_annotated = [index for index, flag in enumerate(before["stereo_annotated"]) if flag]
    fragment_strings = {}
    for name, path_to_submol in REPLACEMENTS.items():
        Chem.PathToSubmol = path_to_submol
        feature_hashes = {"map4": [map4_feature_hash(mol) for mol in mols],
                          "mapc": [map4c_feature_hash(mol) for mol in mols]}
        if name != "stereochem_done_removed":
            fragment_strings[name] = {index: mapc_fragment_strings(mapchiral, mols[index])
                                      for index in stereo_annotated}
        if name == "as_released":
            mapc_as_released = feature_hashes["mapc"]
            assert feature_hashes["map4"] == after["map4"] and feature_hashes["mapc"] == after["mapc"], \
                "the features made here differ from those of " + after_path
        out["n_with_baseline_features"][name] = {
            fingerprint: sum(a == b for a, b in zip(feature_hashes[fingerprint], before[fingerprint]))
            for fingerprint in ("map4", "mapc")}
    Chem.PathToSubmol = PATH_TO_SUBMOL

    kinds = {index: kind_of_difference(fragment_strings["as_released"][index],
                                       fragment_strings["earlier_function_port"][index])
             for index in stereo_annotated}
    identical = [index for index in stereo_annotated if kinds[index] == "identical_strings"]
    out["mapc_fragment_strings"] = {
        "n_stereo_annotated": len(stereo_annotated),
        "n_tag_after_replacement": sum(kind == "tag_after_replacement" for kind in kinds.values()),
        "n_reordered_only": sum(kind == "reordered_only" for kind in kinds.values()),
        "n_identical_strings": len(identical),
        "n_identical_strings_with_baseline_features":
            sum(mapc_as_released[index] == before["mapc"][index] for index in identical)}

    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
