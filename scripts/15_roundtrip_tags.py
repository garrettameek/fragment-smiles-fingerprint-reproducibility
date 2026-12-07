"""Are the chiral tags in MHFP6 feature strings supported by the strings themselves? One RDKit release.

In the article: the tag test (Table 1, Tables S3 and S4).

Usage: python 15_roundtrip_tags.py SMI OUT_JSON

    SMI       chembl37_approved_smallmol.smi
    OUT_JSON  results/roundtrip_tags_<release>.json

For every stereo-annotated census molecule (canonical SMILES contains '@'), with
canonical input, the mhfp 1.9.6 feature set is computed with shingling_from_mol at
its defaults. Each feature string that contains a chiral tag is then parsed on its
own, without sanitization, and stereochemistry is perceived on it with cleaning
(AssignStereochemistry(cleanIt=True, force=True)). A string is counted as carrying
an unsupported tag when fewer tagged atoms remain than were written: RDKit finds no
stereocenter at that atom in the fragment as the string describes it. 15_tag_audit.py
asks the same question with a test that does not use RDKit's stereo perception.

The counts are given for all stereo-annotated molecules and by the number of tagged
atoms in the molecule (1, 2 to 3, 4 or more).

A second count tests where unsupported tags come from in a release that perceives
stereochemistry again on each fragment. The per-atom fragments (radius 1 to 3) are
rebuilt as mhfp builds them, and before each is written the terminal atoms of the
fragment other than its root have their no-implicit-hydrogens flag and explicit
hydrogen count reset. Those two fields are inherited from bracket atoms of the
parent and are not visible in the string written for the fragment.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6.
"""
import json
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")
UNSPECIFIED = Chem.ChiralType.CHI_UNSPECIFIED


def n_tagged_atoms(mol):
    return sum(a.GetChiralTag() != UNSPECIFIED for a in mol.GetAtoms())


def has_unsupported_tag(feature):
    """True if parsing the string alone and perceiving stereochemistry removes a tag."""
    mol = Chem.MolFromSmiles(feature, sanitize=False)
    if mol is None:
        return None
    written = n_tagged_atoms(mol)
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return n_tagged_atoms(mol) < written


def per_atom_features(mol, reset_terminal_hydrogens):
    result = set()
    for atom_index in range(mol.GetNumAtoms()):
        for radius in range(1, 4):
            atom_map = {}
            fragment = AllChem.PathToSubmol(mol, AllChem.FindAtomEnvironmentOfRadiusN(mol, radius, atom_index), atomMap=atom_map)
            if atom_index not in atom_map:
                continue
            if reset_terminal_hydrogens:
                editable = Chem.RWMol(fragment)
                for atom in editable.GetAtoms():
                    if atom.GetDegree() == 1 and atom.GetIdx() != atom_map[atom_index]:
                        atom.SetNoImplicit(False)
                        atom.SetNumExplicitHs(0)
                fragment = editable.GetMol()
            smiles = AllChem.MolToSmiles(fragment, rootedAtAtom=atom_map[atom_index], canonical=True)
            if smiles:
                result.add(smiles)
    return result


def count_tags(features):
    tagged = [f for f in features if "@" in f]
    verdicts = [has_unsupported_tag(f) for f in tagged]
    return len(tagged), sum(1 for x in verdicts if x), sum(1 for x in verdicts if x is None)


def new_counts():
    return {"n_molecules": 0, "n_molecules_with_unsupported_tag": 0, "n_tagged_features": 0,
            "n_unsupported": 0, "n_unparsed": 0}


def add_molecule(counts, tagged, n_unsupported, unparsed):
    counts["n_molecules"] += 1
    counts["n_molecules_with_unsupported_tag"] += n_unsupported > 0
    counts["n_tagged_features"] += tagged
    counts["n_unsupported"] += n_unsupported
    counts["n_unparsed"] += unparsed


def with_percent(counts):
    counts["pct_unsupported"] = round(100 * counts["n_unsupported"] / counts["n_tagged_features"], 1) if counts["n_tagged_features"] else None
    return counts


def main():
    smi_path, out_path = sys.argv[1:3]
    result = {"rdkit": rdkit.__version__,
              "mhfp_features": {"all": new_counts(), "1": new_counts(), "2-3": new_counts(), "4+": new_counts()},
              "per_atom_fragments": {"as_built": new_counts(), "terminal_hydrogen_state_reset": new_counts()}}
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        mol = Chem.MolFromSmiles(line.split("\t")[0])
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        if "@" not in canonical_smiles:
            continue
        mol = Chem.MolFromSmiles(canonical_smiles)
        n = n_tagged_atoms(mol)
        size_group = "1" if n == 1 else "2-3" if n <= 3 else "4+"
        counts = count_tags({s.decode() for s in MHFPEncoder.shingling_from_mol(mol)})
        add_molecule(result["mhfp_features"]["all"], *counts)
        add_molecule(result["mhfp_features"][size_group], *counts)
        add_molecule(result["per_atom_fragments"]["as_built"], *count_tags(per_atom_features(mol, False)))
        add_molecule(result["per_atom_fragments"]["terminal_hydrogen_state_reset"], *count_tags(per_atom_features(mol, True)))
    for group in result.values():
        if isinstance(group, dict):
            for counts in group.values():
                with_percent(counts)
    json.dump(result, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
