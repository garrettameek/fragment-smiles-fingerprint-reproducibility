"""Count MHFP6 fragments whose double bond keeps a stereo label and has no stereo atoms.

In the article: Section 3.1 (the fragments that raise an exception under 2026.03.1 and
2026.03.2).

Usage: python 11_trace_bond_stereo.py SMI OUT_JSON
       python 11_trace_bond_stereo.py --compare RESULTS_DIR

    SMI          chembl37_approved_smallmol.smi
    OUT_JSON     results/bond_stereo_<release>.json
    RESULTS_DIR  results/

The first call is run under 2025.09.3 and under every patch release from 2025.09.4 to
2026.03.6. For every census molecule whose canonical SMILES carries a double-bond stereo mark
("/" or "\\"), with its SMILES as given, it builds the fragments of mhfp 1.9.6
shingling_from_mol at the defaults of that function: one fragment per ring of the smallest
set of smallest rings, and one per atom and radius from 1 to 3 (FindAtomEnvironmentOfRadiusN,
PathToSubmol). The mhfp package is not imported. A fragment is sorted two ways:

    stereo_label_without_atoms   a double bond of the fragment has a stereo label
                                 (GetStereo() is not STEREONONE) and an empty list of stereo
                                 atoms (GetStereoAtoms()); otherwise the fragment is "other"
    raised                       MolToSmiles raises an exception for the fragment, called as
                                 mhfp calls it (canonical, and rooted at the central atom for
                                 an atom environment); otherwise it is "written"

Keys written:

    n_molecules_with_double_bond_stereo, n_fragments
    n_fragments_by_kind: stereo_label_without_atoms_raised, stereo_label_without_atoms_written,
                         other_raised, other_written
    n_molecules_with_stereo_label_without_atoms, n_molecules_raising
    exception_messages

The second call orders the bond_stereo_<release>.json files by release and writes
bond_stereo_summary.json: the same counts under per_release / <release>, and

    releases_with_stereo_label_without_atoms, releases_raising
    every_raising_fragment_has_stereo_label_without_atoms

Pinned: Python 3.11.15, RDKit as named in the output. Apart from RDKit, the script imports
Python's standard library only.
"""
import glob
import json
import sys

MAX_RADIUS = 3


def mhfp_fragments(mol):
    """Yield (fragment, root atom) as mhfp 1.9.6 shingling_from_mol builds them.

    The root atom is None for a ring.
    """
    from rdkit import Chem
    for ring in Chem.GetSymmSSSR(mol):
        ring = list(ring)
        ring_bonds = set()
        for i in ring:
            for j in ring:
                if i != j:
                    bond = mol.GetBondBetweenAtoms(i, j)
                    if bond is not None:
                        ring_bonds.add(bond.GetIdx())
        yield Chem.PathToSubmol(mol, list(ring_bonds)), None
    for atom in mol.GetAtoms():
        for radius in range(1, MAX_RADIUS + 1):
            environment = Chem.FindAtomEnvironmentOfRadiusN(mol, radius, atom.GetIdx())
            atom_map = {}
            fragment = Chem.PathToSubmol(mol, environment, atomMap=atom_map)
            if atom.GetIdx() in atom_map:
                yield fragment, atom_map[atom.GetIdx()]


def has_stereo_label_without_atoms(fragment):
    from rdkit import Chem
    return any(bond.GetBondType() == Chem.BondType.DOUBLE and bond.GetStereo() != Chem.BondStereo.STEREONONE
               and len(bond.GetStereoAtoms()) == 0 for bond in fragment.GetBonds())


def count_fragments(smi_path, out_path):
    import rdkit
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    n_by_kind = {"stereo_label_without_atoms_raised": 0, "stereo_label_without_atoms_written": 0,
                 "other_raised": 0, "other_written": 0}
    with_label_without_atoms, raising, messages, n_with_double_bond_stereo = set(), set(), set(), 0
    for line in open(smi_path):
        if not line.strip():
            continue
        smiles, chembl_id = line.split()[:2]
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        if "/" not in canonical_smiles and "\\" not in canonical_smiles:
            continue
        n_with_double_bond_stereo += 1
        for fragment, root in mhfp_fragments(mol):
            label_without_atoms = has_stereo_label_without_atoms(fragment)
            try:
                if root is None:
                    Chem.MolToSmiles(fragment, canonical=True)
                else:
                    Chem.MolToSmiles(fragment, rootedAtAtom=root, canonical=True)
                raised = False
            except Exception as exc:  # recorded, not hidden
                raised = True
                lines = [line.strip() for line in str(exc).splitlines() if line.strip()]
                messages.add((lines[1] if len(lines) > 1 else lines[0] if lines else type(exc).__name__)[:80])
            n_by_kind[("stereo_label_without_atoms_" if label_without_atoms else "other_")
                      + ("raised" if raised else "written")] += 1
            if label_without_atoms:
                with_label_without_atoms.add(chembl_id)
            if raised:
                raising.add(chembl_id)
    counts = {"rdkit": rdkit.__version__, "n_molecules_with_double_bond_stereo": n_with_double_bond_stereo,
              "n_fragments": sum(n_by_kind.values()), "n_fragments_by_kind": n_by_kind,
              "n_molecules_with_stereo_label_without_atoms": len(with_label_without_atoms),
              "n_molecules_raising": len(raising), "exception_messages": sorted(messages)}
    json.dump(counts, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(counts, sort_keys=True))


def compare(results_dir):
    runs = sorted((json.load(open(path)) for path in glob.glob(f"{results_dir}/bond_stereo_*.json")
                   if "summary" not in path), key=lambda run: run["rdkit"])
    assert len({run["n_molecules_with_double_bond_stereo"] for run in runs}) == 1
    assert len({run["n_fragments"] for run in runs}) == 1
    per_release_keys = ("n_fragments_by_kind", "n_molecules_with_stereo_label_without_atoms",
                        "n_molecules_raising", "exception_messages")
    summary = {
        "releases": [run["rdkit"] for run in runs],
        "n_molecules_with_double_bond_stereo": runs[0]["n_molecules_with_double_bond_stereo"],
        "n_fragments": runs[0]["n_fragments"],
        "per_release": {run["rdkit"]: {key: run[key] for key in per_release_keys} for run in runs},
        "releases_with_stereo_label_without_atoms": [
            run["rdkit"] for run in runs
            if run["n_fragments_by_kind"]["stereo_label_without_atoms_raised"]
            + run["n_fragments_by_kind"]["stereo_label_without_atoms_written"]],
        "releases_raising": [run["rdkit"] for run in runs if run["n_molecules_raising"]],
        "every_raising_fragment_has_stereo_label_without_atoms": all(
            run["n_fragments_by_kind"]["other_raised"] == 0 for run in runs)}
    json.dump(summary, open(f"{results_dir}/bond_stereo_summary.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--compare":
        compare(sys.argv[2])
    elif len(sys.argv) == 3:
        count_fragments(sys.argv[1], sys.argv[2])
    else:
        sys.exit(__doc__)
