"""Compare rooted and unrooted fragment strings of the molecules with a double-bond stereo mark.

In the article: Section 3.1 (why the change at 2026.03.6 reaches every such molecule under
MHFP6 and fewer under MAP4C).

Usage: python 11_trace_rooting.py SMI OUT_JSON_GZ
       python 11_trace_rooting.py --compare FIRST_JSON_GZ LAST_JSON_GZ OUT_JSON

    SMI            chembl37_approved_smallmol.smi
    OUT_JSON_GZ    build/rooting/rooting_<release>.json.gz (not stored)
    FIRST_JSON_GZ  the file of the earlier release (2025.09.4)
    LAST_JSON_GZ   the file of the later release (2026.03.6)
    OUT_JSON       results/rooting_summary.json

The first call is run under 2025.09.4 and under 2026.03.6. For every census molecule whose
canonical SMILES carries a double-bond stereo mark ("/" or "\\"), with its SMILES as given, it
builds the fragments of mhfp 1.9.6 shingling_from_mol at the defaults of that function: one
fragment per ring of the symmetrized smallest set of smallest rings, and one per atom and radius
from 1 to 3 (FindAtomEnvironmentOfRadiusN, PathToSubmol). mapchiral 0.0.7 builds the fragments
of radius 1 and 2 with the same two calls. Neither package is imported. Each fragment of an atom
is written twice:

    rooted     MolToSmiles(fragment, rootedAtAtom=<the central atom>, canonical=True), as mhfp
               writes it
    unrooted   MolToSmiles(fragment, canonical=True), as mapchiral writes it before it replaces
               two forms of chiral tag (that replacement is not made here)

A ring is written unrooted, as mhfp writes it. A string that cannot be written is stored as
"ERROR".

The second call compares the two files and writes these keys:

    releases, n_molecules_with_double_bond_stereo
    n_exceptions / <release>     strings stored as "ERROR"
    n_molecules_changed          molecules whose set of strings differs between the releases, for
        mhfp6_strings            ring strings and rooted strings of radius 1 to 3 (the MHFP6
                                 features)
        ring_strings, rooted_radius_1, rooted_radius_2, rooted_radius_3
        unrooted_radius_1_to_2   the fragments of MAP4C
        unrooted_radius_1_to_3
        unrooted_radius_1, unrooted_radius_2, unrooted_radius_3
    n_strings_changed            strings of one ring, or of one atom and radius, that differ
                                 between the releases, for mhfp6_strings, unrooted_radius_1_to_2
                                 and unrooted_radius_1_to_3, sorted three ways:
        all_marks_exchanged      the later string is the earlier one with every "/" and "\\"
                                 exchanged, which denotes the same geometry
        marks_differ             the strings are equal once the marks are removed, and are not
                                 an exchange of every mark
        differs_beyond_marks     the strings differ with the marks removed
    n_molecules_changed_only_by_exchanged_marks / mhfp6_strings
                                 molecules counted under n_molecules_changed whose changed
                                 strings are all of the kind all_marks_exchanged

Pinned: Python 3.11.15, RDKit as named in the output. Apart from RDKit, the script imports
Python's standard library only.
"""
import gzip
import json
import sys

MAX_RADIUS = 3
MAPC_RADIUS = 2
KINDS = ("all_marks_exchanged", "marks_differ", "differs_beyond_marks")


def write_smiles(fragment, root=None):
    from rdkit import Chem
    try:
        if root is None:
            return Chem.MolToSmiles(fragment, canonical=True)
        return Chem.MolToSmiles(fragment, rootedAtAtom=root, canonical=True)
    except Exception:  # counted in the summary, not hidden
        return "ERROR"


def fragment_strings(mol):
    """The strings of one molecule: {"ring|<i>": string} and {"<atom>|<radius>": [rooted, unrooted]}."""
    from rdkit import Chem
    strings = {}
    for ring_index, ring in enumerate(Chem.GetSymmSSSR(mol)):
        ring = list(ring)
        ring_bonds = set()
        for i in ring:
            for j in ring:
                if i != j:
                    bond = mol.GetBondBetweenAtoms(i, j)
                    if bond is not None:
                        ring_bonds.add(bond.GetIdx())
        strings[f"ring|{ring_index}"] = write_smiles(Chem.PathToSubmol(mol, list(ring_bonds)))
    for atom in mol.GetAtoms():
        for radius in range(1, MAX_RADIUS + 1):
            environment = Chem.FindAtomEnvironmentOfRadiusN(mol, radius, atom.GetIdx())
            atom_map = {}
            fragment = Chem.PathToSubmol(mol, environment, atomMap=atom_map)
            if atom.GetIdx() not in atom_map:
                continue
            strings[f"{atom.GetIdx()}|{radius}"] = [write_smiles(fragment, atom_map[atom.GetIdx()]),
                                                    write_smiles(fragment)]
    return strings


def write_strings(smi_path, out_path):
    import rdkit
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    run = {"rdkit": rdkit.__version__, "strings": {}}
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
        run["strings"][chembl_id] = fragment_strings(mol)
    with gzip.open(out_path, "wt", encoding="utf-8") as handle:
        json.dump(run, handle, sort_keys=True)
    n_strings = sum(len(strings) for strings in run["strings"].values())
    print(run["rdkit"], len(run["strings"]), "molecules with a double-bond stereo mark;",
          n_strings, "rings and atom environments")


def exchange_marks(smiles):
    return smiles.replace("/", "\0").replace("\\", "/").replace("\0", "\\")


def without_marks(smiles):
    return smiles.replace("/", "").replace("\\", "")


def kind_of_change(earlier, later):
    if exchange_marks(earlier) == later:
        return "all_marks_exchanged"
    if without_marks(earlier) == without_marks(later):
        return "marks_differ"
    return "differs_beyond_marks"


def selections():
    """{name: function that picks the strings of one molecule as {key: string}}."""
    def rings(strings):
        return {key: value for key, value in strings.items() if key.startswith("ring|")}

    def of_atoms(strings, column, radii):
        return {key: value[column] for key, value in strings.items()
                if not key.startswith("ring|") and int(key.split("|")[1]) in radii}

    picks = {"mhfp6_strings": lambda s: {**rings(s), **of_atoms(s, 0, range(1, MAX_RADIUS + 1))},
             "ring_strings": rings,
             "unrooted_radius_1_to_2": lambda s: of_atoms(s, 1, range(1, MAPC_RADIUS + 1)),
             "unrooted_radius_1_to_3": lambda s: of_atoms(s, 1, range(1, MAX_RADIUS + 1))}
    for radius in range(1, MAX_RADIUS + 1):
        picks[f"rooted_radius_{radius}"] = lambda s, radius=radius: of_atoms(s, 0, (radius,))
        picks[f"unrooted_radius_{radius}"] = lambda s, radius=radius: of_atoms(s, 1, (radius,))
    return picks


def compare(first_path, last_path, out_path):
    first, last = (json.load(gzip.open(path, "rt", encoding="utf-8")) for path in (first_path, last_path))
    assert first["rdkit"] < last["rdkit"], "give the file of the earlier release first"
    assert first["strings"].keys() == last["strings"].keys(), "the two runs hold different molecules"
    picks = selections()
    n_molecules_changed = {name: 0 for name in picks}
    classified = ("mhfp6_strings", "unrooted_radius_1_to_2", "unrooted_radius_1_to_3")
    n_strings_changed = {name: {kind: 0 for kind in KINDS} for name in classified}
    n_only_exchanged = 0
    for chembl_id, earlier_strings in first["strings"].items():
        later_strings = last["strings"][chembl_id]
        assert earlier_strings.keys() == later_strings.keys(), f"{chembl_id}: different fragments"
        for name, pick in picks.items():
            earlier, later = pick(earlier_strings), pick(later_strings)
            changed = set(earlier.values()) != set(later.values())
            n_molecules_changed[name] += changed
            if name not in classified:
                continue
            kinds = [kind_of_change(earlier[key], later[key]) for key in earlier if earlier[key] != later[key]]
            for kind in kinds:
                n_strings_changed[name][kind] += 1
            if name == "mhfp6_strings" and changed and set(kinds) == {"all_marks_exchanged"}:
                n_only_exchanged += 1

    def n_exceptions(run):
        return sum(value == "ERROR" or (isinstance(value, list) and "ERROR" in value)
                   for strings in run["strings"].values() for value in strings.values())

    summary = {"releases": [first["rdkit"], last["rdkit"]],
               "n_molecules_with_double_bond_stereo": len(first["strings"]),
               "n_exceptions": {run["rdkit"]: n_exceptions(run) for run in (first, last)},
               "n_molecules_changed": n_molecules_changed,
               "n_strings_changed": n_strings_changed,
               "n_molecules_changed_only_by_exchanged_marks": {"mhfp6_strings": n_only_exchanged}}
    json.dump(summary, open(out_path, "w"), indent=1, sort_keys=True)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "--compare":
        compare(sys.argv[2], sys.argv[3], sys.argv[4])
    elif len(sys.argv) == 3:
        write_strings(sys.argv[1], sys.argv[2])
    else:
        sys.exit(__doc__)
