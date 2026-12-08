"""Check whether a set of molecules still gets the fragment-SMILES features that were stored for it.

In the article: the reference-set check (Table 1).

Usage: python 18_check_reference.py write   SMI REFERENCE_GZ
       python 18_check_reference.py compare SMI REFERENCE_GZ [REPORT_JSON]

    SMI           one molecule per line: SMILES and an identifier, separated by a tab or a space
    REFERENCE_GZ  the stored features (gzip-compressed JSON), written by the first call
    REPORT_JSON   optional file for the full report of the second call

How to use it:

    1. In the environment that made the stored fingerprints (a library, an index, a model):
           python 18_check_reference.py write molecules.smi reference.json.gz
    2. In the environment about to be used:
           python 18_check_reference.py compare molecules.smi reference.json.gz report.json

Exit status of the second call: 0 if every feature set is the same, 1 if any differs, 2 if
the two runs cannot be compared (another molecule file, or another file format).

For every molecule the first call stores its canonical SMILES, its MHFP6 feature strings (mhfp,
shingling_from_mol at its defaults) and a hash of its MAP4C feature strings (mapchiral,
get_shingles with max_radius=2; left out if mapchiral is not installed). It also stores the
versions of RDKit, mhfp and mapchiral. Every molecule is rewritten as canonical SMILES by the
running RDKit before it is encoded. MAP4 is not covered.

The check says whether the features are the same as the stored ones. It does not say which of
two sets of features is correct. When they differ, the report describes how the MHFP6 strings
differ and tests one cause, the reimplementation of pathToSubmol in RDKit 2025.09.4.
docs/reference_check.md describes the report.

The code has four parts, in this order: 1. encode the molecules, 2. compare two records,
3. describe how the strings differ, 4. test the cause. Parts 1 and 2 are the check itself.

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6, mapchiral 0.0.7.
"""
import gzip
import hashlib
import json
import os
import re
import sys
import warnings

import rdkit
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fragment_builders import (fragment_from_earlier_function, fragment_without_stereochem_done,  # noqa: E402
                               mhfp_features_with)

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")

FILE_FORMAT = 1               # written into the reference file; a file of another format is not compared
MAPCHIRAL_MAX_RADIUS = 2
VERSION_KEYS = ("rdkit", "mhfp", "mapchiral", "python")
N_EXAMPLES = 5                # pairs of strings kept in the report for each way of differing
N_EXAMPLES_PRINTED = 2
N_IDS_LISTED = 50             # identifiers of molecules that the cause test does not restore
REFINEMENT_ROUNDS = 4         # rounds of neighbor refinement in graph_description()

# RDKit releases that the report names, as (year, month, patch).
PATHTOSUBMOL_REIMPLEMENTED = (2025, 9, 4)     # pull request 8811
DOUBLE_BOND_CHANGE_FIRST = (2026, 3, 1)       # new algorithm for double bonds in SMILES output
DOUBLE_BOND_CHANGE_LAST = (2026, 3, 3)


# ---------------------------------------------------------------------------------------------
# 1. Encode: the features of every molecule under the running environment
# ---------------------------------------------------------------------------------------------

def read_molecules(smi_path):
    """(SMILES, identifier) for every line of the file that has both."""
    molecules = []
    for line in open(smi_path).read().splitlines():
        fields = line.split()
        if len(fields) >= 2:
            molecules.append((fields[0], fields[1]))
    return molecules


def installed_version(package):
    """The version of an installed package, or None."""
    try:
        from importlib.metadata import version
        return version(package)
    except Exception:
        return None


def short_message(error):
    """The last line of an exception message, cut to 80 characters, or the name of the exception."""
    message = str(error).strip()
    return message.splitlines()[-1][:80] if message else type(error).__name__


def hash_of_features(features):
    """One short value for a set of feature strings: 16 hexadecimal characters of their SHA-1 hash."""
    as_bytes = [feature if isinstance(feature, bytes) else str(feature).encode() for feature in features]
    return hashlib.sha1(b"|".join(sorted(as_bytes))).hexdigest()[:16]


def encode(smi_path):
    """The record of the running environment: its versions and the features of every molecule."""
    from mhfp.encoder import MHFPEncoder
    try:
        from mapchiral import mapchiral
    except ImportError:
        mapchiral = None
    record = {"format": FILE_FORMAT, "rdkit": rdkit.__version__, "mhfp": installed_version("mhfp"),
              "mapchiral": installed_version("mapchiral") if mapchiral else None,
              "python": ".".join(str(part) for part in sys.version_info[:3]),
              "ids": [], "canonical_smiles": [], "input_is_canonical": [], "mhfp6": [],
              "mapc": [] if mapchiral else None, "errors": {}}
    for input_smiles, identifier in read_molecules(smi_path):
        mol = Chem.MolFromSmiles(input_smiles)
        if mol is None:
            record["errors"][identifier] = "RDKit does not parse the SMILES"
            continue
        # canonical input: the molecule is written by the running RDKit and parsed again
        canonical_smiles = Chem.MolToSmiles(mol)
        mol = Chem.MolFromSmiles(canonical_smiles)
        record["ids"].append(identifier)
        record["canonical_smiles"].append(canonical_smiles)
        record["input_is_canonical"].append(input_smiles == canonical_smiles)

        # MHFP6: the feature strings themselves. An exception is recorded, not hidden.
        try:
            features = MHFPEncoder.shingling_from_mol(mol)
            record["mhfp6"].append(sorted(feature.decode() if isinstance(feature, bytes) else str(feature)
                                          for feature in features))
        except Exception as error:
            record["mhfp6"].append(None)
            record["errors"][identifier] = f"mhfp: {short_message(error)}"

        # MAP4C: one hash of the feature strings
        if mapchiral:
            try:
                features = mapchiral.get_shingles(Chem.Mol(mol), MAPCHIRAL_MAX_RADIUS)
                record["mapc"].append(hash_of_features(features))
            except Exception as error:
                record["mapc"].append(None)
                record["errors"].setdefault(identifier, f"mapchiral: {short_message(error)}")
    return record


# ---------------------------------------------------------------------------------------------
# 2. Compare: the stored record (reference) against the record of the running environment
# ---------------------------------------------------------------------------------------------

def reason_not_comparable(reference, running):
    """Why the two records cannot be compared, or None if they can."""
    if reference.get("format") != FILE_FORMAT:
        return f"the reference has format {reference.get('format')}, this script writes {FILE_FORMAT}"
    if reference["ids"] != running["ids"]:
        return ("the molecules differ: the reference has "
                f"{len(reference['ids'])}, this run {len(running['ids'])}. Use the SMI file of the reference")
    return None


def compare(reference, running):
    """The report: how many molecules have other features than the stored ones, how, and why."""
    n_molecules = len(running["ids"])
    molecules = range(n_molecules)
    is_stereo_annotated = ["@" in smiles for smiles in running["canonical_smiles"]]
    has_double_bond_mark = ["/" in smiles or "\\" in smiles for smiles in running["canonical_smiles"]]

    report = {
        "reference": {key: reference.get(key) for key in VERSION_KEYS},
        "running": {key: running.get(key) for key in VERSION_KEYS},
        "n_molecules": n_molecules,
        "errors_running": running["errors"],
        "n_stereo_annotated": sum(is_stereo_annotated),
        "n_input_not_canonical": n_molecules - sum(running["input_is_canonical"]),
        "n_canonical_smiles_differ": sum(old != new for old, new in zip(reference["canonical_smiles"],
                                                                        running["canonical_smiles"])),
    }

    # MHFP6: the molecules whose feature strings differ
    differing = [i for i in molecules if reference["mhfp6"][i] != running["mhfp6"][i]]
    # those of them that were encoded in both environments, so that their strings can be examined
    examinable = [i for i in differing
                  if reference["mhfp6"][i] is not None and running["mhfp6"][i] is not None]
    how, examples = describe_differences(reference, running, examinable)
    report["mhfp6"] = {
        "n_differ": len(differing),
        "n_differ_stereo_annotated": sum(is_stereo_annotated[i] for i in differing),
        "n_differ_other": sum(not is_stereo_annotated[i] for i in differing),
        "n_differ_with_double_bond_mark": sum(has_double_bond_mark[i] for i in differing),
        "n_not_encoded": sum(running["mhfp6"][i] is None for i in molecules),
        "how": how,
        "examples": examples,
        "cause": cause_of_differences(reference, running, examinable, has_double_bond_mark),
    }

    # MAP4C: only the number of molecules whose hash differs
    if reference.get("mapc") is not None and running.get("mapc") is not None:
        differing_mapc = [i for i in molecules if reference["mapc"][i] != running["mapc"][i]]
        report["mapc"] = {
            "n_differ": len(differing_mapc),
            "n_differ_stereo_annotated": sum(is_stereo_annotated[i] for i in differing_mapc),
            "n_differ_other": sum(not is_stereo_annotated[i] for i in differing_mapc),
            "n_not_encoded": sum(running["mapc"][i] is None for i in molecules),
        }
    else:
        report["mapc"] = None

    report["identical"] = not differing and not (report["mapc"] or {}).get("n_differ")
    report["findings"] = findings(report)
    return report


# ---------------------------------------------------------------------------------------------
# 3. Describe: the least that has to be ignored for two sets of MHFP6 strings to agree
# ---------------------------------------------------------------------------------------------

CHIRAL_TAG = re.compile(r"\[([A-Za-z][a-z]?)@{1,2}(H\d?)?\]")      # [C@H], [C@@], [N@@H]: no charge, no isotope


def without_chiral_tags(feature):
    """The string with every chiral tag removed: [C@H] and [C@@] become C."""
    return CHIRAL_TAG.sub(r"\1", feature).replace("@", "")


def without_stereo_marks(feature):
    """The string without chiral tags and without the double-bond marks / and \\."""
    return without_chiral_tags(feature).replace("/", "").replace("\\", "")


def graph_description(feature):
    """A fragment string as a description of its graph that does not depend on the order
    in which the atoms are written or on stereochemistry: the sorted labels of its atoms
    after four rounds of neighbor refinement (element, aromaticity and charge of the
    atom, bond orders and labels of its neighbors). Fragment strings are often not valid
    molecules, so the string is parsed without sanitization, and RDKit's own canonical
    SMILES is not unique for such fragments. A string that cannot be parsed stands for
    itself. Equal descriptions mean the same atoms and bonds up to this refinement."""
    mol = Chem.MolFromSmiles(feature, sanitize=False)
    if mol is None:
        return without_stereo_marks(feature)
    labels = [(atom.GetAtomicNum(), atom.GetIsAromatic(), atom.GetFormalCharge()) for atom in mol.GetAtoms()]
    for _ in range(REFINEMENT_ROUNDS):
        refined = []
        for atom in mol.GetAtoms():
            neighbors = sorted((str(bond.GetBondType()), labels[bond.GetOtherAtomIdx(atom.GetIdx())])
                               for bond in atom.GetBonds())
            atom_and_neighbors = repr((labels[atom.GetIdx()], neighbors))
            refined.append(hashlib.sha1(atom_and_neighbors.encode()).hexdigest()[:12])
        labels = refined
    return " ".join(sorted(labels))


# Each way of differing, with the function that removes that difference from a string. They are
# tried in this order, and each function removes what the ones before it remove.
WAYS_OF_DIFFERING = (
    ("chiral tags only", without_chiral_tags),
    ("double-bond marks, with or without chiral tags", without_stereo_marks),
    ("the order in which the atoms of a fragment are written, with or without tags", graph_description),
)
DIFFER_OTHERWISE = "other ways (the fragments differ)"


def how_they_differ(reference_features, running_features):
    """The first way of differing that makes two feature sets agree, and one pair of strings to show."""
    only_in_reference = sorted(set(reference_features) - set(running_features))
    only_in_running = sorted(set(running_features) - set(reference_features))
    for position, (way, simplified) in enumerate(WAYS_OF_DIFFERING):
        if {simplified(s) for s in reference_features} != {simplified(s) for s in running_features}:
            continue
        # The pair to show: a string of each set that agree once simplified. A pair that an
        # earlier, smaller simplification already makes equal is shown only if there is no other.
        smaller_simplifications = [function for _, function in WAYS_OF_DIFFERING[:position]]
        first_pair = None
        for stored_string in only_in_reference:
            for new_string in only_in_running:
                if simplified(new_string) != simplified(stored_string):
                    continue
                first_pair = first_pair or [stored_string, new_string]
                if not any(smaller(stored_string) == smaller(new_string) for smaller in smaller_simplifications):
                    return way, [stored_string, new_string]
        return way, first_pair
    return DIFFER_OTHERWISE, None


def describe_differences(reference, running, examinable):
    """The number of molecules that differ in each way, and a few pairs of strings for each."""
    how, examples = {}, {}
    for i in examinable:
        way, pair = how_they_differ(reference["mhfp6"][i], running["mhfp6"][i])
        how[way] = how.get(way, 0) + 1
        if pair and len(examples.setdefault(way, [])) < N_EXAMPLES:
            examples[way].append({"id": running["ids"][i], "reference": pair[0], "running": pair[1]})
    return how, examples


# ---------------------------------------------------------------------------------------------
# 4. Test the cause: do the stored features come back when the fragments are built as before
#    RDKit 2025.09.4? This part is specific to that release.
# ---------------------------------------------------------------------------------------------

def cause_of_differences(reference, running, examinable, has_double_bond_mark):
    """Rebuild the MHFP6 features of the differing molecules in the running environment in two
    ways and count how many get their stored features back: with the _StereochemDone property
    removed from each fragment, and with each fragment built by a Python port of pathToSubmol as
    it was before pull request 8811. The test can only attribute a difference when the running
    RDKit is the later one."""
    n_restored_without_property = n_restored_by_port = 0
    not_restored = []
    for i in examinable:
        mol = Chem.MolFromSmiles(running["canonical_smiles"][i])
        stored_features = frozenset(reference["mhfp6"][i])
        without_property = mhfp_features_with(mol, fragment_without_stereochem_done) == stored_features
        # The port clears the property as well, so a molecule that the first variant restores
        # counts as restored by the port.
        by_port = without_property or mhfp_features_with(mol, fragment_from_earlier_function) == stored_features
        n_restored_without_property += without_property
        n_restored_by_port += by_port
        if not by_port:
            not_restored.append(i)
    return {"n_tested": len(examinable),
            "n_restored_by_removing_StereochemDone": n_restored_without_property,
            "n_restored_by_port_of_earlier_pathToSubmol": n_restored_by_port,
            "n_not_restored": len(not_restored),
            "n_not_restored_with_double_bond_mark": sum(has_double_bond_mark[i] for i in not_restored),
            "not_restored_ids": [running["ids"][i] for i in not_restored[:N_IDS_LISTED]]}


# ---------------------------------------------------------------------------------------------
# The report in words
# ---------------------------------------------------------------------------------------------

def release(version):
    """(2025, 9, 4) for '2025.09.4', so that RDKit versions can be ordered."""
    return tuple(int(number) for number in re.findall(r"\d+", version)[:3])


def findings(report):
    """Plain statements of what the comparison establishes, most specific first."""
    reference, running, mhfp6, mapc = report["reference"], report["running"], report["mhfp6"], report["mapc"]
    if report["identical"]:
        return [f"All feature sets are the same as in the reference (RDKit {reference['rdkit']} "
                f"and {running['rdkit']})."]
    statements = []

    # another version of a fingerprint package
    for package in ("mhfp", "mapchiral"):
        if reference[package] != running[package] and reference[package] and running[package]:
            statements.append(f"{package} differs between the two environments ({reference[package]} and "
                              f"{running[package]}). A difference in features may come from the package, and "
                              f"the test of the cause below does not separate the two.")

    # another canonical SMILES
    if report["n_canonical_smiles_differ"]:
        statements.append(f"RDKit's canonical SMILES differs for {report['n_canonical_smiles_differ']} molecules. "
                          f"Their features were computed from different input strings.")

    # MHFP6: how many differ, how, and what the cause test says
    if mhfp6["n_differ"]:
        cause = mhfp6["cause"]
        statements.append(f"MHFP6 features differ for {mhfp6['n_differ']} of {report['n_molecules']} molecules "
                          f"({mhfp6['n_differ_stereo_annotated']} stereo-annotated, {mhfp6['n_differ_other']} other).")
        for way, count in sorted(mhfp6["how"].items(), key=lambda item: -item[1]):
            statements.append(f"  {count} differ{'s' if count == 1 else ''} in {way}.")
        if cause["n_restored_by_port_of_earlier_pathToSubmol"]:
            statements.append(
                f"Cause: {cause['n_restored_by_port_of_earlier_pathToSubmol']} of {cause['n_tested']} are "
                f"restored when each fragment is built by a port of pathToSubmol as it was "
                f"before RDKit 2025.09.4 (pull request 8811), {cause['n_restored_by_removing_StereochemDone']} "
                f"of them by removing the _StereochemDone property from each fragment alone. "
                f"These differences come from the reimplementation of pathToSubmol in RDKit 2025.09.4.")
        if cause["n_not_restored"]:
            statement = f"{cause['n_not_restored']} of {cause['n_tested']} are not restored by either variant"
            reference_release, running_release = release(reference["rdkit"]), release(running["rdkit"])
            if running_release < PATHTOSUBMOL_REIMPLEMENTED <= reference_release:
                statement += (". The reference was written under the later RDKit, and the test can only "
                              "attribute a difference when the running RDKit is the later one. Write the "
                              "reference under the earlier release and compare under the later one")
            elif cause["n_not_restored_with_double_bond_mark"]:
                statement += (f"; {cause['n_not_restored_with_double_bond_mark']} of them carry a double-bond "
                              f"stereo mark")
                if reference_release < DOUBLE_BOND_CHANGE_LAST and running_release >= DOUBLE_BOND_CHANGE_FIRST:
                    statement += (". The RDKit 2026.03.1 release notes announce a new algorithm for "
                                  "canonicalizing double bonds in SMILES output, which was not tested here")
            statements.append(statement + ".")
        if mhfp6["n_not_encoded"]:
            statements.append(f"mhfp raises an exception for {mhfp6['n_not_encoded']} molecules in this environment.")

    # MAP4C
    if mapc and mapc["n_differ"]:
        statements.append(f"MAP4C features differ for {mapc['n_differ']} molecules "
                          f"({mapc['n_differ_stereo_annotated']} stereo-annotated, "
                          f"{mapc['n_differ_other']} other). Their cause was not tested.")

    if report["n_input_not_canonical"]:
        statements.append(f"{report['n_input_not_canonical']} SMILES of the input file are not RDKit's canonical "
                          f"SMILES. The features here were computed from canonical input.")
    statements.append("Fingerprints, indexes and models stored under the reference environment should be "
                      "recomputed before they are used with this one.")
    return statements


# ---------------------------------------------------------------------------------------------
# The two calls
# ---------------------------------------------------------------------------------------------

def main():
    if len(sys.argv) < 4 or sys.argv[1] not in ("write", "compare"):
        print(__doc__)
        return 2
    call, smi_path, reference_path = sys.argv[1:4]
    report_path = sys.argv[4] if len(sys.argv) > 4 else None
    running = encode(smi_path)

    if call == "write":
        with gzip.open(reference_path, "wt") as file:
            json.dump(running, file)
        print(f"{reference_path}: {len(running['ids'])} molecules, RDKit {running['rdkit']}, mhfp {running['mhfp']}, "
              f"mapchiral {running['mapchiral']}; {len(running['errors'])} not encoded")
        return 0

    with gzip.open(reference_path, "rt") as file:
        reference = json.load(file)
    problem = reason_not_comparable(reference, running)
    if problem:
        print(f"cannot compare: {problem}")
        return 2
    report = compare(reference, running)
    print(f"reference: RDKit {reference['rdkit']}, mhfp {reference['mhfp']}, mapchiral {reference['mapchiral']}")
    print(f"running:   RDKit {running['rdkit']}, mhfp {running['mhfp']}, mapchiral {running['mapchiral']}")
    for statement in report["findings"]:
        print(statement)
    for way, pairs in report["mhfp6"]["examples"].items():
        for example in pairs[:N_EXAMPLES_PRINTED]:
            print(f"  example ({way}): {example['id']}  {example['reference']}  ->  {example['running']}")
    if report_path:
        json.dump(report, open(report_path, "w"), indent=1, sort_keys=True)
    return 0 if report["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
