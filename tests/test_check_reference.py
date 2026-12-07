"""Tests of scripts/18_check_reference.py, the reference-set check.

Usage, from the repository root:

    build/env_test/bin/python -m pytest tests -v

The script needs RDKit and mhfp, so each test runs it as a command, with the interpreter
of a pinned environment: build/env_<release>/bin/python, made by run_all.sh from
environments/env_<release>.txt. pytest runs in an environment of its own
(environments/env_test.txt) and imports neither RDKit nor the script. Set MHFP_ENV_DIR to
use environments in another folder than build/.

A missing environment fails the test. It does not skip it, so that a run without failures
means that the check was exercised under all three releases.

What is tested, on the twelve molecules of tests/data/reference_set.smi:

    interface       usage message, exit status 0, 1 and 2, the content of the reference
                    file and of the report
    same release    a reference compared under the release that wrote it is identical
    detection       one change made by hand to a stored reference is found and classed
                    (chiral tags only, double-bond marks, atom order, other), for MHFP6
                    and for MAP4C. These tests do not depend on a difference between
                    RDKit releases
    across releases the molecules whose features change from RDKit 2025.09.3 to 2025.09.4
                    and to 2026.09.2, the cause that the check reports, and the feature
                    strings of dexamphetamine in Figure 1 of the article

The expected values across releases hold for the pinned versions (mhfp 1.9.6, mapchiral
0.0.7) and are those of a run on 2026-11-23.
"""
import gzip
import json
import os
import shutil
import subprocess

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "scripts", "18_check_reference.py")
SMI = os.path.join(ROOT, "tests", "data", "reference_set.smi")
ENV_DIR = os.environ.get("MHFP_ENV_DIR", os.path.join(ROOT, "build"))

OLD, NEW, CURRENT = "2025.9.3", "2025.9.4", "2026.9.2"
RELEASES = (OLD, NEW, CURRENT)

# stereo-annotated and other molecules whose MHFP6 features change at 2025.09.4
CHANGED_STEREO = {"dexamphetamine", "levamphetamine", "nicotine", "alanine"}
CHANGED_OTHER = {"menadione"}
# the molecule with a double-bond stereo mark, which also differs under 2026.09.2
DOUBLE_BOND = "cinnamic_acid"

TAGS_ONLY = "chiral tags only"
MARKS = "double-bond marks, with or without chiral tags"
ORDER = "the order in which the atoms of a fragment are written, with or without tags"
OTHER = "other ways (the fragments differ)"


# --------------------------------------------------------------------------- #
#  running the script
# --------------------------------------------------------------------------- #

def python_of(release):
    path = os.path.join(ENV_DIR, f"env_{release}", "bin", "python")
    if not os.path.exists(path):
        pytest.fail(
            f"no environment for RDKit {release} at {path}. Make it from the repository root:\n"
            f"  uv venv -p 3.11.15 build/env_{release}\n"
            f"  uv pip install --python build/env_{release}/bin/python --no-deps "
            f"-r environments/env_{release}.txt", pytrace=False)
    return path


def check(release, *args):
    """Run 18_check_reference.py under one release. Returns the finished process."""
    return subprocess.run([python_of(release), SCRIPT, *[str(a) for a in args]],
                          capture_output=True, text=True, cwd=ROOT)


def load(path):
    with gzip.open(path, "rt") as fh:
        return json.load(fh)


def dump(record, path):
    with gzip.open(path, "wt") as fh:
        json.dump(record, fh)


def names():
    return [line.split()[1] for line in open(SMI).read().splitlines() if line.strip()]


@pytest.fixture(scope="session")
def references(tmp_path_factory):
    """One reference file per release, written once for the session."""
    folder = tmp_path_factory.mktemp("references")
    out = {}
    for release in RELEASES:
        path = folder / f"reference_{release}.json.gz"
        done = check(release, "write", SMI, path)
        assert done.returncode == 0, done.stdout + done.stderr
        out[release] = path
    return out


def compare(release, reference, tmp_path, smi=SMI):
    """Compare under one release. Returns (exit status, printed text, report or None)."""
    report = tmp_path / "report.json"
    if report.exists():
        report.unlink()
    done = check(release, "compare", smi, reference, report)
    return done.returncode, done.stdout + done.stderr, (json.load(open(report)) if report.exists() else None)


def changed_copy(references, tmp_path, change):
    """A copy of the 2025.09.3 reference with one change made by change(record)."""
    record = load(references[OLD])
    change(record)
    path = tmp_path / "changed.json.gz"
    dump(record, path)
    return path


def replace_feature(record, name, old, new):
    features = record["mhfp6"][record["ids"].index(name)]
    assert old in features and new not in features, f"{name}: the test needs {old!r} and not {new!r}"
    features[features.index(old)] = new


# --------------------------------------------------------------------------- #
#  interface
# --------------------------------------------------------------------------- #

def test_without_arguments_prints_usage_and_exits_2():
    done = check(OLD)
    assert done.returncode == 2
    assert "Usage: python 18_check_reference.py write" in done.stdout


def test_unknown_mode_exits_2(tmp_path):
    assert check(OLD, "update", SMI, tmp_path / "x.json.gz").returncode == 2


@pytest.mark.parametrize("release, rdkit", [(OLD, "2025.09.3"), (NEW, "2025.09.4"), (CURRENT, "2026.09.2")])
def test_reference_records_versions_and_every_molecule(references, release, rdkit):
    record = load(references[release])
    assert record["format"] == 1
    assert record["rdkit"] == rdkit
    assert record["mhfp"] == "1.9.6"
    assert record["mapchiral"] == "0.0.7"
    assert record["python"].startswith("3.11.")
    assert record["ids"] == names() and len(record["ids"]) == 12
    assert record["errors"] == {}
    assert all(record["input_is_canonical"])
    for features in record["mhfp6"]:
        assert features and features == sorted(features) and all(isinstance(s, str) for s in features)
    assert all(isinstance(d, str) and len(d) == 16 for d in record["mapc"])


def test_writing_twice_gives_the_same_record(references, tmp_path):
    again = tmp_path / "again.json.gz"
    assert check(OLD, "write", SMI, again).returncode == 0
    assert load(again) == load(references[OLD])


def test_report_names_both_environments(references, tmp_path):
    status, text, report = compare(NEW, references[OLD], tmp_path)
    assert report["reference"]["rdkit"] == "2025.09.3"
    assert report["running"]["rdkit"] == "2025.09.4"
    assert "reference: RDKit 2025.09.3, mhfp 1.9.6, mapchiral 0.0.7" in text
    assert "running:   RDKit 2025.09.4, mhfp 1.9.6, mapchiral 0.0.7" in text
    assert report["n_molecules"] == 12 and report["n_stereo_annotated"] == 4


def test_unparsed_smiles_is_recorded_and_not_hidden(tmp_path):
    smi = tmp_path / "with_error.smi"
    smi.write_text(open(SMI).read() + "C1CC\tbroken_ring\n")
    reference = tmp_path / "reference.json.gz"
    done = check(OLD, "write", smi, reference)
    assert done.returncode == 0 and "1 not encoded" in done.stdout
    record = load(reference)
    assert record["errors"] == {"broken_ring": "RDKit does not parse the SMILES"}
    assert "broken_ring" not in record["ids"] and len(record["ids"]) == 12
    status, text, report = compare(OLD, reference, tmp_path, smi=smi)
    assert status == 0 and report["errors_running"] == record["errors"]


# --------------------------------------------------------------------------- #
#  the same release
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("release", RELEASES)
def test_same_release_is_identical(references, tmp_path, release):
    status, text, report = compare(release, references[release], tmp_path)
    assert status == 0
    assert report["identical"] is True
    assert report["mhfp6"]["n_differ"] == 0 and report["mapc"]["n_differ"] == 0
    assert report["mhfp6"]["cause"]["n_tested"] == 0
    assert len(report["findings"]) == 1 and report["findings"][0].startswith("All feature sets are the same")


# --------------------------------------------------------------------------- #
#  detection of one change made to the stored reference
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("name, old, new, level, stereo", [
    ("dexamphetamine", "C[C@H](N)Cc", "C[C@@H](N)Cc", TAGS_ONLY, True),
    ("cinnamic_acid", None, None, MARKS, False),          # the strings are chosen in the test
    ("ethanol", "C(C)O", "C(O)C", ORDER, False),
    ("ethanol", "CCO", "CCN", OTHER, False),
])
def test_one_changed_feature_is_found_and_classed(references, tmp_path, name, old, new, level, stereo):
    if level == MARKS:
        features = load(references[OLD])["mhfp6"][names().index(name)]
        old = next(s for s in features if "/" in s or "\\" in s)
        new = old.translate(str.maketrans("/\\", "\\/"))
    reference = changed_copy(references, tmp_path, lambda r: replace_feature(r, name, old, new))
    status, text, report = compare(OLD, reference, tmp_path)
    m = report["mhfp6"]
    assert status == 1 and report["identical"] is False
    assert m["n_differ"] == 1
    assert (m["n_differ_stereo_annotated"], m["n_differ_other"]) == ((1, 0) if stereo else (0, 1))
    assert m["how"] == {level: 1}
    if level != OTHER:
        assert m["examples"][level] == [{"id": name, "reference": new, "running": old}]
    # the change was made by hand, so neither variant of the fragment function restores it
    assert m["cause"]["n_tested"] == 1 and m["cause"]["n_not_restored"] == 1
    assert m["cause"]["not_restored_ids"] == [name]
    assert report["mapc"]["n_differ"] == 0
    assert "MHFP6 features differ for 1 of 12 molecules" in text


def test_changed_map4c_feature_hash_is_found(references, tmp_path):
    def change(record):
        record["mapc"][record["ids"].index("hexane")] = "0" * 16
    status, text, report = compare(OLD, changed_copy(references, tmp_path, change), tmp_path)
    assert status == 1 and report["identical"] is False
    assert report["mhfp6"]["n_differ"] == 0
    assert report["mapc"] == {"n_differ": 1, "n_differ_stereo_annotated": 0, "n_differ_other": 1, "n_not_encoded": 0}
    assert "MAP4C features differ for 1 molecules" in text


def test_extra_stored_feature_is_found(references, tmp_path):
    def change(record):
        record["mhfp6"][record["ids"].index("benzene")].append("zz")
    status, text, report = compare(OLD, changed_copy(references, tmp_path, change), tmp_path)
    assert status == 1 and report["mhfp6"]["n_differ"] == 1


# --------------------------------------------------------------------------- #
#  runs that cannot be compared
# --------------------------------------------------------------------------- #

def test_other_molecule_file_exits_2(references, tmp_path):
    smi = tmp_path / "shorter.smi"
    smi.write_text("\n".join(open(SMI).read().splitlines()[:-1]) + "\n")
    status, text, report = compare(OLD, references[OLD], tmp_path, smi=smi)
    assert status == 2 and report is None
    assert "cannot compare: the molecules differ: the reference has 12, this run 11" in text


def test_other_file_format_exits_2(references, tmp_path):
    def change(record):
        record["format"] = 0
    status, text, report = compare(OLD, changed_copy(references, tmp_path, change), tmp_path)
    assert status == 2 and report is None
    assert "cannot compare: the reference has format 0" in text


# --------------------------------------------------------------------------- #
#  across RDKit releases
# --------------------------------------------------------------------------- #

def changed_between(references, a, b):
    ra, rb = load(references[a]), load(references[b])
    return {n for n, x, y in zip(ra["ids"], ra["mhfp6"], rb["mhfp6"]) if x != y}


def test_molecules_that_change_at_2025_09_4(references):
    assert changed_between(references, OLD, NEW) == CHANGED_STEREO | CHANGED_OTHER


def test_molecules_that_differ_under_2026_09_2(references):
    assert changed_between(references, OLD, CURRENT) == CHANGED_STEREO | CHANGED_OTHER | {DOUBLE_BOND}
    assert changed_between(references, NEW, CURRENT) == {DOUBLE_BOND}


def test_dexamphetamine_strings_of_figure_1(references):
    """Figure 1(a) of the article: the feature of the stereocenter at radius 1 and of the methyl carbon."""
    old, new = load(references[OLD]), load(references[NEW])
    i = names().index("dexamphetamine")
    before, after = set(old["mhfp6"][i]), set(new["mhfp6"][i])
    assert {"C(C)(C)N", "CC", "CC(C)N"} <= before and not {"C(C)(C)N", "CC(C)N"} & after
    assert {"[C@H](C)(C)N", "C[C@H]", "C[C@@H](C)N"} <= after and not {"[C@H](C)(C)N", "C[C@H]"} & before
    assert len(before) == 21 and len(before - after) == 8


def test_change_at_2025_09_4_is_reported_with_its_cause(references, tmp_path):
    status, text, report = compare(NEW, references[OLD], tmp_path)
    m = report["mhfp6"]
    assert status == 1 and report["identical"] is False
    assert (m["n_differ"], m["n_differ_stereo_annotated"], m["n_differ_other"]) == (5, 4, 1)
    assert m["how"] == {TAGS_ONLY: 3, ORDER: 2}
    assert m["cause"] == {"n_tested": 5, "n_restored_by_removing_StereochemDone": 4,
                          "n_restored_by_port_of_earlier_pathToSubmol": 5, "n_not_restored": 0,
                          "n_not_restored_with_double_bond_mark": 0, "not_restored_ids": []}
    assert report["mapc"] == {"n_differ": 4, "n_differ_stereo_annotated": 3, "n_differ_other": 1, "n_not_encoded": 0}
    assert report["n_canonical_smiles_differ"] == 0 and report["n_input_not_canonical"] == 0
    assert "5 of 5 are restored when each fragment is built by a port of pathToSubmol" in text
    assert "should be recomputed" in text


def test_2026_09_2_is_reported_with_the_double_bond_molecule_unexplained(references, tmp_path):
    status, text, report = compare(CURRENT, references[OLD], tmp_path)
    m = report["mhfp6"]
    assert status == 1
    assert (m["n_differ"], m["n_differ_stereo_annotated"], m["n_differ_other"]) == (6, 4, 2)
    assert m["n_differ_with_double_bond_mark"] == 1
    assert m["how"] == {TAGS_ONLY: 3, ORDER: 2, MARKS: 1}
    assert m["cause"]["n_restored_by_port_of_earlier_pathToSubmol"] == 5
    assert m["cause"]["n_restored_by_removing_StereochemDone"] == 4
    assert m["cause"]["not_restored_ids"] == [DOUBLE_BOND]
    assert m["cause"]["n_not_restored_with_double_bond_mark"] == 1
    assert "1 of them carry a double-bond stereo mark" in text


def test_reference_from_the_later_release_is_not_attributed(references, tmp_path):
    """Compared the wrong way round, the check finds the difference and says that it cannot attribute it."""
    status, text, report = compare(OLD, references[NEW], tmp_path)
    m = report["mhfp6"]
    assert status == 1 and m["n_differ"] == 5
    assert m["cause"]["n_restored_by_port_of_earlier_pathToSubmol"] == 0 and m["cause"]["n_not_restored"] == 5
    assert "The reference was written under the later RDKit" in text


def test_check_does_not_change_its_inputs(references, tmp_path):
    smi = tmp_path / "copy.smi"
    shutil.copy(SMI, smi)
    before = (open(smi, "rb").read(), open(references[OLD], "rb").read())
    compare(NEW, references[OLD], tmp_path, smi=smi)
    assert (open(smi, "rb").read(), open(references[OLD], "rb").read()) == before
