"""Can the atoms that carry a chiral tag in a fragment string be stereocenters of that fragment? One RDKit release.

In the article: the graph test, the check on the tag test (Table 1, Table S6).

Usage: python 15_tag_audit.py SMI OUT_JSON [N]

    SMI       chembl37_approved_smallmol.smi
    OUT_JSON  tag_audit_<release>.json
    N         optional: stop after the first N stereo-annotated molecules (for a quick test)

15_roundtrip_tags.py asks RDKit itself: a tag is unsupported when stereo perception with
cleaning removes it from the feature string parsed on its own. This script asks the same
question with a test that does not use RDKit's stereo perception. Every tagged atom gets one
class, from the molecular graph alone:

    A1   fewer than three neighbors
    A2   a carbon with three neighbors and no hydrogen (three substituents)
    B1   two neighbors can be exchanged by a symmetry of the fragment that keeps the atom in
         place; they are not just the two ring neighbors, and nothing with stereo is moved
    B2n  only the two ring neighbors can be exchanged, and no second ring atom on the mirror
         line has two different substituents (no ring cis/trans relation)
    B2p  as B2n, but such a second ring atom exists: a ring cis/trans center is possible
    Bs   two neighbors can be exchanged only by a symmetry that moves a tagged atom with three
         or more neighbors, or a double bond with a configuration: a pseudoasymmetric center
         is not excluded
    Ca   no symmetry as above, but one appears when the aromatic flag of the atoms is ignored
    Ch   ... when the hydrogen count of the atoms is ignored
    Cb   ... only when both are ignored
    D    no symmetry in any of these senses
    U    not decided (search limit reached, or the fragment is not connected)

A1, A2, B1 and B2n cannot be stereocenters of the fragment. B2p and D can. Bs is undecided.
Ca, Ch and Cb are the atoms whose neighbors differ only in an aromatic flag or a hydrogen
count that the fragment inherited from the parent molecule.

A symmetry is a mapping of the atoms onto themselves that keeps every bond and its type, and
every atom label: element, charge, isotope, aromatic flag and hydrogen count. Hydrogen counts
are read after UpdatePropertyCache(strict=False), as MolToSmiles computes them.

The count is made for every stereo-annotated census molecule (canonical SMILES contains '@'),
with canonical input, on the mhfp feature set (shingling_from_mol at its defaults). Each feature that
contains a chiral tag is parsed on its own without sanitization, as in 15_roundtrip_tags.py, and
every tagged atom is classed on the parsed string. The classes are tabulated against RDKit's
own verdict (tag removed or kept by AssignStereochemistry(cleanIt=True, force=True)). The
number of tagged features and of features with a removed tag equal n_tagged_features and
n_unsupported of roundtrip_tags_<release>.json.

A kept tag of class Ca, Ch or Cb is supported only by atom state that a neighboring atom
shows in its brackets. Two further entries under feature_strings follow these tags:

    kept_tags_inherited_only   n, and n_differing_atom_has_removed_tag: the kept tags of these
                               three classes, and those among them for which an atom that tells
                               the two neighbors apart carries a tag of its own that the
                               perception removes. Such a tag is kept only because a neighbor
                               is written in brackets with an unsupported tag, as the second
                               atom of [C@@H]([C@])(C)N, which would otherwise read as a methyl.
    molecule_ids               with_removed_tag and with_kept_tag_inherited_only: the census
                               molecules with at least one such tag, so that two releases can
                               be compared molecule by molecule

Pinned: Python 3.11, NumPy 1.26.4, mhfp 1.9.6. Apart from these and RDKit, the script imports
Python's standard library only.
"""
import collections
import json
import sys
import warnings

import rdkit
from mhfp.encoder import MHFPEncoder
from rdkit import Chem, RDLogger

warnings.simplefilter("ignore")
RDLogger.DisableLog("rdApp.*")
UNSPECIFIED = Chem.ChiralType.CHI_UNSPECIFIED
SEARCH_LIMIT = 20000
N_EXAMPLES = 8

CLASSES = {
    "A1": "fewer than three neighbors",
    "A2": "carbon with three neighbors and no hydrogen",
    "B1": "two neighbors exchangeable, not only a ring pair, no stereo moved",
    "B2n": "only the two ring neighbors exchangeable, no ring cis/trans partner",
    "B2p": "only the two ring neighbors exchangeable, ring cis/trans partner present",
    "Bs": "two neighbors exchangeable only by a symmetry that moves stereo",
    "Ca": "neighbors differ only in the aromatic flag",
    "Ch": "neighbors differ only in the hydrogen count",
    "Cb": "neighbors differ only in the aromatic flag and the hydrogen count together",
    "D": "no symmetry",
    "U": "not decided",
}
CANNOT = ("A1", "A2", "B1", "B2n")
INHERITED_ONLY = ("Ca", "Ch", "Cb")
CAN = ("B2p", "D")
# Label set under which the neighbors of an atom of each inherited-only class become exchangeable.
LEVEL_OF_INHERITED_ONLY = {"Ca": "no_aromatic", "Ch": "no_hydrogen", "Cb": "neither"}


class SearchLimit(Exception):
    """Raised when the symmetry search exceeds SEARCH_LIMIT steps."""


class Graph:
    """Labeled graph of a fragment, with the three label sets used for the classes."""

    def __init__(self, mol):
        self.n = mol.GetNumAtoms()
        self.neighbors = [dict() for _ in range(self.n)]
        for bond in mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            self.neighbors[i][j] = self.neighbors[j][i] = str(bond.GetBondType())
        base = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()]
        aromatic = [a.GetIsAromatic() for a in mol.GetAtoms()]
        self.hydrogens = [a.GetTotalNumHs() for a in mol.GetAtoms()]
        self.labels = {
            "strict": [base[i] + (aromatic[i], self.hydrogens[i]) for i in range(self.n)],
            "no_aromatic": [base[i] + (self.hydrogens[i],) for i in range(self.n)],
            "no_hydrogen": [base[i] + (aromatic[i],) for i in range(self.n)],
            "neither": base,
        }
        self.rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
        self.tagged = {a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != UNSPECIFIED}
        # Double bonds with a configuration: stereo set on the bond (a fragment), or a directional
        # single bond next to it (a parsed string, where bond stereo is not perceived yet).
        directional = (Chem.BondDir.ENDUPRIGHT, Chem.BondDir.ENDDOWNRIGHT)
        self.stereo_bonds = set()
        for bond in mol.GetBonds():
            if bond.GetBondType() != Chem.BondType.DOUBLE:
                continue
            ends = (bond.GetBeginAtom(), bond.GetEndAtom())
            if bond.GetStereo() != Chem.BondStereo.STEREONONE or \
                    any(b.GetBondDir() in directional for atom in ends for b in atom.GetBonds()):
                self.stereo_bonds.add(frozenset((bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())))
        self.atomic_num = [b[0] for b in base]

    def symmetry(self, forced, level="strict"):
        """Return a symmetry (dict atom -> atom) that extends the forced pairs, or None.

        The search is a depth-first extension over the atoms in breadth-first order from the
        forced ones. An atom is mapped onto itself first where that is possible, so that the
        symmetry found moves as few atoms as it can.
        """
        labels, neighbors = self.labels[level], self.neighbors
        mapping = dict(forced)
        used = set(mapping.values())
        if len(used) != len(mapping):
            return None
        for x, y in mapping.items():
            if labels[x] != labels[y] or len(neighbors[x]) != len(neighbors[y]):
                return None
            for neighbor, bond in neighbors[x].items():
                if neighbor in mapping and neighbors[y].get(mapping[neighbor]) != bond:
                    return None
        order, seen, queue = [], set(mapping), list(mapping)
        while queue:
            x = queue.pop(0)
            for neighbor in sorted(neighbors[x]):
                if neighbor not in seen:
                    seen.add(neighbor)
                    order.append(neighbor)
                    queue.append(neighbor)
        if len(seen) != self.n:
            raise SearchLimit("not connected")
        steps = [0]

        def extend(k):
            if k == len(order):
                return True
            steps[0] += 1
            if steps[0] > SEARCH_LIMIT:
                raise SearchLimit("limit")
            x = order[k]
            mapped = [neighbor for neighbor in neighbors[x] if neighbor in mapping]
            candidates = [y for y in neighbors[mapping[mapped[0]]]
                          if y not in used and labels[y] == labels[x] and len(neighbors[y]) == len(neighbors[x])]
            candidates.sort(key=lambda y: (y != x, y))
            for y in candidates:
                if all(neighbors[y].get(mapping[neighbor]) == neighbors[x][neighbor] for neighbor in mapped):
                    mapping[x] = y
                    used.add(y)
                    if extend(k + 1):
                        return True
                    del mapping[x]
                    used.discard(y)
            return False

        return mapping if extend(0) else None

    def exchanges(self, center, level):
        """Symmetries that keep the center and move one of its neighbors onto another."""
        found = []
        neighbors = sorted(self.neighbors[center])
        for u in neighbors:
            for v in neighbors:
                if u != v:
                    mapping = self.symmetry({center: center, u: v}, level)
                    if mapping is not None:
                        found.append((u, v, mapping))
        return found

    def moves_stereo(self, mapping, center):
        for x, y in mapping.items():
            if x != y and x != center and x in self.tagged and len(self.neighbors[x]) >= 3:
                return True
        for bond in self.stereo_bonds:
            if frozenset(mapping[x] for x in bond) != bond:
                return True
        return False

    def two_different_substituents(self, atom, mapping, center):
        """True if the atom has exactly two substituents that mapping keeps in place and that differ."""
        fixed = [neighbor for neighbor in self.neighbors[atom] if mapping[neighbor] == neighbor]
        n_h = self.hydrogens[atom]
        if len(fixed) + n_h != 2 or n_h == 2:
            return False
        if n_h == 1:
            return True
        forced = {center: center, atom: atom, fixed[0]: fixed[1]}
        if len(set(forced.values())) != len(forced):
            return False
        return self.symmetry(forced, "strict") is None

    def classify(self, center):
        degree = len(self.neighbors[center])
        if degree < 3:
            return "A1"
        if self.atomic_num[center] == 6 and degree + self.hydrogens[center] < 4:
            return "A2"
        try:
            found = self.exchanges(center, "strict")
            if found:
                in_ring = [any(center in r and u in r and v in r for r in self.rings) for u, v, _ in found]
                clean = [not self.moves_stereo(mapping, center) for _, _, mapping in found]
                if any(c and not r for r, c in zip(in_ring, clean)):
                    return "B1"
                ring_only = [mapping for (_, _, mapping), r, c in zip(found, in_ring, clean) if r and c]
                if not ring_only:
                    return "Bs"
                for mapping in ring_only:
                    if not self.two_different_substituents(center, mapping, center):
                        continue
                    for partner in range(self.n):
                        if partner != center and mapping[partner] == partner \
                                and any(center in r and partner in r for r in self.rings) \
                                and self.two_different_substituents(partner, mapping, center):
                            return "B2p"
                return "B2n"
            if self.exchanges(center, "no_aromatic"):
                return "Ca"
            if self.exchanges(center, "no_hydrogen"):
                return "Ch"
            if self.exchanges(center, "neither"):
                return "Cb"
            return "D"
        except SearchLimit:
            return "U"


def differing_atom_has_removed_tag(graph, center, code, removed_tags):
    """True if an atom that tells two neighbors of the center apart carries a removed tag.

    The center is of class Ca, Ch or Cb: two of its neighbors can be exchanged once the aromatic
    flag, the hydrogen count or both are ignored. The atoms whose full label differs from that
    of their image are the ones that tell the two neighbors apart.
    """
    for _, _, mapping in graph.exchanges(center, LEVEL_OF_INHERITED_ONLY[code]):
        if any(x in removed_tags and graph.labels["strict"][x] != graph.labels["strict"][y]
               for x, y in mapping.items()):
            return True
    return False


def prepared(mol):
    """Copy with hydrogen counts and rings computed, as the classes read them."""
    prepared_mol = Chem.Mol(mol)
    prepared_mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(prepared_mol)
    return prepared_mol


def group_of(code):
    return "cannot" if code in CANNOT else "inherited_only" if code in INHERITED_ONLY else \
        "can" if code in CAN else "undecided"


def new_tally():
    return {"n": 0, "by_class": collections.Counter(), "molecules_by_class": collections.defaultdict(set)}


def count(tally, code, chembl_id):
    tally["n"] += 1
    tally["by_class"][code] += 1
    tally["molecules_by_class"][code].add(chembl_id)


def finished(tally):
    by_class = {code: tally["by_class"].get(code, 0) for code in CLASSES}
    by_group = collections.Counter()
    molecules = collections.defaultdict(set)
    for code, n in by_class.items():
        by_group[group_of(code)] += n
        molecules[group_of(code)] |= tally["molecules_by_class"].get(code, set())
    groups = ("cannot", "inherited_only", "can", "undecided")
    return {
        "n": tally["n"],
        "by_class": by_class,
        "by_group": {g: by_group.get(g, 0) for g in groups},
        "pct_by_group": {g: round(100 * by_group.get(g, 0) / tally["n"], 2) if tally["n"] else None for g in groups},
        "n_molecules_by_class": {code: len(tally["molecules_by_class"].get(code, ())) for code in CLASSES},
        "n_molecules_by_group": {g: len(molecules.get(g, ())) for g in groups},
    }


def main():
    smi_path, out_path = sys.argv[1:3]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else None

    feature_counts = {"n_tagged_features": 0, "n_unparsed": 0, "n_features_with_removed_tag": 0,
            "features_with_removed_tag": collections.Counter()}
    removed = new_tally()
    kept = new_tally()
    feature_examples = collections.defaultdict(list)
    kept_inherited_only = {"n": 0, "n_differing_atom_has_removed_tag": 0}
    molecule_ids = {"with_removed_tag": set(), "with_kept_tag_inherited_only": set()}

    n_molecules = 0
    for line in open(smi_path).read().splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        mol = Chem.MolFromSmiles(fields[0])
        if mol is None:
            continue
        canonical_smiles = Chem.MolToSmiles(mol)
        if "@" not in canonical_smiles:
            continue
        chembl_id = fields[1] if len(fields) > 1 else canonical_smiles
        n_molecules += 1

        # mhfp feature strings, parsed on their own
        mol = Chem.MolFromSmiles(canonical_smiles)
        for feature in sorted({s.decode() for s in MHFPEncoder.shingling_from_mol(mol)}):
            if "@" not in feature:
                continue
            feature_counts["n_tagged_features"] += 1
            parsed = Chem.MolFromSmiles(feature, sanitize=False)
            if parsed is None:
                feature_counts["n_unparsed"] += 1
                continue
            prepared_mol = prepared(parsed)
            tagged_before = {a.GetIdx() for a in prepared_mol.GetAtoms() if a.GetChiralTag() != UNSPECIFIED}
            graph = Graph(prepared_mol)
            perceived = Chem.Mol(prepared_mol)
            Chem.AssignStereochemistry(perceived, cleanIt=True, force=True)
            tagged_after = {a.GetIdx() for a in perceived.GetAtoms() if a.GetChiralTag() != UNSPECIFIED}
            codes = set()
            for i in sorted(tagged_before - tagged_after):
                code = graph.classify(i)
                codes.add(code)
                count(removed, code, chembl_id)
                molecule_ids["with_removed_tag"].add(chembl_id)
                if group_of(code) != "cannot" and len(feature_examples["removed_" + code]) < N_EXAMPLES \
                        and (chembl_id, feature) not in feature_examples["removed_" + code]:
                    feature_examples["removed_" + code].append((chembl_id, feature))
            for i in sorted(tagged_after):
                code = graph.classify(i)
                count(kept, code, chembl_id)
                if code in INHERITED_ONLY:
                    kept_inherited_only["n"] += 1
                    kept_inherited_only["n_differing_atom_has_removed_tag"] += differing_atom_has_removed_tag(
                        graph, i, code, tagged_before - tagged_after)
                    molecule_ids["with_kept_tag_inherited_only"].add(chembl_id)
                if group_of(code) == "cannot" and len(feature_examples["kept_" + code]) < N_EXAMPLES \
                        and (chembl_id, feature) not in feature_examples["kept_" + code]:
                    feature_examples["kept_" + code].append((chembl_id, feature))
            if len(tagged_after) < len(tagged_before):
                feature_counts["n_features_with_removed_tag"] += 1
                groups = {group_of(c) for c in codes}
                key = "only_atoms_that_cannot_be_stereocenters" if groups == {"cannot"} else "some_atom_in_another_group"
                feature_counts["features_with_removed_tag"][key] += 1
        if limit and n_molecules >= limit:
            break

    feature_counts["features_with_removed_tag"] = dict(sorted(feature_counts["features_with_removed_tag"].items()))
    out = {
        "rdkit": rdkit.__version__,
        "n_molecules": n_molecules,
        "classes": CLASSES,
        "groups": {"cannot": list(CANNOT), "inherited_only": list(INHERITED_ONLY), "can": list(CAN),
                   "undecided": ["Bs", "U"]},
        "feature_strings": dict(feature_counts, tags_removed_by_perception=finished(removed),
                                tags_kept_by_perception=finished(kept),
                                kept_tags_inherited_only=kept_inherited_only,
                                molecule_ids={k: sorted(v) for k, v in molecule_ids.items()},
                                examples={k: v for k, v in sorted(feature_examples.items())}),
    }
    json.dump(out, open(out_path, "w"), indent=1, sort_keys=True)
    brief = {
        "rdkit": out["rdkit"], "n_molecules": n_molecules,
        "feature_strings": {k: feature_counts[k] for k in ("n_tagged_features", "n_unparsed", "n_features_with_removed_tag",
                                                 "features_with_removed_tag")},
        "tags_removed_by_perception": {k: out["feature_strings"]["tags_removed_by_perception"][k]
                                       for k in ("n", "by_class", "pct_by_group", "n_molecules_by_group")},
        "tags_kept_by_perception": {k: out["feature_strings"]["tags_kept_by_perception"][k]
                                    for k in ("n", "by_class", "pct_by_group")},
    }
    print(json.dumps(brief, sort_keys=True))


if __name__ == "__main__":
    main()
