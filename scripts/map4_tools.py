"""Helpers shared by the scripts that compute MAP4 and MAP4C features.

Not run on its own. Imported by 03_generality.py and 03_trace_submol_change_map.py.
"""
import hashlib
import importlib.util
import sys
import types


def load_map4_calculator(map4_path):
    """A MAP4Calculator from MAP4's published source file, imported unmodified.

    MAP4 imports tmap for its MinHash step. No MinHash is computed here, so an empty
    stand-in for tmap is registered before the import.
    """
    tmap_stub = types.ModuleType("tmap")
    tmap_stub.Minhash = lambda dimensions: None
    sys.modules["tmap"] = tmap_stub
    spec = importlib.util.spec_from_file_location("map4", map4_path)
    map4 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(map4)
    return map4.MAP4Calculator()


def feature_hash(features):
    """A str of 16 hexadecimal characters, the start of the SHA-1 hash of the sorted feature
    strings (bytes). It does not depend on the order in which the features are given."""
    return hashlib.sha1(b"|".join(sorted(features))).hexdigest()[:16]
