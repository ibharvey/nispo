"""The release gates equate Kekule forms of one mancude ring system and nothing else."""

import importlib.util
from pathlib import Path

import pytest
from rdkit import Chem

_TOOL = Path(__file__).resolve().parents[2] / "tools" / "check_release_acceptance.py"


@pytest.fixture(scope="module")
def same_graph():
    spec = importlib.util.spec_from_file_location("check_release_acceptance", _TOOL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return lambda a, b: module.same_graph(Chem.MolFromSmiles(a), Chem.MolFromSmiles(b))


@pytest.mark.parametrize("first, second, expected", [
    ("CC1=CC2=CC=CC2=N1", "CC1=NC2=CC=CC2=C1", True),
    ("CC1=CC=C2C1=CC=C2", "CC1=C2C=CC=C2C=C1", True),
    ("N1=CC=C2C1=CC=C2", "C1=CC2=CC=NC2=C1", True),
    ("CC1=CC=C2C1=CC=C2", "CC1=CC2=CC=CC2=C1", False),   # another position
    ("N1=CC=C2C1=CC=C2", "C1=NC=C2C1=CC=C2", False),     # another nitrogen locant
    ("C1C=CC2=C1CC=C2", "C1C=CC2=C1C=CC2", False),       # indicated hydrogen
    ("C1C=CC=CC1", "C1C=CCC=C1", False),                 # isolated double bonds
    ("C=C1C=CC=C1", "CC1=CC=CC1", False),
    ("C/C=C/C1=CC2=CC=CC2=C1", "C/C=C\\C1=CC2=CC=CC2=C1", False),
])
def test_only_kekule_forms_of_a_conjugated_ring_system_are_equated(same_graph, first, second, expected):
    assert same_graph(first, second) is expected
    assert same_graph(second, first) is expected
