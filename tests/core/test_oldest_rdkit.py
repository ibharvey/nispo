"""Sulfur esters must be recognised on the oldest supported RDKit, which lacks the newer valence calls."""

import pytest
from rdkit import Chem

from nispo.sulfur_ester_methods import sulfur_ester_frontier


@pytest.mark.parametrize("smiles", ["CCOS(=O)(=O)CC", "COS(=O)CCC", "CCCOS(=O)(=O)c1ccccc1"])
def test_plain_sulfur_esters_are_complete(smiles):
    assert sulfur_ester_frontier(Chem.MolFromSmiles(smiles), Chem).disposition == "complete"
