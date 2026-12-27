"""P-101.2: stereoparents imply their configuration and take alpha and beta.

Full mode cites CIP descriptors for every centre (P-91.3). A semisystematic
parent beside a full set of them would state its own configuration twice, so
steroids and beta-lactam antibiotics take the name of the same constitution
without configurations: a fusion name (P-52.2.4) or a von Baeyer name.
"""
from __future__ import annotations

from functools import lru_cache

_GONANE = 'C1CCC2C(C1)CCC1C2CCC2CCCC12'
_LACTAMS = frozenset({'cepham', 'cephem', 'ceph-2-em', 'ceph-3-em', 'penam', 'penem', 'pen-2-em', '1-carbapen-1-em'})


@lru_cache(maxsize=None)
def _steroid_name(name, smiles):
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    skeleton = Chem.RWMol(mol)
    for bond in skeleton.GetBonds():
        bond.SetBondType(Chem.BondType.SINGLE)
        bond.SetIsAromatic(False)
    for atom in skeleton.GetAtoms():
        atom.SetIsAromatic(False)
    return skeleton.HasSubstructMatch(Chem.MolFromSmiles(_GONANE))


def is_named_by_fusion(template):
    """A stereoparent record that full mode replaces by a name of the constitution."""
    from .output_typography import inside_naming
    if template.get('source_file') != 'naturalProducts.xml' or not inside_naming():
        return False
    if template['name'] in _LACTAMS:
        return True
    known = template.get('_steroid')
    if known is None:
        from rdkit import Chem
        known = _steroid_name(template['name'], Chem.MolToSmiles(template['mol'], isomericSmiles=False))
        template['_steroid'] = known
    return known
