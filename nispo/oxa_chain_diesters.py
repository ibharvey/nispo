"""P-51.4.1/P-65.6.3.3.4: diesters whose chain has four or more oxygen atoms.

An unbranched chain between two terminal ester groups that is interrupted by
at least four single oxygen atoms is a replacement parent. Ester linkages
inside it are cited as oxa and oxo.
"""
from __future__ import annotations

from .constants import MULT
from .formatting import prefix_alphabetization_key
from .modified_acid_names import arm_text
from .naming_methods import MethodDecision

RULE = 'P-51.4.1/P-65.6.3.3.4'


def oxa_chain_diester_decision(mol, Chem):
    count = mol.GetNumAtoms()
    if not 16 <= count <= 120 or mol.GetRingInfo().NumRings() or mol.GetNumBonds() != count - 1:
        return None
    if any(a.GetAtomicNum() not in {6, 8} or a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons()
           or a.GetTotalValence() != (4 if a.GetAtomicNum() == 6 else 2) for a in mol.GetAtoms()):
        return None
    if any(b.GetBondTypeAsDouble() not in {1.0, 2.0} for b in mol.GetBonds()):
        return None
    oxo = {a.GetIdx(): a.GetNeighbors()[0].GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 8
           and a.GetDegree() == 1 and not a.GetTotalNumHs()}
    double = [b for b in mol.GetBonds() if b.GetBondTypeAsDouble() == 2]
    if len(double) != len(oxo) or not oxo:
        return None
    # Apart from the oxo groups the molecule has to be one chain.
    core = [a for a in mol.GetAtoms() if a.GetIdx() not in oxo]
    ends = [a for a in core if sum(n.GetIdx() not in oxo for n in a.GetNeighbors()) == 1]
    if len(ends) != 2 or any(a.GetAtomicNum() != 6 for a in ends) or len(core) + len(oxo) != count:
        return None
    path = list(Chem.GetShortestPath(mol, ends[0].GetIdx(), ends[1].GetIdx()))
    if len(path) != len(core):
        return None
    carbonyl = set(oxo.values())
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    if any(x == y == 8 for x, y in zip(numbers, numbers[1:])):
        return None
    # The outermost ester groups R-O-C(=O)-C bound the acid.
    first = next((k for k, z in enumerate(numbers) if z == 8), None)
    last = next((k for k in range(len(path) - 1, -1, -1) if numbers[k] == 8), None)
    if first is None or last - first < 8 or set(path[:first] + path[last + 1:]) & carbonyl:
        return None
    chain = path[first + 1:last]
    if not {chain[0], chain[-1]} <= carbonyl:
        return None
    oxa = [k for k, i in enumerate(chain) if mol.GetAtomWithIdx(i).GetAtomicNum() == 8]
    inner = [k for k, i in enumerate(chain) if i in carbonyl and 0 < k < len(chain) - 1]
    if len(oxa) < 4 or not inner or min(oxa) < 2 or max(oxa) > len(chain) - 3 or len(chain) not in _stems():
        return None
    size = len(chain)
    rows = []
    for flip in (False, True):
        place = (lambda k: size - k) if flip else (lambda k: k + 1)
        rows.append((sorted(map(place, oxa)), sorted(map(place, inner))))
    oxa_at, oxo_at = min(rows)
    arms = sorted((arm_text(mol, Chem, path[k], path[j]) for k, j in ((first - 1, first), (last + 1, last))),
                  key=prefix_alphabetization_key)
    if not all(a.isalpha() for a in arms):
        return None
    alkyl = f'{MULT[2]}{arms[0]}' if arms[0] == arms[1] else ' '.join(arms)
    oxo_text = f"{','.join(map(str, oxo_at))}-{MULT[len(oxo_at)] if len(oxo_at) > 1 else ''}oxo-"
    oxa_text = f"{','.join(map(str, oxa_at))}-{MULT[len(oxa_at)]}oxa"
    stem = _stems()[size]
    name = f'{alkyl} {oxo_text}{oxa_text}{stem}ane-1,{size}-dioate'
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms())
    return MethodDecision(name, 'functional-class', frozenset((chain[0], chain[-1])), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _stems():
    from .constants import ROOTS
    return ROOTS
