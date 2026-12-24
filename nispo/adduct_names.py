"""P-14.8, P-13.3.3.3: names of adducts and of carbon monoxide.

The component names are joined by em dashes, in the order of increasing
number and then of the seniority of classes, and are followed by the ratio.
"""
from __future__ import annotations

from .principal_class_gate import ALCOHOL, KETONE, graph_senior_class

_RETAINED = {'oxidane': 'water', 'azane': 'ammonia', 'fluorine fluoride': 'difluorine',
             'chlorine chloride': 'dichlorine', 'bromine bromide': 'dibromine',
             'iodine iodide': 'diiodine'}
# P-41 classes 21 to 43 after the hydroxylamine group of nitrogen compounds.
_HYDRIDES = {z: i for i, z in enumerate(
    (7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52,
     6, 9, 17, 35, 53))}


def is_carbon_monoxide(mol):
    if mol.GetNumAtoms() != 2 or mol.GetNumBonds() != 1:
        return False
    a, b = sorted(mol.GetAtoms(), key=lambda atom: atom.GetAtomicNum())
    order = mol.GetBondWithIdx(0).GetBondTypeAsDouble()
    return (a.GetAtomicNum() == 6 and b.GetAtomicNum() == 8
            and not a.GetTotalNumHs() and not b.GetTotalNumHs()
            and not a.GetIsotope() and not b.GetIsotope()
            and (order, a.GetFormalCharge(), b.GetFormalCharge()) in ((2, 0, 0), (3, -1, 1)))


def _seniority(mol, Chem):
    """P-41, then the count of the principal group and the senior ring."""
    if is_carbon_monoxide(mol):
        return ((KETONE, 0), 0)
    found = graph_senior_class(mol, Chem)
    numbers = [a.GetAtomicNum() for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
    if not numbers:
        numbers = [1]
    if found is None:
        ringless = not mol.GetRingInfo().NumRings()
        head = min(_HYDRIDES.get(z, 99) for z in numbers) if ringless else 99
        group = ((ALCOHOL + 10, 0), 0 if ringless and head < _HYDRIDES[6] else 1, head)
    else:
        group = (found, -_count(mol, found[0]))
    rings = [set(r) for r in mol.GetRingInfo().AtomRings()]
    joined = []
    for ring in rings:
        touching = [s for s in joined if s & ring]
        joined = [s for s in joined if not s & ring] + [ring.union(*touching)]

    def ring_key(atoms):
        hetero = sorted(_HYDRIDES.get(mol.GetAtomWithIdx(i).GetAtomicNum(), 99)
                        for i in atoms if mol.GetAtomWithIdx(i).GetAtomicNum() != 6)
        return (not hetero, not (hetero and hetero[0] == 0),
                -sum(r <= atoms for r in rings), -len(atoms), -len(hetero), hetero)
    return group, not joined, min(map(ring_key, joined), default=()), -len(numbers)


def _count(mol, group):
    if group == ALCOHOL:
        return sum(a.GetAtomicNum() in (8, 16, 34, 52) and a.GetTotalNumHs() == 1
                   and a.GetDegree() == 1 for a in mol.GetAtoms())
    return 0


def adduct_name(mol, Chem, name_of):
    """Name of two or more neutral molecules, or ''."""
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(fragments) < 2 or mol.GetNumAtoms() > 400:
        return ''
    if any(sum(a.GetFormalCharge() for a in f.GetAtoms()) or f.GetNumHeavyAtoms() == 1
           and f.GetAtomWithIdx(0).GetNumRadicalElectrons() for f in fragments):
        return ''
    groups = {}
    for fragment in fragments:
        groups.setdefault(Chem.MolToSmiles(fragment), []).append(fragment)
    rows = []
    for same in groups.values():
        name = 'carbon monoxide' if is_carbon_monoxide(same[0]) else name_of(same[0])
        name = _RETAINED.get(name, name)
        if not name:
            return ''
        rows.append((len(same), name == 'water', _seniority(same[0], Chem), name))
    if len(rows) == 1:
        # Several molecules of one compound are no adduct.
        return ' and '.join([rows[0][3]] * rows[0][0])
    if len({row[3] for row in rows}) != len(rows):
        return ''
    try:
        rows.sort()
    except TypeError:
        rows.sort(key=lambda row: (row[0], row[1], row[3]))
    return f"{'—'.join(row[3] for row in rows)} ({'/'.join(str(row[0]) for row in rows)})"
