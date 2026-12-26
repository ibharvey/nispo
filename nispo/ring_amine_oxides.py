"""Oxides of ring nitrogen atoms by functional class nomenclature.

P-62.5 (1) and P-74.2.1.2: an amine or imine oxide takes the class name 'oxide'
(two on one ring system, 'dioxide') after the name of the ring, and stands with
the zwitterions, before every other class (P-41). All other groups are prefixes:
2-hydroxyhexahydro-1H-pyrrolizine 4-oxide, not an '-1-oxido-1-azonia...' pair.
"""
from __future__ import annotations

import re

from .ring_units import AMINE_OXIDE

_UNSETTLED = re.compile(r'oxido|azonia|-(?:di)?ium|[^e] \d+-oxide$| (?:[2-9]|\d\d)-oxide$')
_OXIDE_END = re.compile(r' \d+(?:,\d+-di)?-?oxide$')
_MAX_ATOMS = 100


def _passed_over(name):
    """Whether ``name`` cites the oxide as a prefix, or another group as the suffix beside it."""
    from .principal_class_gate import HYDRIDE, name_suffix_class

    base = _OXIDE_END.sub('', name)
    return _UNSETTLED.search(name) is not None or base != name and name_suffix_class(base) != (HYDRIDE, 0)


def oxide_pairs(mol):
    """(nitrogen, oxygen) of every cyclic amine or imine oxide, or () when another charge is present."""
    from .acid_class_seniority import _nitro_charges

    nitro = _nitro_charges(mol)
    rest = [a for a in mol.GetAtoms() if a.GetFormalCharge() and a.GetIdx() not in nitro]
    pairs = []
    for nitrogen in rest:
        if nitrogen.GetAtomicNum() != 7:
            continue
        oxygens = [n for n in nitrogen.GetNeighbors() if n.GetFormalCharge()]
        if len(oxygens) != 1 or not _is_ring_oxide(nitrogen, oxygens[0]):
            return ()
        pairs.append((nitrogen.GetIdx(), oxygens[0].GetIdx()))
    return tuple(pairs) if 2 * len(pairs) == len(rest) else ()


def _is_ring_oxide(nitrogen, oxygen):
    return (nitrogen.GetFormalCharge() == 1 and nitrogen.IsInRing() and nitrogen.GetTotalValence() == 4
            and not nitrogen.GetTotalNumHs() and not nitrogen.GetNumRadicalElectrons()
            and oxygen.GetAtomicNum() == 8 and oxygen.GetFormalCharge() == -1 and oxygen.GetDegree() == 1
            and not oxygen.GetIsotope()
            and all(b.IsInRing() for b in nitrogen.GetBonds() if b.GetBondTypeAsDouble() > 1)
            and (nitrogen.GetIsAromatic() or all(n.GetAtomicNum() == 6 for n in nitrogen.GetNeighbors()
                                                 if n.GetIdx() != oxygen.GetIdx())))


def cyclic_amine_oxide_name(mol, Chem, name):
    """The functional class name of a cyclic amine oxide that ``name`` writes otherwise, or ''."""
    from .ring_parents import _is_stereoparent, _systems, candidates, ring_components
    from .ring_frames import ranked_name

    if not _passed_over(name) or mol.GetNumHeavyAtoms() > _MAX_ATOMS or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ''
    pairs = oxide_pairs(mol)
    if not pairs:
        return ''
    copy = Chem.Mol(mol)
    for i in (i for pair in pairs for i in pair):
        copy.GetAtomWithIdx(i).SetBoolProp(AMINE_OXIDE, True)
    components = ring_components(copy)
    systems, phanes = _systems(copy, components, True)
    # The oxide is the principal class, so its ring is the parent (P-44.1.1); it must hold every oxide.
    nitrogens = {nitrogen for nitrogen, _oxygen in pairs}
    rows = [row for row in candidates(copy, systems, phanes, components) if nitrogens <= row[1].atoms]
    if not rows:
        return ''
    first = min(row[0] for row in rows)
    rows = [row for row in rows if row[0] == first]
    if len({row[1].atoms for row in rows}) != 1 or rows[0][2] == 'bridged' and _is_stereoparent(
            copy, Chem, rows[0][1].atoms):
        return ''
    ranked = [ranked_name(copy, Chem, row[1], row[3]()) for row in rows]
    ranked = sorted((row for row in ranked if row[1]), key=lambda row: (row[0], len(row[1]), row[1]))
    return ranked[0][1] if ranked else ''
