"""Diazonium groups as the suffix, alone and beside other cationic centres (P-41, P-73.2.2.3, P-73.6, P-73.7)."""
from __future__ import annotations

import re

PREFIX = 'diazyn-1-ium-1-yl'
_GROUP = '[#6][NX2+]#[NX1]'
_CATION = re.compile(r'ium\)?$')


def _suffix_name(mol, Chem, groups, cuts, ring):
    """The name with the diazonium ``groups`` as suffix, or ''.

    On a cationic ``ring`` an aminium group holds their place, elsewhere a
    sulfonate, beside which every cationic group is a prefix.
    """
    from .anion_parent_repairs import exchanged_name

    copy, gone = Chem.RWMol(mol), []
    for _host, centre, end in groups:
        atom = copy.GetAtomWithIdx(centre)
        copy.RemoveBond(centre, end)
        atom.SetNoImplicit(False)
        if ring:
            gone.append(end)
            continue
        atom.SetAtomicNum(16)
        atom.SetFormalCharge(0)
        copy.GetAtomWithIdx(end).SetAtomicNum(8)
        copy.GetAtomWithIdx(end).SetFormalCharge(-1)
        copy.AddBond(centre, end, Chem.BondType.SINGLE)
        for _oxo in range(2):
            copy.AddBond(centre, copy.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
    for idx in sorted(gone, reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if len(groups) > 2 or Chem.SanitizeMol(related, catchErrors=True):
        return ''
    if gone:
        place = {a: a - sum(i < a for i in gone) for a in range(mol.GetNumAtoms())}
        cuts = [(place[host], place[root], text) for host, root, text in cuts]
    name = exchanged_name(related, Chem, cuts)
    single, double = ('aminium', 'bis(aminium)') if ring else ('sulfonate', 'disulfonate')
    many = name.endswith(double)
    if many != (len(groups) == 2) or not name.endswith(single + ')' * (ring and many)) or name.count(single) != 1:
        return ''
    return name.removesuffix(double if many else single) + ('bis(diazonium)' if many else 'diazonium')


def diazonium_parent_name(mol, Chem, name):
    """P-73.7: the name on the senior cationic parent when ``name`` cites a diazonium group as a prefix, or ''.

    P-41: a cation is senior to every neutral class, so that a diazonium group alone is always the suffix.
    (a) The parent with the most cationic centres comes first, (c) nitrogen before phosphorus and the
    chalcogens, (d) the suffix 'aminium' of the seniority order of classes before 'diazonium'.
    """
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_components

    if PREFIX not in name or mol.GetNumHeavyAtoms() > 100 or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() < 0 and a.GetIdx() not in _nitro_charges(mol) for a in mol.GetAtoms()):
        return ''
    groups = _matches(mol, _GROUP)
    centres = {centre for _host, centre, _end in groups}
    others = [a for a in mol.GetAtoms() if a.GetFormalCharge() > 0 and a.GetIdx() not in centres | _nitro_charges(mol)]
    if not groups:
        return ''
    ring = next((atoms for atoms, _blocks in ring_components(mol) if groups[0][0] in atoms), {groups[0][0]})
    together = [group for group in groups if group[0] in ring]
    on_ring = any(a.GetIdx() in ring for a in others)
    if on_ring and any(a.GetAtomicNum() == 7 and not a.IsInRing() for a in others):
        return ''
    chosen = together if on_ring or not any(a.GetAtomicNum() == 7 for a in others) else []
    cuts = [(host, centre, PREFIX) for host, centre, end in groups if (host, centre, end) not in chosen]
    new = _suffix_name(mol, Chem, chosen, cuts, on_ring) if chosen else exchanged_name(mol, Chem, cuts)
    new = normalize_enclosing_marks(new) if new else ''
    return new if new != name and _CATION.search(new) else ''
