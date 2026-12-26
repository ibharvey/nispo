"""The '-diyl' name of the group that links two equal parents (P-15.3.0, P-51.3).

A ring that carries both free valences is written on its own frame, so that its
configuration and its other groups, whatever their class, become prefixes:
[(1R,2r,3S,4R,5R,6S)-4-formyl-2,5,6-trihydroxycyclohexane-1,3-diyl]. A chain is taken from the
butanoate of the diol, a name that every multiplied ester already has.
"""
from __future__ import annotations

import re

from .functional_inventory import CharacteristicGroup

_DIESTER = re.compile(r'(?P<diyl>[^ ]+-(?:diyl|phenylene)) dibutanoate')


def diyl_linker(mol, Chem, cuts):
    """Name of the group between ``cuts`` [(leaving atom, linker atom)] with its descriptors, or ''."""
    from .branch_rules import collect_subtree

    source = Chem.RWMol(mol)
    for atom in source.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    gone = set()
    for leaving, onward in cuts:
        branch = set(collect_subtree(mol, leaving, onward))
        if onward in branch or gone & branch:
            return ''
        gone |= branch
    sites = [onward for _leaving, onward in cuts]
    ring = all(mol.GetAtomWithIdx(i).IsInRing() for i in sites)
    copy = Chem.RWMol(source)
    for leaving, onward in cuts:
        atom = copy.GetAtomWithIdx(leaving)
        atom.SetAtomicNum(7 if ring else 8)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
        atom.SetFormalCharge(0)
        if not ring:
            end = leaving
            for step in range(4):
                new = copy.AddAtom(Chem.Atom(6))
                copy.GetAtomWithIdx(new).SetIntProp('_source', -1)
                copy.AddBond(end, new, Chem.BondType.SINGLE)
                if not step:
                    oxo = copy.AddAtom(Chem.Atom(8))
                    copy.GetAtomWithIdx(oxo).SetIntProp('_source', -1)
                    copy.AddBond(new, oxo, Chem.BondType.DOUBLE)
                end = new
    for idx in sorted(gone - {leaving for leaving, _onward in cuts}, reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    from .senior_class_repairs import _same_labels

    if not _same_labels(source, related, Chem, {-1}):
        return ''
    if ring:
        places = {a.GetIntProp('_source'): a.GetIdx() for a in related.GetAtoms()}
        return _ring_diyl(related, Chem, [(places[a], places[b]) for a, b in cuts])
    from .centre_operations import _engine_name

    found = _DIESTER.fullmatch(_engine_name(related))
    return found['diyl'] if found else ''


def _ring_diyl(mol, Chem, amines):
    """The ring prefix, from the ring named as if its two marked amino groups were the principal ones."""
    from .ring_frames import ranked_name
    from .ring_parents import _systems, candidates, ring_components

    components = tuple(row for row in ring_components(mol) if {site for _n, site in amines} <= row[0])
    if len(components) != 1:
        return ''
    systems, phanes = _systems(mol, components, True)
    rows = [row for row in candidates(mol, systems, phanes, components) if row[1].atoms == components[0][0]]
    groups = tuple(CharacteristicGroup('amine', nitrogen, (nitrogen,)) for nitrogen, _site in amines)
    named = sorted(row for row in (ranked_name(mol, Chem, row[1], row[3](), groups) for row in rows) if row[1])
    if not named or not named[0][1].endswith('-diamine'):
        return ''
    text = named[0][1].removesuffix('-diamine') + '-diyl'
    # P-29.6.2.3: 1,4-phenylene, with its substituents before it.
    return re.sub(r'benzene-(\d,\d)-diyl$', r'-\1-phenylene', text).replace('--', '-').lstrip('-')
