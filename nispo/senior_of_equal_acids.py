"""One of several equal carboxylic acids or carboxylates as the parent (P-41, P-44.1.1, P-44.2, P-45).

Acid groups on different parents, all prefixes of a neutral hydride in a general name, are compared as parents:
the most groups on one ring system or chain, then ring before chain, the senior ring or chain and its prefixes.
"""
from __future__ import annotations

import re
from types import SimpleNamespace

_MOST_GROUPS = 6
_ACID_END = re.compile(r'(?:oic acid|(?<=acet)ic acid|(?<=carboxyl)ic acid)$')


def groups_on_one_parent(mol, acids):
    """The ``acids`` [(atom that bears the group, acyl atom)] that lie on one ring system or one carbon chain."""
    from .polyol_ester_words import _chain_groups, _ring_system

    rings, found = {}, []
    for row in acids:
        if mol.GetAtomWithIdx(row[0]).IsInRing():
            rings.setdefault(frozenset(_ring_system(mol, row[0])), []).append(row)
    found += rings.values()
    chains = {row[1]: row for row in acids if not mol.GetAtomWithIdx(row[0]).IsInRing()}
    found += [[chains[i] for i in sorted(group)] for group in _chain_groups(mol, frozenset(chains))]
    return found


def senior_group_name(mol, acids, name_on):
    """The name on the senior group of ``acids``; ``name_on`` names the compound on one group. '' when that is open."""
    from .like_ester_acids import _acid_facts

    if not 2 <= len(acids) <= _MOST_GROUPS:
        return ''
    groups = groups_on_one_parent(mol, acids)
    most = max(map(len, groups), default=0)
    groups = [group for group in groups if len(group) == most]
    if not groups or most == len(acids):
        return ''
    texts = [name_on(group) for group in groups]
    if len(groups) == 1 or not all(texts):
        return texts[0] if len(groups) == 1 else ''
    facts = [_acid_facts(mol, SimpleNamespace(acyl=group[0][1]), _ACID_END.sub(
        lambda found: found[0].replace('ic acid', 'ate'), text)) for group, text in zip(groups, texts)]
    return min(zip(facts, texts))[1] if None not in facts else ''


def senior_carboxylate_name(mol, Chem, rows, name_on):
    """The same for the anions ``rows`` of a zwitterion or polyanion."""
    place = {row.atoms[1]: row for row in rows}
    return senior_group_name(mol, [row.atoms[:2] for row in rows],
                             lambda group: name_on([place[acyl] for _host, acyl in group]))


def senior_acid_name(mol, Chem, name):
    """The neutral compound on its senior carboxylic acid when ``name`` cites every acid group as a prefix, or ''."""
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks
    from .principal_class_gate import HYDRIDE, name_suffix_class

    if name.count('carboxy') < 2 or name_suffix_class(name) != (HYDRIDE, 0) or mol.GetStereoGroups() or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetFormalCharge() and a.GetIdx() not in _nitro_charges(mol)
            for a in mol.GetAtoms()):
        return ''
    acids = [row[:2] for row in _matches(mol, '[#6][CX3](=[OX1])[OX2H1]')]

    def name_on(group):
        text = exchanged_name(mol, Chem, [(*row, 'carboxy') for row in acids if row not in group])
        return text if text.endswith(('oic acid', 'carboxylic acid', 'acetic acid')) else ''
    return normalize_enclosing_marks(senior_group_name(mol, acids, name_on))
