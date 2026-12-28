"""One of several equal carboxylic acids or carboxylates as the parent (P-41, P-44.1.1, P-44.2, P-45).

Acid groups on different parents, all prefixes of a neutral hydride in a general name, are compared as parents:
the most groups on one ring system or chain, then ring before chain, the senior ring or chain and its prefixes.
"""
from __future__ import annotations

import re
from types import SimpleNamespace

_MOST_GROUPS = 6
_ACID_END = re.compile(r'(?:oic acid|(?<=acet)ic acid|(?<=carboxyl)ic acid)$')


def ring_acid_suffix(name):
    """P-65.1.2.2.2: '...cyclo[...]alkane-65-carboxylic acid' for the acid that ``name`` calls '(...-65-yl)formic acid', or ''."""
    from .modified_acid_names import _enclosed_end

    found = re.search(r"(?P<stem>(?:cyclo\[[^\]]*\][a-z]+an|-(?:di|tri|tetra)?(?:en|yn)))(?P<place>-\d+)-yl[)\]}]-?form(?P<word>ic acid|ate)$", name)
    if not found or name[0] not in '([{' or _enclosed_end(name, 0) != name.rindex('yl') + 3:
        return ''
    return f"{name[1:found.end('stem')]}e{found['place']}-carboxyl{found['word']}"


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
    """The neutral compound on its senior carboxylic acid when ``name`` stands on a hydride or a junior chain, or ''."""
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _matches
    from .modified_acid_names import split_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .principal_class_gate import HYDRIDE, name_suffix_class

    on_chain = name.endswith(('oic acid', 'acetic acid')) and not name.endswith('benzoic acid') and 'carboxy' in name
    if not on_chain and (name.count('carboxy') < 2 or name_suffix_class(name) != (HYDRIDE, 0)):
        return ''
    if mol.GetStereoGroups() or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetFormalCharge() and a.GetIdx() not in _nitro_charges(mol)
            for a in mol.GetAtoms()):
        return ''
    acids = [row[:2] for row in _matches(mol, '[#6][CX3](=[OX1])[OX2H1]')]
    if on_chain:
        # P-44.1.2.2: with as many acid groups the ring is senior. An amino acid keeps its name (P-103.1).
        if _matches(mol, '[NX3][CX4;!R][CX3](=[OX1])[OX2H1]') or len(acids) != 2 or sum(
                mol.GetAtomWithIdx(row[0]).IsInRing() for row in acids) != 1:
            return ''

    def name_on(group):
        text = exchanged_name(mol, Chem, [(*row, 'carboxy') for row in acids if row not in group])
        text = ring_acid_suffix(text) or text
        rows, parent = split_prefixes(re.sub(r'^\([^()]*\)-', '', text)) or ((), '')
        if parent.endswith('anoic acid') and any(prefix.rstrip(')]}').endswith('carbamoyl') for _place, prefix in rows):
            return ''               # a chain cut short at its acylamino end (P-44.3.2)
        return text if text.endswith(('oic acid', 'carboxylic acid', 'acetic acid')) else ''
    return normalize_enclosing_marks(senior_group_name(mol, acids, name_on))
