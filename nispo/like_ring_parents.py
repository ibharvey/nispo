"""The choice between ring parents of one kind that lie apart in the molecule (P-44.4, P-45.2, P-45.5).

Two rings with the same number of suffixes and the same seniority in P-44.2 may
differ in multiple bonds, locants or prefixes. A general route may keep the one
that it met first. Here a complete name is written on each of them, and they are
compared in the order of the rules: multiple bonds (P-44.4.1.1), the locants of
the parent, the number and the locants of the prefixes (P-45.2), and at last the
letters of the names (P-45.5) and their stereodescriptors (P-45.6).
"""
from __future__ import annotations

import re

_FRONT = re.compile(r"^\((?:[0-9a-z^'′]*(?:[RSrsEZMPmp]|cis|trans),?)+\)-")
# A multiplicative name opens with a primed set of locants and the linking group in marks (P-51.3.1),
# or with the linking group itself.
_MULTIPLIED = re.compile(r"(?:[(\[{]|[a-z]+|\([0-9a-zRSEZ,'′]+\)-[a-z]+)")
_LEADING = re.compile(r"(?:N|[0-9]+[a-z]?)(?:\^[0-9a-z]+)?['′]*(?:,(?:N|[0-9]+[a-z]?)(?:\^[0-9a-z]+)?['′]*)*-")
_ION = 'aminium'
_ACID_IONS = {'carboxylic acid': ('carboxylate', 'carboxy', 'carboxylato'),
              'benzoic acid': ('benzoate', 'carboxy', 'carboxylato'),
              'sulfonic acid': ('sulfonate', 'sulfo', 'sulfonato')}


def _multiple_bonds(mol, skeleton):
    """P-44.4.1.1 and P-44.4.1.2: minus the multiple bonds and the double bonds; a mancude ring counts its own."""
    from .ring_units import keeps_ring_pi

    orders = [mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() for a, b in skeleton.edges]
    aromatic = sum(atom.GetIsAromatic() and keeps_ring_pi(atom, atom.GetTotalValence())
                   for atom in map(mol.GetAtomWithIdx, skeleton.atoms)) // 2
    double = aromatic + orders.count(2)
    return -double - orders.count(3), -double


def spelling_key(name):
    """P-45.5 and P-45.6: the letters of the name, its locants, and then the descriptors."""
    from .configured_parent_choice import _citation_key, without_configuration
    from .formatting import prefix_alphabetization_key

    return prefix_alphabetization_key(without_configuration(name))[:3], _citation_key(name)


def _on_one_chain(mol, groups):
    """The most principal groups that one chain could bear."""
    from .polyol_ester_words import _chain_groups
    from .ring_parents import _chain_group_count

    if any(mol.GetAtomWithIdx(g.center).GetAtomicNum() != 6 for g in groups):
        return _chain_group_count(mol, groups)
    centres = frozenset(g.center for g in groups if not mol.GetAtomWithIdx(g.center).IsInRing())
    if len(centres) > 6:
        return _chain_group_count(mol, groups)
    return max(map(len, _chain_groups(mol, centres)), default=0)


def _alike(mol, components):
    """Whether two ring systems have the same elements, a cheap test for equal seniority."""
    seen = set()
    for atoms, _blocks in components:
        row = tuple(sorted(mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms))
        if row in seen:
            return True
        seen.add(row)
    return False


def like_parent_rows(mol, Chem, groups=None):
    """[(key, name, skeleton)] of the equally senior ring parents, best first, or ()."""
    from .polyol_ester_words import _skeleton_text
    from .ring_frames import ranked_row, suffix_site
    from .ring_parents import _chain_is_senior, _supported, _systems, candidates, principal_groups, ring_components

    components = ring_components(mol)
    if len(components) < 2 or not _alike(mol, components) or groups is None and not _supported(mol):
        return ()
    ring_atoms = frozenset().union(*(atoms for atoms, _ in components))
    groups = principal_groups(mol, ring_atoms) if groups is None else groups
    if groups is None:
        return ()
    systems, phanes = _systems(mol, components, True)
    if any(system is None and phane is None for system, phane in zip(systems, phanes)):
        return ()
    rows = [(-sum(suffix_site(mol, group, row[1].atoms) is not None for group in groups), *row)
            for row in candidates(mol, systems, phanes, components, hydride=not groups, groups=groups)]
    if not rows:
        return ()
    first = min(row[:2] for row in rows)
    winners = [row for row in rows if row[:2] == first]
    if (not 2 <= len({row[2].atoms for row in winners}) <= 12 or winners[0][3] in {'linear-phane', 'phane'}
            or groups and (not first[0] or _on_one_chain(mol, groups) > -first[0])):
        return ()
    if len({_skeleton_text(mol, row[2].atoms) for row in winners}) != 1:
        return ()                   # P-44.2.2.2.1 ranks different spiro systems by their components
    # The sums over the multiple bonds need no name.
    bonds = [_multiple_bonds(mol, row[2]) for row in winners]
    found = []
    for bond, (_count, _seniority, skeleton, kind, frames) in zip(bonds, winners):
        if _chain_is_senior(mol, ring_atoms, skeleton, groups, kind):
            return ()
        frames = frames()
        criteria, _configuration, name = ranked_row(mol, Chem, skeleton, frames, groups) if frames else ((), (), '')
        if not name:
            return ()
        found.append(((bond, criteria), name, skeleton))
    return sorted(found, key=lambda row: (row[0], spelling_key(row[1])))


def _presented(name):
    from .prefix_presentation import normalize_enclosing_marks, preferred_prefix_presentation

    return normalize_enclosing_marks(preferred_prefix_presentation(name))


def _tail(name):
    """The parent of a name with its suffix, or ''."""
    from .modified_acid_names import split_prefixes

    split = split_prefixes(_FRONT.sub('', name, count=1))
    return re.sub(r'^\(?[0-9,a-z]*H?-', '', split[1]) if split else ''


def _is_multiplied(name):
    """Whether the name has the form 4,4′-(link)di(parent) of P-51.3.1."""
    name = _FRONT.sub('', name, count=1)
    lead = _LEADING.match(name)
    return lead is not None and ("'" in lead[0] or '′' in lead[0]) and _MULTIPLIED.match(name, lead.end()) is not None


def _acid_twin(mol, Chem):
    """(the acid of an anion whose charges all are carboxylate, or all sulfonate groups, its words), or None."""
    from .acid_class_seniority import _nitro_charges
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .class_followups import _matches

    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)
    for query, senior in (('[#6][CX3](=[OX1])[OX1-]', '[CX3](=[OX1])[OX2H1]'),
                          ('[#6][SX4](=[OX1])(=[OX1])[OX1-]', '[SX4](=[OX1])(=[OX1])[OX2H1]')):
        ends = {row[-1] for row in _matches(mol, query)}
        if ends != charged:
            continue
        if _matches(mol, senior):
            return None             # P-72.7: acid groups beside the anion have prefixes of their own
        copy = Chem.RWMol(mol)
        for i in ends:
            copy.GetAtomWithIdx(i).SetFormalCharge(0)
            copy.GetAtomWithIdx(i).SetNoImplicit(False)
        copy = copy.GetMol()
        if Chem.SanitizeMol(copy, catchErrors=True):
            return None
        mark_origins(copy)
        return with_original_descriptors(mol, copy, Chem)
    return None


def _anion_words(name):
    """The name of the anion that has lost the proton of every acid group (P-72.2.2.2.1.1)."""
    for ending, (word, prefix, ionic) in _ACID_IONS.items():
        for count in ('di', 'tri', ''):
            if name.endswith(count + ending):
                name = name[:-len(ending)] + word
                return re.sub(prefix + r'(?!l|n)', ionic, name)
    return ''


def _aminium_groups(mol):
    """The cationic nitrogen atoms outside the rings as principal groups, or None (P-73.1.2, P-41 class 5)."""
    from .acid_class_seniority import _nitro_charges
    from .functional_inventory import CharacteristicGroup
    from .ring_frames import CATIONIC_SUFFIX

    groups = []
    for i in sorted({a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)):
        atom = mol.GetAtomWithIdx(i)
        if atom.GetFormalCharge() != 1 or atom.GetAtomicNum() != 7 or atom.IsInRing() or any(
                b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds()):
            return None
        atom.SetBoolProp(CATIONIC_SUFFIX, True)
        groups.append(CharacteristicGroup('amine', i, (i,)))
    return tuple(groups) or None


def _aminium_words(name):
    match = re.search(r'(?P<count>di|tri|tetra)?amine$|aniline$', name)
    if match is None:
        return ''
    if match[0] == 'aniline':
        return name[:-1] + 'ium'
    word = {None: 'aminium', 'di': 'bis(aminium)', 'tri': 'tris(aminium)', 'tetra': 'tetrakis(aminium)'}[match['count']]
    return name[:match.start()] + word


def _rows(mol, Chem):
    """The rows with finished names of the neutral compound, the anion or the cation."""
    if not any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return like_parent_rows(mol, Chem)
    acid = _acid_twin(mol, Chem)
    if acid is not None:
        rows, words = like_parent_rows(acid, Chem), _anion_words
    else:
        copy = Chem.Mol(mol)
        groups = _aminium_groups(copy)
        if groups is None:
            return like_parent_rows(mol, Chem)
        rows, words = like_parent_rows(copy, Chem, groups), _aminium_words
    rows = [(key, words(name), skeleton) for key, name, skeleton in rows]
    return sorted(rows, key=lambda row: (row[0], spelling_key(row[1]))) if all(row[1] for row in rows) else ()


def like_ring_name(mol, Chem, name):
    """The name on the senior one of several like ring parents when ``name`` stands on another one, or ''."""
    if ' ' in name.removesuffix(' acid') or _is_multiplied(name) or mol.GetRingInfo().NumRings() < 2:
        return ''
    rows = _rows(mol, Chem)
    if not rows:
        return ''
    names, old = [_presented(row[1]) for row in rows], _presented(name)
    keys = [spelling_key(text)[0][::2] for text in names]       # the letters and the locants
    here = spelling_key(old)[0][::2]
    if old == names[0] or here == keys[0] and old not in names:
        return ''                   # the same name, or one that spells a descriptor in another way
    if old in names or here in keys or _tail(old) in {_tail(text) for text in names}:
        return names[0]
    # P-66.1.1.1.1.3: the carbon atom of an amide on a ring belongs to the suffix.
    return names[0] if _RING_FORMAMIDE.search(old) and names[0].endswith('carboxamide') else ''


_RING_FORMAMIDE = re.compile(r'(?<![\d,′\'N^])1-[(\[{].*yl[)\]}]formamide$')


def ring_carbaldehyde_name(mol, Chem, name):
    """P-66.6.1.1.3 and P-41: -CHO on a ring nitrogen atom is the suffix before ketones and lower classes, or ''."""
    from .ring_parents import ring_formyl_groups, ring_parent_name

    if (name.endswith(('ate', 'ide', 'acid', 'nitrile')) or name.endswith('carbaldehyde') and 'formyl' not in name
            or not mol.GetRingInfo().NumRings() or mol.GetNumHeavyAtoms() > 100 or not ring_formyl_groups(mol)):
        return ''
    new = ring_parent_name(mol, Chem, None, last_resort=True)
    # P-44.1.1: the parent bears as many of the aldehyde groups as it can.
    before, after = (re.search(r'(di|tri|tetra)?carbaldehyde$', text) for text in (name, new))
    return _presented(new) if after and (before is None or after[1] and after[1] != before[1]) else ''


def senior_parent_choice(mol, Chem, name):
    """The finished ``name``, or the one on a parent that P-44.4 or P-45 puts before it."""
    if not name or not 8 <= mol.GetNumHeavyAtoms() <= 250 or mol.NeedsUpdatePropertyCache() or mol.GetStereoGroups() or (
            len(Chem.GetMolFrags(mol)) != 1) or any(a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return name
    from .like_ester_acids import senior_acid_ester_name, senior_organyl_ester_name
    from .like_functional_parents import like_functional_name, senior_component_name, several_functional_name
    from .polyol_ester_words import equal_arm_ester_name
    from .ring_onium_names import cationic_assembly_name

    for check in (cationic_assembly_name, like_ring_name, ring_carbaldehyde_name, equal_arm_ester_name, senior_acid_ester_name,
                  several_functional_name, senior_organyl_ester_name, senior_component_name, like_functional_name):
        name = check(mol, Chem, name) or name
    return name
