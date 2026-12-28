"""Esters of carbonic, carbamic, sulfonic and sulfuric acid beside junior groups.

P-41 ranks every ester (class 9) before amides, ketones, hydroxy compounds and
all hydrides, whatever its acid. The general routes knew carboxylic esters, and
gave a carbonate or sulfonate on a ring with another group as a prefix.
Functional class names follow P-65.6.3.2.1 and P-65.6.3.3.1.
"""
from __future__ import annotations

import re

# P-65.6.3.4.1: a ring nitrogen atom takes the place of an organyl group, an acyclic one does not.
_ORGANYL = '[#6,$([#7;R;+0]);!$([CX3;!R]=[O,S,N])]'
_CARBONATE = f'{_ORGANYL}[OX2;!R][CX3;!R](=[OX1])[OX2;!R]{_ORGANYL}'
_SULFONATE = '[#6,$([NX2]=[CX3]),$([#7;R;+0]);!$([CX3;!R]=[O,S,N])][OX2;!R][SX4;!R](=[OX1])(=[OX1])[#6]'
_SULFATE = '[#6,#7;!$([CX3]=[O,S,N])][OX2;!R][SX4](=[OX1])(=[OX1])[OX2H1]'
_SULFATE_ANION = '[#6,#7;!$([CX3]=[O,S,N])][OX2;!R][SX4](=[OX1])(=[OX1])[OX1-]'
_CARBAMATE = '[#6,$([NX2]=[CX3]);!$([CX3]=[O,S,N])][OX2;!R][CX3;!R](=[OX1])[NX3;!R]([#6;!$([CX3]=[O,S,N])])[SX2]'
_SULFAMIC = '[CX3]=[NX2;!R][SX4](=[OX1])(=[OX1])[OX2H1]'
# Centres of every acid, ester and anhydride outside a ring.
_ACID_CENTRES = ('[CX3;!R](=[O,S,Se,Te,N])[O,S,Se,Te;!$([OX1,SX1])]', '[CX3](=[O,S,Se,Te,N])[O,S,Se,Te;H1,-]',
                 '[S,Se,Te,P,As,Sb;!R](=[O,S,N])[O,S,N]', '[B,Si,Ge][O,S]', '[P,As,Sb][O,S]',
                 '[N+](=O)([O-])[O,S]', '[S,Se,Te;!R](=[O,S])[O,S;H1,-]')
# Those that keep a hydrogen atom.
_ACIDS = ('[CX3](=[O,S,Se,Te,N])[O,S,Se,Te;H1,-]', '[S,Se,Te,P,As,Sb](=[O,S,N])[O,S,Se;H1,-]',
          '[S,Se,Te,P,As,Sb][O,S;H1,-]', '[B,Si,Ge][O,S;H1,-]')


def senior_ester_name(mol, Chem, name):
    """The functional class name of the one ester that ``name`` cites as a prefix, or ''."""
    from .class_followups import _matches
    from .modified_acid_names import _nitro_only

    if not name.endswith(('sulfate', 'hydroxylamine-O-sulfonate')) and (anion := _sulfate_anion(mol, Chem)):
        return anion
    if ' ' in name or mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1:
        return ''
    if any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()) or not _nitro_only(mol):
        return ''
    writers = ((_CARBONATE, _carbonate), (_SULFONATE, _sulfonate), (_SULFAMIC, _sulfamic), (_SULFATE, _sulfate), (_CARBAMATE, _carbamate))
    found = [(row, writer) for query, writer in writers for row in _matches(mol, query)]
    if not found:
        return ''
    row, writer = found[0]
    # The esters that a carbon acid makes senior are those of alcohols, not of hydroxylamines and oximes.
    on_nitrogen = writer is _sulfate and mol.GetAtomWithIdx(row[0]).GetAtomicNum() == 7
    kinds = _ACIDS if writer is _sulfamic or on_nitrogen else _ACID_CENTRES
    centres = {row[0] for query in kinds for row in _matches(mol, query)}
    if centres != {row[2]}:
        return ''
    from .prefix_presentation import normalize_enclosing_marks
    return normalize_enclosing_marks(writer(mol, Chem, row))


def _sulfate_anion(mol, Chem):
    """P-41 (class 4) and P-67.1.3.2: the anion of a sulfate monoester, senior to every acid and ester, or ''."""
    from .class_followups import _matches
    from .prefix_presentation import preferred_prefix_presentation

    nitro = {i for row in _matches(mol, '[N+](=[OX1])[O-]') for i in row}      # also of a nitrate
    charged = [a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() and a.GetIdx() not in nitro]
    if (not charged or mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    rows = [row for row in _matches(mol, _SULFATE_ANION) if row[-1] in charged]
    if len(rows) != len(charged):
        return ''
    if len(rows) > 1:
        return _several_sulfate_anions(mol, Chem, rows)
    row = rows[0]
    if text := _hydroxylamine_sulfonic(mol, Chem, row, 'ate'):
        return preferred_prefix_presentation(text)
    organyl = _arm(mol, Chem, row[0], row[1])
    return f'{preferred_prefix_presentation(organyl)} sulfate' if organyl else ''


_HYDROGEN_SULFATE = re.compile(r' (?P<open>(?:bis|tris|tetrakis|pentakis|hexakis)\()?hydrogen sulfate(?(open)\))$')


def _several_sulfate_anions(mol, Chem, rows):
    """P-65.6.3.3.4.1 and P-16.3.6: '... bis(sulfate)', on the parent of the acid '... bis(hydrogen sulfate)', or ''."""
    from .class_followups import _name
    from .formatting import prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks, preferred_prefix_presentation
    from .senior_class_repairs import _same_labels

    acid = Chem.RWMol(mol)
    for atom in acid.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(acid)
    for row in rows:
        acid.GetAtomWithIdx(row[-1]).SetFormalCharge(0)
        acid.GetAtomWithIdx(row[-1]).SetNoImplicit(False)
    related = acid.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(source, related, Chem, set()):
        return ''
    text = _name(Chem.RWMol(related), Chem)
    if _HYDROGEN_SULFATE.search(text):
        return _HYDROGEN_SULFATE.sub(lambda m: f" {m['open']}sulfate)" if m['open'] else ' sulfate', text).replace(
            'sulfooxy', 'sulfonatooxy')
    # P-14.5: of esters that differ only in their organyl groups the first in alphanumerical order.
    arms = [_arm(mol, Chem, *row[:2]) for row in rows[:4] if mol.GetAtomWithIdx(row[0]).GetAtomicNum() == 6]
    if len(arms) != len(rows) or not all(arms):
        return ''
    organyl = min((normalize_enclosing_marks(arm) for arm in arms), key=prefix_alphabetization_key)
    return f'{preferred_prefix_presentation(organyl)} sulfate'


def _hydroxylamine_sulfonic(mol, Chem, row, ending):
    """P-68.3.1.1.1.4: >N-O-SO2-OH is hydroxylamine-O-sulfonic acid, not an ester of sulfuric acid, or ''."""
    from .formatting import format_prefixes

    nitrogen = mol.GetAtomWithIdx(row[0])
    if nitrogen.GetAtomicNum() != 7 or nitrogen.IsInRing() or nitrogen.GetFormalCharge():
        return ''
    if any(bond.GetBondTypeAsDouble() == 2 for bond in nitrogen.GetBonds()):
        text = _arm(mol, Chem, row[0], row[1])
        arms = [text.removesuffix('amino')] if text.endswith('amino') and 'ylidene' in text else ['']
    else:
        arms = [_arm(mol, Chem, n.GetIdx(), row[0]) for n in nitrogen.GetNeighbors() if n.GetIdx() != row[1]]
    if not all(arms):
        return ''
    arms = [text[1:-1] if text[0] == '(' and text[1:-1].isalpha() else text for text in arms]
    if len(arms) == 1 and arms[0][0] in '([{':
        return f'N-{arms[0]}hydroxylamine-O-sulfon{ending}'
    return f"{format_prefixes([('N', text) for text in arms], hierarchical_enclosures=True)}hydroxylamine-O-sulfon{ending}"


# P-31.2.3.1: partly saturated azoles are hydro derivatives; these stems are not used.
_OLD_AZOLINE = re.compile(r'(?:pyrrol|pyrazol|imidazol|oxazol|thiazol)in-')


def _arm(mol, Chem, root, link):
    """An organyl prefix whose text cites every configuration of the arm, or ''."""
    from .branch_rules import collect_subtree
    from .component_mapping import _general_branch_stereo_is_cited
    from .modified_acid_names import arm_text
    from .ring_parents import replaced_small_ring, ring_branch_prefix

    atoms = frozenset(collect_subtree(mol, root, link))
    if link in atoms:
        return ''
    texts = [arm_text(mol, Chem, root, link)]
    if mol.GetAtomWithIdx(root).IsInRing():
        texts.append(ring_branch_prefix(mol, Chem, root, link, None, last_resort=True)[0])
        if not any(texts) and any(mol.GetAtomWithIdx(i).GetFormalCharge() for i in atoms):
            from .ring_onium_names import onium_ring_prefix
            texts.append(onium_ring_prefix(mol, Chem, root, link)[0])        # P-72.6.3, P-73.6
    texts.append(_ylideneamino(mol, Chem, root))
    if any(b.GetStereo() and {b.GetBeginAtomIdx(), b.GetEndAtomIdx()} <= atoms for b in mol.GetBonds()):
        from .ylidene_configuration import configured_chain_prefix
        texts.append(configured_chain_prefix(mol, Chem, root, link)[0])
    return next((text for text in texts if text and ' ' not in text and not replaced_small_ring(text)
                 and not _OLD_AZOLINE.search(text)
                 and _general_branch_stereo_is_cited(mol, Chem, atoms, text)), '') or _arm_by_parts(
                     mol, Chem, root, link, atoms)


def _arm_by_parts(mol, Chem, root, link, atoms):
    """The prefix of a configured arm that no writer takes as a whole, or ''.

    A group on a ring atom is always a prefix of that ring, so it can be named by
    itself: a halogen holds its place while the rest of the arm is named."""
    from .anion_parent_repairs import _labelled
    from .branch_rules import collect_subtree
    from .class_followups import _free_markers, marker_left
    from .component_mapping import _general_branch_stereo_is_cited
    from .senior_class_repairs import _swap
    from .stereochemistry import relative_monocycle_configuration

    if not any(mol.GetAtomWithIdx(i).GetChiralTag() for i in atoms):
        return ''
    # The two places of a ring with r and s centres (P-93.5.1.1.2) also have small groups.
    pairs = {i for ring in mol.GetRingInfo().AtomRings() if atoms.issuperset(ring)
             and relative_monocycle_configuration(mol, Chem, ring) for i in ring}
    if len(atoms) < 16 and not pairs:
        return ''
    cuts = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondTypeAsDouble() != 1:
            continue
        for host, end in ((bond.GetBeginAtom(), bond.GetEndAtom()), (bond.GetEndAtom(), bond.GetBeginAtom())):
            if {host.GetIdx(), end.GetIdx()} <= atoms and host.IsInRing() and end.GetIdx() != root:
                branch = frozenset(collect_subtree(mol, end.GetIdx(), host.GetIdx()))
                if branch < atoms and root not in branch and (
                        6 <= len(branch) <= len(atoms) - 6 or host.GetIdx() in pairs):
                    cuts.append((abs(2 * len(branch) - len(atoms)), host.GetIdx(), end.GetIdx(), branch))
    for _balance, host, end, branch in sorted(cuts, key=lambda row: row[:3])[:3]:
        text = _arm(mol, Chem, end, host)
        free = _free_markers(mol)
        if not text or not free:
            continue
        number, word = min(free, key=lambda row: abs(ord(row[1][0]) - ord(text.lstrip('([{')[0])))
        copy = Chem.RWMol(mol)
        for atom in copy.GetAtoms():
            atom.SetIntProp('_source', atom.GetIdx())
        source = Chem.Mol(copy)
        copy.ReplaceAtom(end, Chem.Atom(number), preserveProps=True)
        for i in sorted(branch - {end}, reverse=True):
            copy.RemoveAtom(i)
        rest = copy.GetMol()
        rest = None if Chem.SanitizeMol(rest, catchErrors=True) else _labelled(source, rest, Chem, {end})
        if rest is None:
            continue
        index = {a.GetIntProp('_source'): a.GetIdx() for a in rest.GetAtoms()}
        name = _arm(rest, Chem, index[root], index[link])
        words = {word: (text, 1)}
        new = _swap(name, words) if name else ''
        if new and not marker_left(new, words) and _general_branch_stereo_is_cited(mol, Chem, atoms, new):
            return new
    return ''


_OWN_LABELS = re.compile(r'\(((?:\d+[RSrsEZ],?)+)\)-')


def _described_ylidene(text, label):
    """``text`` with the descriptor of its free valence among its own ones; those of its arms stay."""
    place = re.search(r'-(\d+)-ylidene$', text)
    locant = place[1] if place else '1' if text[:1].isdigit() else ''
    head = _OWN_LABELS.match(text)
    if head is None:
        return f'({locant}{label})-{text}'
    rows = sorted([*head[1].split(','), (locant or '1') + label], key=lambda row: (int(row[:-1]), row[-1]))
    return f"({','.join(rows)})-{text[head.end():]}"


def _ylideneamino(mol, Chem, root):
    """P-93.5.1.4.2.1: an ylideneamino arm with the descriptor of its C=N bond, or ''."""
    from .formatting import enclose_name_unit
    from .modified_acid_names import arm_text
    from .ring_frames import _without_junction
    from .stereochemistry import assigned_bond_stereochemistry

    atom = mol.GetAtomWithIdx(root)
    double = next((b for b in atom.GetBonds() if b.GetBondTypeAsDouble() == 2 and b.GetStereo()), None)
    if atom.GetAtomicNum() != 7 or atom.IsInRing() or double is None:
        return ''
    carbon = double.GetOtherAtomIdx(root)
    label = next((d for a, b, d in assigned_bond_stereochemistry(mol, Chem) if {a, b} == {carbon, root}), '')
    plain = _without_junction(mol, Chem, carbon, root)
    link = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != carbon)
    text = arm_text(plain, Chem, root, link) if plain is not None and label else ''
    if text[:1] not in ('(', '[', '{') or not text.endswith(('ylidene)amino', 'ylidene]amino', 'ylidene}amino')):
        return ''
    return enclose_name_unit(_described_ylidene(text[1:-len(')amino')], label)) + 'amino'


def _carbonate(mol, Chem, row):
    from .formatting import prefix_alphabetization_key

    one, two = _arm(mol, Chem, row[0], row[1]), _arm(mol, Chem, row[5], row[4])
    if not one or not two:
        return ''
    if one == two:
        from .formatting import enclose_name_unit

        return ('di' + one if one.isalpha() else 'bis' + enclose_name_unit(one)) + ' carbonate'
    return ' '.join(sorted((one, two), key=prefix_alphabetization_key)) + ' carbonate'


def _sulfonate(mol, Chem, row):
    from .class_followups import _name, _side

    organyl, gone = _arm(mol, Chem, row[0], row[1]), _side(mol, row[0], row[1])
    if not organyl:
        return ''
    copy = Chem.RWMol(mol)
    copy.GetAtomWithIdx(row[1]).SetNoImplicit(False)
    acid = _name(copy, Chem, gone)
    return f"{organyl} {acid.removesuffix('ic acid')}ate" if acid.endswith('sulfonic acid') else ''


def _sulfate(mol, Chem, row):
    if text := _hydroxylamine_sulfonic(mol, Chem, row, 'ic acid'):
        return text
    organyl = _arm(mol, Chem, row[0], row[1])
    return f'{organyl} hydrogen sulfate' if organyl else ''


def _carbamate(mol, Chem, row):
    from .formatting import format_prefixes

    organyl, arms = _arm(mol, Chem, row[0], row[1]), [_arm(mol, Chem, i, row[4]) for i in row[5:7]]
    if not organyl or not all(arms):
        return ''
    return f"{organyl} {format_prefixes([('N', text) for text in arms], hierarchical_enclosures=True)}carbamate"


def _sulfamic(mol, Chem, row):
    """P-67.1.2.4.1.1 and P-41: C=N-SO2-OH is an ylidene derivative of sulfamic acid."""
    text = _arm(mol, Chem, row[1], row[2])
    if not text.endswith(('ylidene)amino', 'ylidene]amino', 'ylidene}amino')):
        return ''
    text = text.removesuffix('amino')
    return (text[1:-1] if text[1:-1].isalpha() else text) + 'sulfamic acid'
