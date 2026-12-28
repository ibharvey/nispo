"""Last check that a general name cites the senior class as its suffix (P-41).

The general routes give up the suffix when some other group of the molecule is
outside their inventory: an acylsulfanyl, cyanato or diazo group next to a
carboxylic acid. Such a group is always a detachable prefix there. It is
exchanged for a halogen that the molecule lacks (a diazo group for =S), the
related compound is named, and the prefix takes the place of the marker.
"""
from __future__ import annotations

import re

from .formatting import _prefix_needs_parentheses, format_prefixes
from .modified_acid_names import (
    _CLOSING, _MULTIPLIERS, _PLAIN_PREFIX, _enclosed_end, arm_text, split_prefixes,
)
from .principal_class_gate import (
    ACID, ACID_HALIDE, ALDEHYDE, AMIDE, ESTER, HYDRIDE, KETONE, NITRILE, graph_senior_class, name_suffix_class,
)

_SUFFIX = {
    ACID: re.compile(r'(?:carboxylic|oic|acetic|oxalic|formic) acid$'),
    ACID_HALIDE: re.compile(r'(?:yl|oyl|carbonyl) (?:di|tri)?(?:fluor|chlor|brom|iod)ide$'),
    ESTER: re.compile(r'yl [^ ]*(?:oate|carboxylate|carbamate|acetate)$'),
    AMIDE: re.compile(r'amide$'),
    NITRILE: re.compile(r'nitrile$'),
    ALDEHYDE: re.compile(r'(?:al|aldehyde)$'),
    KETONE: re.compile(r'one$'),
}
_SENIOR_ATOMS = {
    ACID: '[#6][CX3](=[OX1])[OX2H1]',
    ACID_HALIDE: '[#6][CX3](=[OX1])[F,Cl,Br,I]',
    ESTER: '[#6,#7][CX3;!R](=[OX1])[OX2;!R][#6]',
    AMIDE: '[#6][CX3;!R](=[OX1])[NX3]',
    NITRILE: '[#6][CX2]#[NX1]',
    ALDEHYDE: '[#6][CX3;H1]=[OX1]',
    KETONE: '[#6][CX3](=[OX1])[#6]',
}
# Classes that `graph_senior_class` does not rank before the acids.
_UNRANKED = ('[#6][CX3](=[OX1])[O,S][O,S]', '[NX3][CX3](=[O,S])[OX2H1]', '[*]=[NX3+,OX2+]',
             '[P,S,As,Se,Te,Si,$([B;!R])]([O,S;H1])')
_UNLOCANTED_PARENT = re.compile(
    r'(?:acet(?:ic acid|yl|amide|onitrile|aldehyde)|formic acid|methyl(?:idene)?|(?:prop|but|pent)anedi|methan(?:one|ethione|imine)$|oxy|amino|sulfanyl|carbamate|hydrazine|diazene)')
_MULTIPLIER = re.compile(r'(?:bis|tris)(?=\()|(?:di|tri)(?=[a-z(])(?!azo)')
_HEAD = re.compile(r"\((?:(?:(?:\d+(?:\^\d+)?['′]*[a-z]?['′]*)?[RSEZrs],?)+|cis|trans)\)-"
                   r"|\[\d+\(\d+['′]+\)[EZ](?:,\d+[a-z]?['′]*[RSEZrs])*\]-")


def _exchange_rows(rows, words):
    """Prefix rows with the markers exchanged; two equal ylidene markers are one prefix."""
    out = []
    for locant, unit in rows:
        word = next((w for w, (_text, order) in words.items() if order == 2 and unit == w), None)
        if word is None:
            out.append((locant, _swap(unit, words)))
        elif rows.count((locant, unit)) != 2:
            return None
        elif (locant, words[word][0]) not in out:
            out.append((locant, words[word][0]))
    return out if all(unit for _locant, unit in out) else None


def _unlocanted(text):
    """([('', prefix)], parent) of a name such as bromo(phenyl)acetic acid, or None."""
    rows, at = [], 0
    while True:
        if _UNLOCANTED_PARENT.match(text, at):
            return rows, text[at:]
        count = 1
        multiplier = _MULTIPLIER.match(text, at)
        if multiplier:
            count, at = _MULTIPLIERS[multiplier[0]], multiplier.end()
        if text[at:at + 1] in _CLOSING:
            end = _enclosed_end(text, at)
            if end < 0:
                return None
            unit = text[at + 1:end - 1]
        else:
            unit = next((p for p in _PLAIN_PREFIX if text.startswith(p, at)), None)
            if unit is None:
                return None
            end = at + len(unit)
        rows += [('', unit)] * count
        at = end


def _swap(text, words):
    """``text`` with the marker words exchanged, in the order of citation.

    ``words`` gives (prefix, bond order) for each marker word."""
    if not any(word in text for word in words):
        return text
    if text in words:
        return words[text][0] if words[text][1] == 1 else ''
    if ' ' in text and text.endswith('ate'):
        parts = [_swap(part, words) for part in text.split(' ')]    # the organyl and acid words of an ester
        return ' '.join(parts) if all(parts) else ''
    head = _HEAD.match(text)
    if head:
        body = _swap(text[head.end():], words)
        return head[0] + body if body else ''
    split = split_prefixes(text)
    if split is None:
        return ''
    omit = not split[0]
    if omit:
        split = _unlocanted(text)
        if split is None or not split[0]:
            # A unit such as bromomethoxy keeps its one marker at the front.
            found = [word for word in words if text.startswith(word)]
            if len(found) != 1 or text.count(found[0]) != 1 or words[found[0]][1] != 1:
                return ''
            new = words[found[0]][0]
            return (f'({new})' if _prefix_needs_parentheses(new) else new) + text[len(found[0]):]
    rows, parent = split
    if any(word in parent for word in words):
        return ''
    rows = _exchange_rows(rows, words)
    if not rows:
        return ''
    return (format_prefixes(rows, hierarchical_enclosures=True, omit_locants=omit, separate_unlocanted=omit)
            + ('-' if parent[:1].isdigit() else '') + parent)


def _configuration(mol, Chem):
    from .stereochemistry import assigned_atom_stereochemistry
    return {mol.GetAtomWithIdx(i).GetIntProp('_source'): label for i, label in assigned_atom_stereochemistry(
        mol, Chem, atom_order='idx', include_pseudo=True)}


def _bond_labels(mol, Chem):
    from .stereochemistry import _indexed_bond_stereochemistry
    return {frozenset(mol.GetAtomWithIdx(i).GetIntProp('_source') for i in (a, b)): label
            for a, b, label in _indexed_bond_stereochemistry(mol, Chem)}


def _exchanged_name(mol, Chem, cuts, ylidenes, silyl=False):
    """Name with ``cuts`` [(host, root)] and ``ylidenes`` [(root, end atoms, text)] as prefixes.

    A ylidene group leaves two markers on its carbon atom. ``silyl`` adds a marker
    from the end of the alphabet, for a parent senior to silane."""
    from .branch_rules import collect_subtree
    from .class_followups import _free_markers, _name

    silyl = silyl and all(a.GetAtomicNum() != 14 for a in mol.GetAtoms())
    free, words = _free_markers(mol) + [(14, 'silyl')] * silyl, {}
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source, removed = Chem.Mol(copy), set()
    for host, root in cuts:
        text = 'oxido' if mol.GetAtomWithIdx(root).GetFormalCharge() == -1 else arm_text(mol, Chem, root, host)
        branch = set(collect_subtree(mol, root, host))
        if not text or ' ' in text or host in branch:
            return ''
        marker = next((row for row in free if words.get(row[1]) == (text, 1)), None)
        if marker is None:
            # The nearest letter keeps the order of citation, which can decide the locants.
            marker = min((row for row in free if row[1] not in words),
                         key=lambda row: abs(ord(row[1][0]) - ord(text.lstrip('([{')[0])), default=None)
        if marker is None:
            return ''
        words[marker[1]] = text, 1
        atom = copy.GetAtomWithIdx(root)
        atom.SetAtomicNum(marker[0])
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        atom.SetIsAromatic(False)
        removed |= branch - {root}
    for root, end, text in ylidenes:
        marker = next((row for row in free if words.get(row[1]) == (text, 2)), None) or next(
            (row for row in free if row[1] not in words), None)
        if marker is None:
            return ''
        words[marker[1]] = text, 2
        atom = copy.GetAtomWithIdx(root)
        atom.SetAtomicNum(marker[0])
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        host = atom.GetNeighbors()[0] if atom.GetDegree() == 1 else next(
            n for n in atom.GetNeighbors() if n.GetIdx() not in end)
        copy.GetBondBetweenAtoms(host.GetIdx(), root).SetBondType(Chem.BondType.SINGLE)
        twin = copy.AddAtom(Chem.Atom(marker[0]))
        copy.GetAtomWithIdx(twin).SetIntProp('_source', -1)
        copy.AddBond(host.GetIdx(), twin, Chem.BondType.SINGLE)
        removed |= set(end)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    if any(a.GetChiralTag() for a in mol.GetAtoms()) or any(b.GetStereo() for b in mol.GetBonds()):
        # The marker may change a rank, and then the descriptors of the name.
        kept = {a.GetIntProp('_source') for a in related.GetAtoms()} - {-1, *(root for _host, root in cuts), *(
            root for root, _end, _text in ylidenes)}
        before = {i: label for i, label in _configuration(source, Chem).items() if i in kept}
        bonds = {key: label for key, label in _bond_labels(source, Chem).items() if key <= kept}
        if before != _configuration(related, Chem) or bonds != _bond_labels(related, Chem):
            return ''
    from .class_followups import marker_left
    text = _swap(_name(Chem.RWMol(related), Chem), words)
    return '' if marker_left(text, words) else text


def _detachable(mol, Chem, senior):
    """Bonds [(host carbon, root)] to the heteroatom branches that hold no senior group."""
    from .branch_rules import collect_subtree

    rows = []
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondTypeAsDouble() != 1:
            continue
        ends = bond.GetBeginAtom(), bond.GetEndAtom()
        for host, root in (ends, ends[::-1]):
            if (host.GetAtomicNum() != 6 or root.GetAtomicNum() in {1, 6, 9, 17, 35, 53} or root.GetIsotope()
                    or root.GetAtomicNum() == 7 and not root.GetFormalCharge() and all(
                        b.GetBondTypeAsDouble() == 1 for b in root.GetBonds())
                    or root.GetDegree() < 2 or host.GetIdx() in senior or root.GetIdx() in senior):
                continue
            branch = set(collect_subtree(mol, root.GetIdx(), host.GetIdx()))
            if branch & senior or host.GetIdx() in branch or all(
                    mol.GetAtomWithIdx(i).GetAtomicNum() in {1, 6} for i in branch - {root.GetIdx()}):
                continue
            rows.append((host.GetIdx(), root.GetIdx(), branch))
    # Keep the branches that are not part of another one.
    return [(host, root) for host, root, branch in rows
            if not any(root in other and other is not branch and len(other) > len(branch) for _h, _r, other in rows)]


def _substituted_formic_acid(mol, Chem):
    """P-65.1.2: a nitroso, sulfinyl or sulfonyl group on formic acid."""
    from .class_followups import _matches
    rows = _matches(mol, '[OX2H1][CX3](=[OX1])[$([NX2]=[OX1]),$([SX3,SX4](=[OX1])[#6])]')
    if len(rows) != 1 or len(_matches(mol, '[O,S;H1]')) != 1:
        return ''
    text = arm_text(mol, Chem, rows[0][3], rows[0][1])
    if not text or ' ' in text:
        return ''
    from .prefix_presentation import normalize_enclosing_marks
    return normalize_enclosing_marks((f'({text})' if _prefix_needs_parentheses(text) else text) + 'formic acid')


_PSEUDOHALOGEN = ('[C,c][NX2]=[CX2]=[O,S,Se;X1]', '[C,c][NX2+]#[CX1-]', '[C,c][OX2,SX2,SeX2][CX2]#[NX1]')
_RING_N_OXIDE = '[n+;R2,$([n+]1aaaaa1),$([n+]1aaaa1)][OX1-]'


# P-61.8: an isocyanate as a functional class, or cut into an imine of a methanone.
_CYANATE_CLASS = re.compile(r' iso(?:thio|seleno)?cyanate$|imino[)\]}]methane?-1-(?:one|thione|selone)$')


def fused_ring_name(mol, Chem, name):
    """Name of a fused ring compound with isocyanato, cyanato ... or ring N-oxide groups.

    The same holds for a chain whose isocyanate was cited as a class. The
    groups are prefixes only (P-61.8, P-65.2.1). With a halogen in the
    place of each one the retained and preferred fusion names are found.
    """
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    rings = mol.GetRingInfo().BondRings()
    if ((len(rings) < 2 or not any(set(a) & set(b) for i, a in enumerate(rings) for b in rings[:i]))
            and not _CYANATE_CLASS.search(name) or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    cuts, owned = [], set()
    for query in _PSEUDOHALOGEN:
        for row in _matches(mol, query):
            if _matches(mol, '[CX3](=[O,S,N])[N,O,S]') and any(
                    b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(mol.GetAtomWithIdx(row[0])).GetAtomicNum() != 6
                    for b in mol.GetAtomWithIdx(row[0]).GetBonds()):
                return ''           # acyl isocyanate: a functional class name
            cuts.append(row[:2])
            owned |= set(row[1:])
    for row in _matches(mol, _RING_N_OXIDE):
        cuts.append(row)
        owned |= set(row)
    if not cuts or re.search(r'ine [^ ]+-oxide$', name) or any(mol.GetAtomWithIdx(root).GetFormalCharge() < 0
                                                  for _host, root in cuts) and (
            name_suffix_class(name) or (HYDRIDE,))[0] != HYDRIDE:
        return ''
    from .acid_class_seniority import _nitro_charges
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned - _nitro_charges(mol):
        return ''
    return normalize_enclosing_marks(_exchanged_name(mol, Chem, cuts, []))


def senior_class_name(mol, Chem, name):
    """A name whose suffix is the senior class that ``name`` cites as a prefix, or ''."""
    from .branch.hetero_atoms import _hydride_ylidene
    from .branch_rules import collect_subtree
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    if ' ' in name:
        return ''
    cited = name_suffix_class(name)
    if (mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())
            or sum(a.GetFormalCharge() for a in mol.GetAtoms())):
        return ''
    senior = graph_senior_class(mol, Chem)
    unranked = _UNRANKED
    if _matches(mol, _SENIOR_ATOMS[ACID]) and _matches(mol, '[#6]B([OX2H1])[OX2H1]'):
        senior, unranked = (ACID, 0), _UNRANKED[:-1]    # P-42.1 and P-42.3: carboxylic before boronic acid
        if _matches(mol, '[P,S,As,Se,Te,Si]([O,S;H1])'):
            return ''
    if senior is None or senior[1] or cited not in {None, (HYDRIDE, 0)} and not (
            cited[0] in {KETONE, ALDEHYDE} and (cited[1] or senior[0] == ACID and 'carboxy' in name and 'diazo' in name)
            or cited[0] == AMIDE and senior[0] == ESTER) or senior[0] not in _SUFFIX or any(_matches(mol, q) for q in unranked):
        return ''
    diazo = _matches(mol, '[#6]=[NX2+]=[NX1-]')
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - {i for row in diazo for i in row[1:]}:
        from .acid_class_seniority import _nitro_charges
        if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - {
                i for row in diazo for i in row[1:]} - _nitro_charges(mol):
            return ''
    if senior[0] == ACID and not _matches(mol, _SENIOR_ATOMS[ACID]):
        return _substituted_formic_acid(mol, Chem)
    groups = _matches(mol, _SENIOR_ATOMS[senior[0]])
    ylidenes = [(root, (end,), 'diazo') for _host, root, end in diazo]
    # A thioacyl group on a ring is one prefix (P-65.3.2.3), as in ethanethioyl.
    thioacyl = [row[:2] for row in _matches(mol, '[#6;R][CX3;!R](=[SX1])[#6,F,Cl,Br,I]')
                if arm_text(mol, Chem, row[1], row[0]).endswith('thioyl')]
    if senior[0] < ALDEHYDE or cited not in {None, (HYDRIDE, 0)}:
        ylidenes += [(root, (), {16: 'sulfanylidene', 34: 'selanylidene', 52: 'tellanylidene'}[
            mol.GetAtomWithIdx(root).GetAtomicNum()]) for carbon, root in _matches(
                mol, '[CX3;$([CX3]([#6,#1])),$([CX3;H1])]=[SX1,Se;X1,Te;X1]') if all(carbon != row[1] for row in thioacyl)]
    for host, root in _matches(mol, '[#6;!R]=[PX4;!R;$(P([#6])([#6])[#6])]'):
        # P-68.3.2.3.2: a phosphorane is a phosphanylidene prefix beside a senior class.
        text = _hydride_ylidene(mol, root, host)
        if text.endswith('phosphanylidene') and not any(
                i in collect_subtree(mol, root, host) for row in groups for i in row):
            ylidenes.append((root, tuple(set(collect_subtree(mol, root, host)) - {root}), text))
    cuts = _detachable(mol, Chem, {i for row in groups for i in row[1:]} | {row[0] for row in ylidenes})
    cuts += [row for row in thioacyl if row not in cuts]
    if not groups or not cuts and not ylidenes or senior[0] == ESTER and not diazo:
        return ''
    new = _exchanged_name(mol, Chem, cuts, ylidenes, silyl=True)
    return normalize_enclosing_marks(new) if _SUFFIX[senior[0]].search(new) else ''


def _cation_cut(mol, Chem, cation, acid):
    """(host carbon, root) of the prefix that holds ``cation``, seen from the acid carbon atom, or None."""
    path = Chem.GetShortestPath(mol, cation, acid)
    # P-44.3: the carbon atom of an acyclic C=N(+) group belongs to the chain behind it, not to an arm of that chain.
    chain = mol.GetBondBetweenAtoms(*path[:2]).GetBondTypeAsDouble() == 2 if len(path) > 1 else False
    for root, host in zip(path, path[1:]):
        bond = mol.GetBondBetweenAtoms(root, host)
        if chain and root != cation:
            chain = all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing()
                        for i in (root, host))
            if chain:
                continue
        if bond.IsInRing() or bond.GetBondTypeAsDouble() != 1 or mol.GetAtomWithIdx(host).GetAtomicNum() != 6:
            continue
        return (host, root) if host != acid else None
    return None


def zwitterion_acid_name(mol, Chem, name):
    """P-41, P-73.3 and P-74.1.3: an anion is senior to a cation, so -COO(-) is the suffix and the cation a prefix."""
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import _settled
    from .branch_rules import collect_subtree
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    acids = _matches(mol, '[#6][CX3](=[OX1])[OX1-]')
    if (len(acids) != 1 or ' ' in name or mol.GetNumHeavyAtoms() > 70 or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1 or sum(a.GetFormalCharge() for a in mol.GetAtoms())
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())
            or _matches(mol, '[CX3;!$(C[OX1-])](=O)[OX2H1]')
            or _matches(mol, '[CX4;!R][CX3;!R](=[NX3+;!R])[NX3+0]')):    # P-44.3: that carbon atom is in the chain
        return ''
    _owner, acid, _oxo, oxygen = acids[0]
    if any(all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing()
               for i in Chem.GetShortestPath(mol, row[0], acid)) for row in _matches(mol, '[CX3;!R]=[N,O,P,S;+;!R]')):
        return ''                           # the same for =NH2(+) on the chain of the acid
    charges = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - {oxygen} - _nitro_charges(mol)
    if len(charges) != 1 or _AMINO_ACID_ANION.search(name) or 'iumylidene' in name and _settled(name):
        return ''                           # the anion is the parent and the ring of the cation has its hydrogen
    if re.search(r'carb(?:oxamido|onyl)[)\]}]', name) and name.endswith('ate'):
        return ''
    from .phane_ring_ions import cationic_phane_arm
    phane = cationic_phane_arm(mol, Chem, acid)
    cut = phane[:2] if phane and phane[0] != acid else _cation_cut(mol, Chem, next(iter(charges)), acid)
    if cut is None or acid in collect_subtree(mol, cut[1], cut[0]):
        return ''
    neutral = Chem.RWMol(mol)
    neutral.GetAtomWithIdx(oxygen).SetFormalCharge(0)
    neutral.GetAtomWithIdx(oxygen).SetNoImplicit(False)
    neutral = neutral.GetMol()
    if Chem.SanitizeMol(neutral, catchErrors=True):
        return ''
    text = normalize_enclosing_marks(_exchanged_name(neutral, Chem, [cut], [], silyl=True))
    return re.sub('ic acid$', 'ate', text) if re.search('(?:oic|acetic|carboxylic) acid$', text) else ''


# P-103.2: the anion of a retained amino acid name, with nothing cited as an acyl prefix ending in 'carbonyl'.
_AMINO_ACID_ANION = re.compile(r'^(?!.*carbonyl[)\]}]).*(?:in|tophan)ate$')


_ESTER = '[CX4,c;!$(C=[O,S,N])][OX2;!R][CX3;!R;$([CX3][#6])](=[OX1])'
_STANDARD_ESTER = re.compile(r'(?P<organyl>[^ ]+yl(?:ene)?) (?P<count>di|tri|tetra)butanoate')
_UNSATURATED_ACID = re.compile(r'(?:\((?:\d+[EZ],?)+\)-)?[a-z]+-[\d,]+-(?:di|tri|tetra|penta|hexa)?enoate')
_BIS = {'di': 'bis', 'tri': 'tris', 'tetra': 'tetrakis'}


def ylidene_on_nitrogen(mol, Chem, carbon, nitrogen):
    """P-61.2.2 and P-93.4.2.1: the ylidene prefix, with its descriptor, of C in C=N, or ''."""
    from .branch.hetero_atoms import _imine_carbon_ylidene
    from .parent_rules import _with_ylidene_descriptor
    from .ring_parents import ring_branch_prefix
    from .stereochemistry import assigned_bond_stereochemistry

    ring = mol.GetAtomWithIdx(carbon).IsInRing()
    text = (ring_branch_prefix(mol, Chem, carbon, nitrogen, None, last_resort=True)[0] if ring
            else _imine_carbon_ylidene(mol, carbon, nitrogen))
    if text == 'phenylmethylidene':
        text = 'benzylidene'        # P-29.6.1; its own letter gives the order of citation (P-14.5)
    if not text.endswith('ylidene'):
        return ''
    if mol.GetBondBetweenAtoms(carbon, nitrogen).GetStereo():
        label = next((d for a, b, d in assigned_bond_stereochemistry(mol, Chem) if {a, b} == {carbon, nitrogen}), '')
        if not label or re.search(r'\([0-9]+H\)-ylidene$', text):
            return ''
        text = _with_ylidene_descriptor(text, label)
    return text


def ylidene_cyanamide_name(mol, Chem, name):
    """P-66.1.6.2 and P-41: NC-N=C is an ylidene derivative of cyanamide, senior to an imine."""
    from .class_followups import _matches
    from .formatting import enclose_name_unit

    if 'cyano' not in name:
        return ''
    rows = _matches(mol, '[CX3;+0]=[NX2;+0;!R][CX2;!R]#[NX1;+0]')
    if len(rows) != 1 or len(_matches(mol, 'C#N')) != 1 or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return ''
    carbon, nitrogen = rows[0][:2]
    cited = name_suffix_class(name)
    if cited is not None and cited[0] <= AMIDE or cited is None and not name.endswith(('imine', 'ane', 'ene')):
        return ''
    if not mol.GetAtomWithIdx(carbon).IsInRing() and any(
            n.GetAtomicNum() == 7 and n.GetIdx() != nitrogen for n in mol.GetAtomWithIdx(carbon).GetNeighbors()):
        return ''                   # an amidine or guanidine, itself senior
    text = ylidene_on_nitrogen(mol, Chem, carbon, nitrogen)
    if not text:
        return ''
    return (text if text.isalpha() else enclose_name_unit(text)) + 'cyanamide'


def equal_ester_name(mol, Chem, name):
    """Esters of one polyol with two to four equal acids (P-65.6.3.3.2.2).

    The polyol part is named on the butanoate, whose multiplied form is
    general; the acid is named alone. Unsaturated and configured acids then
    keep the same form: 2-hydroxypropane-1,3-diyl di[(9Z)-octadec-9-enoate].
    """
    from .branch_rules import collect_subtree
    from .class_followups import _matches, _name
    from .formatting import enclose_name_unit
    from .prefix_presentation import normalize_enclosing_marks

    rows = _matches(mol, _ESTER)
    if (not 2 <= len(rows) <= 4 or _MULTIPLIED_ESTER.search(name) or mol.GetStereoGroups()
            or mol.GetNumHeavyAtoms() > 200 or len(Chem.GetMolFrags(mol)) != 1
            or len(_matches(mol, '[CX3](=[OX1])[O,N,S]')) != len(rows)
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms())):
        return ''
    source = Chem.RWMol(mol)
    for atom in source.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    acids, removed, copy = set(), set(), Chem.RWMol(source)
    for _host, oxygen, carbon, _oxo in rows:
        part = set(collect_subtree(mol, carbon, oxygen))
        if oxygen in part or part & removed or not 4 <= len(part):
            return ''
        acid = Chem.RWMol(source)
        for idx in sorted({a.GetIdx() for a in mol.GetAtoms()} - part - {oxygen}, reverse=True):
            acid.RemoveAtom(idx)
        end = next(a for a in acid.GetAtoms() if a.GetIntProp('_source') == oxygen)
        end.SetNoImplicit(False)
        acid = acid.GetMol()
        if Chem.SanitizeMol(acid, catchErrors=True) or not _same_labels(source, acid, Chem, set()):
            return ''
        acids.add(Chem.MolToSmiles(acid))
        alpha = next(n.GetIdx() for n in mol.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() == 6)
        copy.RemoveBond(carbon, alpha)
        end = carbon
        for _step in range(3):
            new = copy.AddAtom(Chem.Atom(6))
            copy.GetAtomWithIdx(new).SetIntProp('_source', -1)
            copy.AddBond(end, new, Chem.BondType.SINGLE)
            end = new
        removed |= part - {carbon, _oxo}
    if len(acids) != 1 or acids == {'CCCC(=O)O'}:
        return ''
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(source, related, Chem, {-1}):
        return ''
    match = _STANDARD_ESTER.fullmatch(_name(Chem.RWMol(related), Chem))
    acid = _name(Chem.RWMol(Chem.MolFromSmiles(acids.pop())), Chem)
    if match is None or not acid.endswith(('oic acid', 'ylic acid', 'acetic acid')) or acid.count(' ') != 1:
        return ''
    acid = acid[:-len('ic acid')] + 'ate'
    if acid.isalpha():
        return ''
    count = match['count'] if _UNSATURATED_ACID.fullmatch(acid) else _BIS[match['count']]
    return normalize_enclosing_marks(f"{match['organyl']} {count}{enclose_name_unit(acid)}")


_MULTIPLIED_ESTER = re.compile(r' (?:di|tri|tetra|bis|tris|tetrakis)[a-z\[({].*ate[\])}]?$')


def _same_labels(source, related, Chem, ignored):
    """Whether the kept atoms and bonds have the descriptors of the source."""
    kept = {a.GetIntProp('_source') for a in related.GetAtoms()} - ignored
    after = {key: label for key, label in _bond_labels(related, Chem).items() if key <= kept}
    return ({i: label for i, label in _configuration(source, Chem).items() if i in kept}
            == {i: label for i, label in _configuration(related, Chem).items() if i in kept}
            and {key: label for key, label in _bond_labels(source, Chem).items() if key <= kept} == after)
