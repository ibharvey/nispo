"""Last check of the parent among chains, rings and ions (P-41, P-44.1.1, P-44.3.2, P-45.2.1, P-51.3.1).

A general route may stop at the first complete name. Each check asks for one
senior reading of the same graph and returns it only when its name shows the
larger group count, the longer chain or the further prefixes of the rule.
"""
from __future__ import annotations

import re

from .class_followups import _HALIDE, _ester_words, _matches, _name, _side
from .constants import ROOTS
from .modified_acid_names import arm_text, split_prefixes
from .sulfo_group_prefixes import acid_with_sulfo_groups_name

_ESTER = '[#6;!$(C=[O,S,N])][OX2;!R][CX3;!R](=[OX1])[#6]'
_RING_ACID = '[P;X4;R;$(P[O,N,S;R])](=[OX1])[OX2H1]'
# Classes before the esters, or esters that take another form (P-41).
_BEFORE_ESTERS = ('[CX3](=[OX1])[OX2H1,OX1-]', '[P,S,As,Se,Te,B;!R][O,S;H1,-1]', '[C,S,P](=[OX1])[F,Cl,Br,I]',
                  '[CX3;!R](=[OX1])[OX2][CX3,P,S,N]', '[#6;+,-]', '[CX3;!R](=[O,S])[S,Se,Te]', '[CX3;!R](=[S,Se,Te])[O,S]')
_CARBONYL = frozenset({'ketone', 'pseudoketone', 'lactam', 'lactone'})
_STAND_INS = (('piperidin-1-yl', 'N1CCCCC1'), ('morpholin-4-yl', 'N1CCOCC1'), ('azepan-1-yl', 'N1CCCCCC1'))
_CHALCOGEN_HYDRIDE = {16: 'sulfane', 34: 'selane', 52: 'tellane'}
_FRONT = re.compile(r"\((?:[0-9a-z'′]*[RSrsEZ],?)+\)-")
_CHAIN_ACID = re.compile(r"(?P<stem>[a-z]+?)(?:an?)?(?:-[0-9,]+-(?:di|tri|tetra|penta|hexa)?(?:en|yn)|en)*(?:oic acid|oate)$")
_COMPOUND_METHYL = re.compile(r'methyl[)\]}]')
_SIZE = {root: size for size, root in ROOTS.items()}


def _plain(mol, Chem, atoms=140):
    return (mol.GetNumHeavyAtoms() <= atoms and not mol.GetStereoGroups() and len(Chem.GetMolFrags(mol)) == 1
            and not any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()))


def _keep_side(copy, Chem, end, old, new):
    """Let ``new`` take the place of ``old`` as the reference atom of the double bond at ``end``."""
    for bond in copy.GetAtomWithIdx(end).GetBonds():
        atoms = list(bond.GetStereoAtoms())
        if old in atoms:
            atoms[atoms.index(old)] = new
            stereo = Chem.BondStereo
            label = {stereo.STEREOE: stereo.STEREOTRANS, stereo.STEREOZ: stereo.STEREOCIS}.get(
                bond.GetStereo(), bond.GetStereo())     # the reference atoms of E and Z are the senior ones
            bond.SetStereoAtoms(*atoms)
            bond.SetStereo(label)


def _related_name(mol, Chem, change):
    """Name of an edited copy when the atoms that stay keep their descriptors, else ''."""
    from .senior_class_repairs import _same_labels

    source = Chem.RWMol(mol)
    for atom in source.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    copy = Chem.RWMol(source)
    for i in sorted(set(change(copy)), reverse=True):
        copy.RemoveAtom(i)
    for atom in copy.GetAtoms():
        if not atom.HasProp('_source'):
            atom.SetIntProp('_source', -1)
    related = copy.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True):
        return ''
    if any(b.GetStereo() for b in related.GetBonds()):
        Chem.SetDoubleBondNeighborDirections(related)       # a new ligand has no direction yet
    if not _same_labels(source, related, Chem, {-1}):
        return ''
    return _name(Chem.RWMol(related), Chem)


def _prefixes(name):
    """The detachable prefixes of the parent of ``name``, or ()."""
    split = split_prefixes(_FRONT.sub('', name, count=1))
    return split[0] if split else ()


def _chain_size(name):
    """The number of carbon atoms of a chain acid or ester parent, or 0."""
    split = split_prefixes(_FRONT.sub('', name, count=1))
    if split is None or not split[0]:
        return 0
    match = _CHAIN_ACID.match(split[1])
    return _SIZE.get(match['stem'], 0) if match else 0


def ester_beside_ring_acid_name(mol, Chem, name):
    """P-41 and P-65.6.3.5: an ester is senior to the pseudoketone P=O of a ring with OH on phosphorus."""
    from .prefix_presentation import normalize_enclosing_marks
    from .polyol_ester_words import partial_ester_atoms
    from .senior_class_repairs import _exchanged_name

    if ' ' in name or not _matches(mol, _ESTER):
        return ''
    junior = partial_ester_atoms(mol)
    if any(row[0] not in junior for q in _BEFORE_ESTERS for row in _matches(mol, q)):
        return ''
    cuts = [(row[0], row[2]) for row in _matches(mol, _RING_ACID)]
    if not cuts:
        return ''
    new = normalize_enclosing_marks(_exchanged_name(mol, Chem, cuts, []))
    return new if ' ' in new and new.endswith('ate') else ''


def ring_cation_name(mol, Chem, name):
    """P-41 and P-73.7: a ring cation is senior to the rings and chains that ``name`` hangs it on."""
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_components
    from .senior_class_repairs import _exchanged_name

    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(charged) != 1 or not re.search(r'-ium-[0-9]+-yl', name) or name.endswith('ium'):
        return ''
    centre = charged[0]
    if centre.GetFormalCharge() != 1 or centre.GetAtomicNum() != 7 or not centre.IsInRing():
        return ''
    ring = next(atoms for atoms, _blocks in ring_components(mol) if centre.GetIdx() in atoms)
    arms = [(i, n.GetIdx()) for i in ring for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in ring]
    cuts = [(host, root) for host, root in arms if any(mol.GetAtomWithIdx(i).IsInRing() for i in _side(mol, root, host))]
    new = normalize_enclosing_marks(_exchanged_name(mol, Chem, cuts, [])) if cuts else ''
    return (thioacid_prefix_name(mol, Chem, new) or new) if new.endswith('ium') else ''


def thioacid_prefix_name(mol, Chem, name):
    """P-65.2.1.6 and P-73.7: -CO-SH beside a cation is the prefix sulfanylcarbonyl, placed as carboxy is."""
    from .class_followups import exchange

    rows = _matches(mol, '[CX3;!R](=[OX1])[SX2H1]')
    if not rows or not any(a.GetFormalCharge() > 0 for a in mol.GetAtoms()) or _matches(
            mol, '[CX3](=[OX1])[OX2H1,OX1-]'):
        return ''

    def change(copy):
        for _carbon, _oxo, sulfur in rows:
            copy.GetAtomWithIdx(sulfur).SetAtomicNum(8)
        return ()
    related = _related_name(mol, Chem, change)
    if related.count('carboxy') != 1 or not related.endswith('ium'):
        return ''
    return exchange(related, {'carboxy': 'sulfanylcarbonyl'})


def acyl_chain_ketone_name(mol, Chem, name):
    """P-64.3.2 and P-64.7.2: the chain with more C=O groups than the ring on whose nitrogen atom it ends.

    A saturated amine ring stands for the ring of the acyl group.
    """
    from .class_followups import exchange
    from .extended_inventory import selection_inventory
    from .group_count_parents import _cited, _supported
    from .polyol_ester_words import _chain_groups

    cited = _cited(name)
    if cited is None or cited[0] != 'one' or 'oyl' not in name and 'acetyl' not in name or not _supported(mol, Chem):
        return ''
    inventory = selection_inventory(mol)
    groups = inventory.principal
    if not inventory.supported or not {g.kind for g in groups} <= _CARBONYL:
        return ''
    chain = frozenset(g.center for g in groups if not mol.GetAtomWithIdx(g.center).IsInRing())
    if not cited[1] < len(chain) <= 6:
        return ''
    best = max(_chain_groups(mol, chain), key=len, default=())
    arms = [(i, n.GetIdx()) for i in best for n in mol.GetAtomWithIdx(i).GetNeighbors()
            if n.GetAtomicNum() == 7 and n.IsInRing()]
    if len(best) <= cited[1] or not arms:
        return ''
    words = [arm_text(mol, Chem, root, host) for host, root in arms]
    free = [row for row in _STAND_INS if not any(row[0] in text for text in (name, *words))]
    if not all(words) or len(free) < len(arms):
        return ''
    texts = {word: text for (word, _ring), text in zip(free, words)}

    def change(copy):
        gone = set()
        for (_word, ring), (host, root) in zip(free, arms):
            gone |= _side(mol, root, host)
            start = copy.GetNumAtoms()
            copy.InsertMol(Chem.MolFromSmiles(ring))
            copy.AddBond(host, start, Chem.BondType.SINGLE)
        return gone
    new = exchange(_related_name(mol, Chem, change), texts)
    found = _cited(new)
    return new if found is not None and found[0] == 'one' and found[1] > cited[1] else ''


def multiplied_aminium_name(mol, Chem, name):
    """P-51.3.1 and P-73.5.1.2: equal aminium units on one symmetrical group are multiplied."""
    from .multiplicative_units import multiplicative_decision

    if not name.endswith('aminium') or 'aminiumyl' not in name:
        return ''
    method = multiplicative_decision(mol, Chem)
    return method.name if method is not None else ''


def longer_acid_chain_name(mol, Chem, name):
    """P-44.3.2 and P-65.1.2.2: the longest chain with the most acid groups is the parent.

    Formic acid and its hydrogen atom are no parent for a chain that ends in -COOH.
    """
    from .mapped_principal_general import mapped_principal_decision
    from .prefix_presentation import normalize_enclosing_marks

    formic = re.search(r'[-)\]}a-z]formic acid$', name)
    size = 1 if formic else _chain_size(name) if name.endswith('oic acid') else 0
    if not size or 'peroxy' in name:
        return ''
    method = mapped_principal_decision(mol, Chem)
    if method is None:
        return ''
    new = normalize_enclosing_marks(method.name)
    return new if _chain_size(new) > size and new.endswith('dioic acid') >= name.endswith('dioic acid') else ''


def ester_of_fuller_acid_name(mol, Chem, name):
    """P-65.6.3.3.1 and P-45.2.1: the acid part of an ester has the parent that its acid has.

    The acid may name a chain with more substituents, or a longer one.
    """
    from .prefix_presentation import normalize_enclosing_marks

    organyl, _space, old = name.rpartition(' ')
    size = _chain_size(old) if organyl and ' ' not in organyl and _COMPOUND_METHYL.search(old) else 0
    rows = _matches(mol, _ESTER)
    if not size or len(rows) != 1 or len(_matches(mol, '[CX3;!R](=[OX1])[OX2,OX1-]')) != 1:
        return ''
    root, link, *_rest = rows[0]

    def change(copy):
        copy.GetAtomWithIdx(link).SetNoImplicit(False)
        return _side(mol, root, link)
    new = _ester_words(_related_name(mol, Chem, change), organyl).rpartition(' ')[2]
    if (_chain_size(new), len(_prefixes(new))) <= (size, len(_prefixes(old))):
        return ''
    return normalize_enclosing_marks(f'{organyl} {new}')


_SMALL_HYDRAZIDES = (('[CX3;H1](=[OX1])[NX3;!R][NX3,NX2;!R]', 'formohydrazide'), ('[NX2](=[OX1])[NX3;!R][NX3,NX2;!R]', 'nitrous hydrazide'),
                     ('[NX3+](=[OX1])([NX3;!R][NX3,NX2;!R])[OX1-]', 'nitric hydrazide'))


def small_hydrazide_name(mol, Chem, name):
    """P-66.3.1 and P-67.1.2.6.3: a hydrazide of formic, nitrous or nitric acid bears every ligand as an N or N′ prefix.

    The acetyl group stands for the acyl group of the acid.
    """
    if name.endswith((' acid', 'amide', 'hydrazide', 'ate')):
        return ''
    found = [(row, word) for smarts, word in _SMALL_HYDRAZIDES for row in _matches(mol, smarts)]
    if len({row[0] for row, _word in found}) != 1 or len(_matches(mol, '[C,S,P](=[O,S])[NX3][NX3,NX2]')) > (
            found[0][1] == 'formohydrazide'):
        return ''
    (centre, *_rest), word = found[0]

    def change(copy):
        copy.GetAtomWithIdx(centre).SetAtomicNum(6)
        copy.GetAtomWithIdx(centre).SetFormalCharge(0)
        if word == 'nitric hydrazide':
            oxide = copy.GetAtomWithIdx(found[0][0][-1])
            oxide.SetAtomicNum(6)
            oxide.SetFormalCharge(0)
            oxide.SetNoImplicit(False)
        else:
            copy.AddBond(centre, copy.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
        return ()
    text = _related_name(mol, Chem, change)
    return text.removesuffix('acetohydrazide') + word if text.endswith('acetohydrazide') and ' ' not in text else ''


_ISOCYANO_HYDRIDE = '[Si,Ge,Sn,Pb,B,$([SX2H1]),$([SeX2H1]),$([TeX2H1]);!R][NX2+]#[CX1-]'


def isocyano_hydride_name(mol, Chem, name):
    """P-61.9: isocyano is a prefix on the parent hydride of its atom, placed as isocyanato is."""
    if not name.endswith(' isocyanide'):
        return ''
    rows = _matches(mol, _ISOCYANO_HYDRIDE)
    if len(rows) != 1:
        return ''
    host, nitrogen, carbon = rows[0]
    if mol.GetAtomWithIdx(host).GetAtomicNum() in _CHALCOGEN_HYDRIDE:
        return 'isocyano' + _CHALCOGEN_HYDRIDE[mol.GetAtomWithIdx(host).GetAtomicNum()]

    def change(copy):
        for i in (nitrogen, carbon):
            copy.GetAtomWithIdx(i).SetFormalCharge(0)
        copy.GetBondBetweenAtoms(nitrogen, carbon).SetBondType(Chem.BondType.DOUBLE)
        copy.AddBond(carbon, copy.AddAtom(Chem.Atom(8)), Chem.BondType.DOUBLE)
        return ()
    related = _related_name(mol, Chem, change)
    return related.replace('isocyanato', 'isocyano') if related.count('isocyanato') == 1 and ' ' not in related else ''


_ACYL_HALIDE = '[$([CX3;!R](=[OX1])[#6,$([NX3;R])]),$([SX4;!R](=[OX1])(=[OX1])[NX3;R])][F,Cl,Br,I;X1]'


def acyl_halide_name(mol, Chem, name):
    """P-65.5.1.1: an acid halide on a carbon chain or ring, or on a ring nitrogen atom, takes the name of its acid."""
    rows = _matches(mol, _ACYL_HALIDE)
    if len(rows) != 1 or name.endswith(('ide', 'acid', 'ate')) or _matches(mol, '[C,S,P](=[OX1])[OX2,OX1-]'):
        return ''
    halogen = rows[0][1]
    word = _HALIDE[mol.GetAtomWithIdx(halogen).GetAtomicNum()]
    acid = _related_name(mol, Chem, lambda copy: copy.GetAtomWithIdx(halogen).SetAtomicNum(8) or ())
    for old, new in (('carboxylic acid', 'carbonyl '), ('ic acid', 'yl ')):
        if acid.endswith(old):
            return acid.removesuffix(old) + new + word
    return ''


_RING_OXIME = '[#6;R]=[NX2;!R][OX2;!R]'


def ring_oxime_name(mol, Chem, name):
    """P-68.3.1.1.2 and P-52.2.4.1: the oxime of a ring ketone is the N-hydroxy imine of the ring with its fusion name.

    A small ring on nitrogen stands for the hydroxy or organyloxy group.
    """
    from .senior_class_repairs import _swap

    if not re.search(r'oxy[)\]}]*imino', name) or 'cyclo[' not in name or name.endswith(('acid', 'ate', 'one', 'amide', 'ol', 'amine')):
        return ''
    rows = _matches(mol, _RING_OXIME)
    texts = {arm_text(mol, Chem, oxygen, nitrogen) for _carbon, nitrogen, oxygen in rows}
    size, marker = next(((n, word) for n, word in ((3, 'cyclopropyl'), (4, 'cyclobutyl'))
                         if word not in name and word.removesuffix('yl') not in name), (0, ''))
    if len(texts) != 1 or not all(texts) or not size:
        return ''

    def change(copy):
        gone = set()
        for _carbon, nitrogen, oxygen in rows:
            gone |= _side(mol, oxygen, nitrogen)
            ring = [copy.AddAtom(Chem.Atom(6)) for _ in range(size)]
            for a, b in zip(ring, ring[1:] + ring[:1]):
                copy.AddBond(a, b, Chem.BondType.SINGLE)
            copy.AddBond(nitrogen, ring[0], Chem.BondType.SINGLE)
            _keep_side(copy, Chem, nitrogen, oxygen, ring[0])
        return gone
    related = _related_name(mol, Chem, change)
    return _swap(related, {marker: (texts.pop(), 1)}) if related.endswith('imine') else ''


def ring_thioamide_name(mol, Chem, name):
    """P-66.1.4.1.1: a thioamide group on a ring is the suffix carbothioamide, not a substituted methanethioamide.

    The amide lends the name; every sulfur atom that is exchanged is C=S."""
    from .senior_class_repairs import _swap

    if not name.endswith('methanethioamide') or not _matches(mol, '[#6;R][CX3;!R](=[SX1])[NX3]') or _matches(
            mol, '[#6]=[OX1]'):
        return ''

    def change(copy):
        for _carbon, sulfur in _matches(mol, '[#6]=[SX1]'):
            copy.GetAtomWithIdx(sulfur).SetAtomicNum(8)
        return ()
    text = _related_name(mol, Chem, change)
    for old, new in (('carboxamide', 'carbothioamide'), ('benzamide', 'benzenecarbothioamide')):
        if text.endswith(old):
            text = _swap(text, {'oxo': ('sulfanylidene', 1)}) if 'oxo' in text else text
            if old == 'benzamide' and any(locant[:1].isdigit() for locant, _text in _prefixes(text)):
                new = 'benzene-1-carbothioamide'
            return text[:-len(old)] + new if text and 'oxo' not in text else ''
    return ''


def carbamate_chain_name(mol, Chem, name):
    """P-51.4.1.1, P-51.4.1.3: a carbamic ester on a chain with four or more heterounits is an ester of the 'a' acid.

    The nitrogen atom beside the acid carbon atom counts, as it does in the 'a' names of the acids and amides."""
    rows = _matches(mol, '[#6][OX2;!R][CX3;!R](=[OX1])[NX3;!R]')
    organyl, _space, acid = name.partition(' ')
    if len(rows) != 1 or not name.endswith('carbamate') or ' ' in acid:
        return ''
    root, oxygen, *_rest = rows[0]
    text = _related_name(mol, Chem, lambda copy: _side(mol, root, oxygen))
    return f"{organyl} {text.removesuffix('-1-oic acid')}-1-oate" if text.endswith('-1-oic acid') else ''


_CHECKS = (acyl_halide_name, carbamate_chain_name, ring_thioamide_name, acid_with_sulfo_groups_name, ring_oxime_name,
           isocyano_hydride_name, small_hydrazide_name, ester_beside_ring_acid_name, ring_cation_name,
           thioacid_prefix_name, acyl_chain_ketone_name, multiplied_aminium_name, longer_acid_chain_name,
           ester_of_fuller_acid_name)


def senior_parent_name(mol, Chem, name):
    """The name on the senior parent when one of the checks finds it, or ''."""
    if not name or not _plain(mol, Chem):
        return ''
    return next((new for check in _CHECKS if (new := check(mol, Chem, name))), '')
