"""The name on the parent that the structure asks for, when a finished name stands on another one.

Several writers offer whole names without a comparison of parents, and the last of them takes what it gets: a
urea as a benzene, an ester as a pyran. :mod:`parent_decision` settles the parent on the structure alone. Only when
``name`` visibly cites a junior class, fewer groups, or an acid or amide on another parent is the structure cut
around the decided one: every arm is named by itself, a marker holds its place while the small rest is named, and
the prefixes go back into that name. An ester is named from its acid (P-65.6.3.3.1). A step that fails leaves the
name as it was.
"""
from __future__ import annotations

import re
from contextvars import ContextVar

from .parent_decision import ACID, ALDEHYDE, AMIDE, AMINE, ESTER, HYDRAZIDE, HYDROXY, IMINE, KETONE, NITRILE, decide_parent

_ACTIVE = ContextVar('nispo_decided_parent', default=0)
_MAX_ATOMS, _MAX_PARENTS = 120, 4

_CLASS = {
    ACID: re.compile(r'acid$'),
    ESTER: re.compile(r'(?:ate|ite)$'),
    AMIDE: re.compile(r'(?:amide|urea|guanidine|amidine|diamide)$'),
    HYDRAZIDE: re.compile(r'(?:hydrazide|hydrazonamide)$'),
    NITRILE: re.compile(r'nitrile$'),
    ALDEHYDE: re.compile(r'(?:al|aldehyde)$'),
    KETONE: re.compile(r'(?:one|quinone|thione|selone)$'),
    HYDROXY: re.compile(r'(?:ol|catechol)$'),
    AMINE: re.compile(r'(?:amine|aniline)$'),
    IMINE: re.compile(r'imine$'),
}
# The senior group of each class as a prefix.
_AS_PREFIX = {
    ACID: re.compile(r'carboxy|sulfo(?![a-z])|sulfoamino|phosphono|dithiocarboxy|sulfanylcarbonyl'),
    ESTER: re.compile(r'(?:yl|oxy)[)\]}]*carbonyl|(?:oyl|acetyl|carbonyl|carbamoyl)[)\]}]*(?:oxy|sulfanyl)|formyloxy|acyloxy|'
                      r'(?:sulfonyl|sulfo|phosphoryl|carbamimidoyl)[)\]}]*(?:oxy|sulfanyl)|acetyloxy|oxo'),
    AMIDE: re.compile(r'amido|carbamoyl|carbamimidoyl|carbonyl|oyl[)\]}]*amino|acetyl[)\]}]*amino|carbamothioyl|oxo'),
    HYDRAZIDE: re.compile(r'hydrazin|amido[)\]}]*amino|acyl|oyl|oxo'),
    NITRILE: re.compile(r'cyano'),
    ALDEHYDE: re.compile(r'formyl|oxo'),
    KETONE: re.compile(r'oxo|oyl|carbonyl|acetyl|sulfanylidene'),
    HYDROXY: re.compile(r'hydroxy|sulfanyl'),
    AMINE: re.compile(r'amino|anilino|azanediyl'),
    IMINE: re.compile(r'imino'),
}
_HYDRIDE_WORD = re.compile(r'(?:ane|ene|yne|ine|ole|an|in|en|furan|pyran|azepin|phene)$')
_CHAIN_ACID = re.compile(
    r'(?:(?:an|en|yn|di|tri|tetra|e)(?:oic acid|oate|amide|nitrile)|(?<![a-z])(?:acet|formam|form)(?:ic acid|ate|amide|onitrile|ide)|'
    r'[)\]}a-z](?:acetic acid|acetate|acetamide|acetonitrile|formate|formamide))$')
_CYCLES = ((4, 'cyclobutyl'), (7, 'cycloheptyl'), (6, 'cyclohexyl'), (8, 'cyclooctyl'), (5, 'cyclopentyl'), (3, 'cyclopropyl'))
_YLIDENE_CHAIN = re.compile(r'ylidene[)\]}]+(?:(?:prop|but|pent|hex|hept|oct)an(?:oic acid|oate|amide)|acet(?:ic acid|ate|amide))$')
# A halogen; a cycloalkyl group; one for a carbon arm only, which keeps the CIP order of the arms.
_CHOICES = (lambda host, root: host != 6, lambda host, root: True, lambda host, root: host != 6 or root == 6)
_ENDS = re.compile(r'[)\]}]+$')


def _on_ring_nitrogen(mol, parent):
    return len(parent.groups) == 1 and any(
        n.GetAtomicNum() == 7 and n.IsInRing() and n.GetIdx() in parent.skeleton
        for i in parent.groups[0].atoms if mol.GetAtomWithIdx(i).GetAtomicNum() == 6
        for n in mol.GetAtomWithIdx(i).GetNeighbors())


def _ring_word(word):
    """Whether a carboxamide stands on a ring of carbon atoms."""
    return re.search(r'(?:cyclo[a-z]+|benzen|naphthalen|adamantan|inden|anthracen|phenanthren|fluoren)e?(?:-\d+[a-z]?(?:\(\d+H\))?-)?carboxamide$',
                     word) is not None


def _stands_elsewhere(mol, name, decision):
    """Whether the finished name visibly cites another parent than the decided one."""
    cls = decision.rank[0]
    if cls not in _CLASS:
        return False
    word = _ENDS.sub('', name)
    if not _CLASS[cls].search(word):
        if ' ' in word and not word.endswith(('oxide', 'sulfide')):
            return False            # functional class names and ions
        junior = any(pattern.search(word) for other, pattern in _CLASS.items() if other > cls)
        return (junior or _HYDRIDE_WORD.search(word) is not None) and _AS_PREFIX[cls].search(name) is not None
    if _fewer_groups(name, decision):
        return True
    if cls == ESTER and all(p.kind == 'hydride' for p in decision.parents):
        return re.search(r'amino[)\]}]carbamate$', name) is not None        # P-68.3.1.2: hydrazine-1-carboxylate
    if cls in (ACID, ESTER, AMIDE) and decision.status == 'decided' and decision.parents[0].kind == 'chain':
        return _YLIDENE_CHAIN.search(name) is not None              # the double bond belongs to the longer chain
    if cls in (ACID, ESTER, AMIDE, NITRILE) and all(p.kind in ('ring', 'assembly') for p in decision.parents):
        if cls == AMIDE and decision.status == 'decided':
            carbon = any(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in decision.parents[0].groups[0].atoms)
            if carbon and re.search(r'(?:sulfon|sulfin|phosphon|phosphin)amide$', word):
                return True         # P-66.1, P-41: the acids of carbon first
            # A carboxamide on the nitrogen atom of the senior ring against one on another ring (P-44.2.1).
            if re.search(r'carbamoyl|\d+-carbonyl', name) and _on_ring_nitrogen(mol, decision.parents[0]):
                return not re.search(r'-carboxamide$', word) or _ring_word(word)
        return _CHAIN_ACID.search(word) is not None
    return False


_MULTIPLE = {'': 1, 'di': 2, 'tri': 3, 'tetra': 4, 'penta': 5, 'hexa': 6, 'hepta': 7, 'octa': 8, 'nona': 9, 'deca': 10,
             'undeca': 11, 'dodeca': 12}
_COUNTED = re.compile(r'([a-z]*?)(?:one|ol|amine|al|nitrile|amide|carbox(?:ylic acid|ylate|amide)|carbonitrile|carbaldehyde|'
                      r'oic acid|oate)$')
_COUNT = re.compile('(' + '|'.join(sorted(filter(None, _MULTIPLE), key=len, reverse=True)) + ')$')


def _cited_groups(name):
    """The number of groups in the suffix of ``name``, or 0 when it cannot be read."""
    word = _ENDS.sub('', name)
    suffix = _COUNTED.search(word)
    if suffix is None:
        return 0
    if number := _COUNT.search(suffix[1]):
        return _MULTIPLE[number[1]]
    return 0 if re.search(r'\d,\d[^-]*-[a-z]+(?: acid)?$', word) else 1        # several locants: a multiplier not known here


def _fewer_groups(name, decision):
    """Whether the suffix cites fewer senior groups than the decided parent holds (P-44.1.1)."""
    from .like_ring_parents import _is_multiplied

    count = min(len(p.groups) for p in decision.parents)
    # Two amines on one linking group are multiplied, not cited as a diamine of it (P-62.2.5.2).
    if count < 2 or _is_multiplied(name) or any(p.kind == 'functional' for p in decision.parents):
        return False
    return 0 < _cited_groups(name) < count


def _without_cage_tags(mol, Chem):
    """The structure without the tags of an adamantane cage that has two free bridgeheads: it has one form only."""
    from .class_followups import _matches

    cages = _matches(mol, '[CH]12[CH2]C3[CH2]C([CH2]1)[CH2][CH]([CH2]2)[CH2]3')
    tagged = [i for cage in cages for i in cage if mol.GetAtomWithIdx(i).GetChiralTag()]
    if not tagged:
        return mol
    copy = Chem.Mol(mol)
    for i in tagged:
        copy.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    return copy


def _supported(mol, Chem):
    from .modified_acid_names import _nitro_only

    return (8 <= mol.GetNumHeavyAtoms() <= _MAX_ATOMS and not mol.GetStereoGroups()
            and not mol.NeedsUpdatePropertyCache() and _nitro_only(mol)
            and len(Chem.GetMolFrags(mol)) == 1
            # OPSIN and the CIP rules can differ on a ring nitrogen atom as a centre: such a name could not be proved.
            and not any(a.GetAtomicNum() == 7 and a.GetChiralTag() for a in mol.GetAtoms())
            and not any(a.GetIsotope() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()))


def _whole_side(mol, root, blocked):
    """The atoms of an arm with the hydrogen atoms that a drawn =N-H configuration keeps."""
    from .class_followups import _side

    side = _side(mol, root, blocked)
    return side | {n.GetIdx() for i in side for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1}


def _cuts(mol, Chem, parent):
    """[(atom of the parent, first atom of the arm, arm, bond order)], largest arm first, or None."""
    cuts = []
    for i in sorted(parent):
        for bond in mol.GetAtomWithIdx(i).GetBonds():
            root, order = bond.GetOtherAtomIdx(i), bond.GetBondTypeAsDouble()
            if root in parent or bond.IsInRing() or order not in (1, 2):
                continue
            if order == 2 and any(b.GetBondTypeAsDouble() == 2 and b.GetIdx() != bond.GetIdx()
                                  for b in mol.GetAtomWithIdx(root).GetBonds()):
                return None         # an isocyanate or isothiocyanate is a class of its own (P-61.8, P-65.5.2)
            side = _whole_side(mol, root, i)
            if side & parent:
                return None
            if len(side) > 1 and (order == 1 or mol.GetAtomWithIdx(i).GetAtomicNum() == 7
                                  and mol.GetAtomWithIdx(root).GetAtomicNum() == 6):
                cuts.append((i, root, side, int(order)))
    return sorted(cuts, key=lambda cut: (-len(cut[2]), cut[1]))


def _arm_text(mol, Chem, host, root, order):
    from .senior_inorganic_esters import _arm, _ylideneamino

    if order == 1:
        return _arm(mol, Chem, root, host)
    if mol.GetBondBetweenAtoms(host, root).GetStereo():
        text = _ylideneamino(mol, Chem, host).removesuffix('amino')
        return text[1:-1] if text[:1] in tuple('([{') else ''
    text = _arm(mol, Chem, root, host)
    return text if text.endswith('ylidene') else ''


def _marked(mol, Chem, parent, cuts, choice):
    """The name with the arms ``cuts`` exchanged for markers and back, or ''.

    ``choice`` tells from the atomic numbers of the parent atom and the arm atom whether a cycloalkyl group marks the
    arm, or else a halogen: an N-halogen or acyl halide would be another class. The markers follow
    the alphabetical order of their arms (P-14.4 (g))."""
    from .class_followups import _free_markers, _name, marker_left
    from .formatting import prefix_alphabetization_key
    from .like_functional_parents import _exchanged
    from .senior_class_repairs import _same_labels

    texts = [_arm_text(mol, Chem, host, root, order).replace('(aminosulfonyl)oxy', 'sulfamoyloxy')     # P-65.3.2.3
             for host, root, _side, order in cuts]
    if not all(texts):
        return ''
    everything = ' '.join(texts)
    kinds = [(order == 2 or choice(*(mol.GetAtomWithIdx(i).GetAtomicNum() for i in (host, root))), order)
             for host, root, _side, order in cuts]
    free = {True: [row for row in _CYCLES if row[1] not in everything],
            False: sorted((row for row in _free_markers(mol) if row[1] not in everything), key=lambda row: row[1])}
    needed = {(kind, text) for kind, text in zip(kinds, texts)}
    chosen = {}
    for ring in (True, False):
        wanted = sorted((row for row in needed if row[0][0] is ring), key=lambda row: prefix_alphabetization_key(row[1]))
        if len(wanted) > len(free[ring]):
            return ''
        chosen.update(zip(wanted, free[ring]))
    copy, words, gone = Chem.RWMol(mol), {}, set()
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    for (host, root, side, order), kind, text in zip(cuts, kinds, texts):
        number, word = chosen[kind, text]
        copy.GetBondBetweenAtoms(host, root).SetStereo(Chem.BondStereo.STEREONONE)
        copy.ReplaceAtom(root, Chem.Atom(6 if kind[0] else number), preserveProps=True)
        gone |= side - {root}
        if kind[0]:
            last = root
            for _ in range(number - 1):
                new = copy.AddAtom(Chem.Atom(6))
                copy.GetAtomWithIdx(new).SetIntProp('_source', -1)
                copy.AddBond(last, new, Chem.BondType.SINGLE)
                last = new
            copy.AddBond(last, root, Chem.BondType.SINGLE)
        words[word + ('idene' if order == 2 else '')] = text, 1
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    rest = copy.GetMol()
    if Chem.SanitizeMol(rest, catchErrors=True) or not _same_labels(source, rest, Chem, {-1, *(cut[1] for cut in cuts)}):
        return ''
    index = {a.GetIntProp('_source'): a.GetIdx() for a in rest.GetAtoms()}
    kept = {index[i] for i in parent if i in index}
    if not any(kept <= other.atoms or other.atoms <= kept for other in decide_parent(rest, Chem).parents):
        return ''
    new = _exchanged(_name(Chem.RWMol(rest), Chem), words)
    stems = {word.removesuffix('idene') for word in words}
    return new if new and not marker_left(new, {*words, *stems}) else ''


def _on_parent(mol, Chem, parent):
    """The name of the structure with every larger arm of ``parent`` held by a marker, or ''."""
    from .class_followups import _name

    cuts = _cuts(mol, Chem, parent)
    if not cuts:
        return '' if cuts is None else _name(Chem.RWMol(mol), Chem)
    # The small arms can stay if the markers run out.
    for count in range(len(cuts), 0, -1):
        for choice in _CHOICES:
            if new := _marked(mol, Chem, parent, cuts[:count], choice):
                return new
    return ''


def _ester(mol, Chem, parent):
    """P-65.6.3.3.1: the organyl groups before the name of the acid, changed to that of its anion."""
    from .class_followups import _ester_words
    from .formatting import multiply_component
    from .senior_class_repairs import _same_labels
    from .senior_inorganic_esters import _arm

    organyls, gone, links = [], set(), []
    for group in parent.groups:
        for link in group.atoms:
            atom = mol.GetAtomWithIdx(link)
            if atom.GetAtomicNum() not in (8, 16, 34) or atom.GetDegree() != 2:
                continue
            root = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in parent.atoms)
            side = _whole_side(mol, root, link)
            if side & parent.atoms:
                return ''
            organyls.append(_arm(mol, Chem, root, link))
            gone |= side
            links.append(link)
    if not all(organyls) or len(organyls) > 8 or len(set(organyls)) != 1:
        return ''                   # different alcohols need the locants of their acid groups
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    for link in links:
        copy.GetAtomWithIdx(link).SetNoImplicit(False)
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True) or not _same_labels(source, acid, Chem, set(links)):
        return ''
    index = {a.GetIntProp('_source'): a.GetIdx() for a in acid.GetAtoms()}
    word = _on_parent(acid, Chem, frozenset(index[i] for i in parent.atoms))
    match = re.search(r' ([OS])-acid$', word)       # P-65.1.5.2: carbamothioic S-acid
    if match:
        word, organyls = word[:match.start()] + ' acid', [f'{match[1]}-{text}' for text in organyls]
    if len(organyls) > 1 and match:
        return ''
    if len(organyls) == 1:
        return _ester_words(word, organyls[0])
    # The suffix has to hold each of the groups.
    number = next(text for text, count in _MULTIPLE.items() if count == len(organyls))
    if not re.search(rf'{number}(?:oic|carbo[a-z]+) acid$', word):
        return ''
    return _ester_words(word, multiply_component(organyls[0], len(organyls)))


def _written(mol, Chem, parent, cls):
    atoms = parent.atoms
    if cls == ESTER:
        return _ester(mol, Chem, parent) or (_on_parent(mol, Chem, atoms) if len(parent.groups) == 1 else '')
    if cls == HYDRAZIDE:            # the suffix has both nitrogen atoms
        atoms = atoms | {n.GetIdx() for group in parent.groups for i in group.atoms if mol.GetAtomWithIdx(i).GetAtomicNum() == 7
                         for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 7 and not n.IsInRing()}
    return _on_parent(mol, Chem, atoms)


def decided_parent_name(mol, Chem, name):
    """The name on the parent of :func:`decide_parent` when ``name`` stands on another one, or ''."""
    if _ACTIVE.get() > 2 or not _supported(mol, Chem):
        return ''
    mol = _without_cage_tags(mol, Chem)
    decision = decide_parent(mol, Chem)
    if decision.status == 'out-of-scope' or len(decision.parents) > _MAX_PARENTS or not _stands_elsewhere(mol, name, decision):
        return ''
    from .configuration_census import cites_configuration, configured
    from .like_ring_parents import _presented, spelling_key

    token, found = _ACTIVE.set(_ACTIVE.get() + 1), []
    try:
        for parent in decision.parents:
            new = _written(mol, Chem, parent, decision.rank[0])
            new = _presented(new) if new else ''
            if (not new or not _CLASS[decision.rank[0]].search(_ENDS.sub('', new)) or _stands_elsewhere(mol, new, decision)
                    or configured(mol) and not cites_configuration(mol, Chem, new)):
                return ''           # equal parents are compared only when each of them has a name
            found.append((spelling_key(new), new))
    finally:
        _ACTIVE.reset(token)
    return min(found)[1]


__all__ = ['decided_parent_name']
