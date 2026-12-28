"""Parent phosphates, anions and cations that a general route cites as a prefix (P-41, P-72.6, P-73.6, P-73.7).

Anions (class 4) rank before zwitterions, cations (class 6) and every neutral
class. An anionic phosphate or diphosphate ester is therefore the parent, and a
cation or a carboxylic acid beside it is a prefix of the organyl group. Among
cations a guanidinium ion ranks before the ammonium ions and hydrides.
"""
from __future__ import annotations

import re

from .anion_parent_repairs import _DIESTER_ANION

_ESTER_WORD = {1: 'phosphate', 2: 'diphosphate', 3: 'triphosphate'}
_HYDROGEN = re.compile(r' (?P<open>(?:di|bis|tris|tetrakis)?\(?)(?:di|tri|tetra)hydrogen (?P<word>(?:di|tri)?phosphate\)?)$')
_GUANIDINIUM = '[CX3;!R](=[NX3+;!R])([NX3+0;!R])[NX3+0;!R]'
_CARBOXY = re.compile(r'carboxy(?!l)')
_SPLIT_PREFIX = re.compile(r'(?<=(?:oxy|ino|oxo))-(?=[a-z])')
_SHORT_VINYL = re.compile(r'^(1-[a-z]+)-ethenyl$')


class _PhosphateChain:
    """One (poly)phosphoric acid residue: arms [(organyl atom, ester oxygen, locant)] and terminal oxygen atoms.

    ``free`` holds the oxygen atoms with the charge asked for, ``acid`` counts the -OH groups beside -O(-).
    """

    def __init__(self, phosphorus, arms, free, acid=0):
        self.phosphorus, self.arms, self.free, self.acid = phosphorus, arms, free, acid


def _phosphate_chains(mol, charge, acyl=False):
    """The linear phosphate, diphosphate ... ester groups whose every free -O- bears ``charge``, or None.

    An anion may keep some of its acidic hydrogen atoms (P-65.6.2.3).
    """
    rows, seen = [], set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 15 or atom.GetIdx() in seen or atom.IsInRing():
            continue
        near = [n for o in atom.GetNeighbors() if o.GetAtomicNum() == 8 for n in o.GetNeighbors()
                if n.GetAtomicNum() == 15 and n.GetIdx() != atom.GetIdx()]
        if len(near) > 1:
            continue                        # inside a chain that is read from its end
        chain, arms, free, acid, here, before = [], [], set(), 0, atom, None
        while here is not None:
            onward = None
            around = [n for n in here.GetNeighbors() if n.GetIdx() != before]
            if (here.GetDegree() != 4 or here.GetTotalValence() != 5 or here.GetIdx() in chain
                    or any(n.GetAtomicNum() != 8 for n in around)):
                break
            chain.append(here.GetIdx())
            for oxygen in around:
                beyond = [n for n in oxygen.GetNeighbors() if n.GetIdx() != here.GetIdx()]
                if not beyond:
                    if mol.GetBondBetweenAtoms(here.GetIdx(), oxygen.GetIdx()).GetBondTypeAsDouble() == 1:
                        if charge and not oxygen.GetFormalCharge() and oxygen.GetTotalNumHs() == 1:
                            acid += 1
                            continue
                        if oxygen.GetFormalCharge() != charge or oxygen.GetTotalNumHs() != 1 + charge:
                            return None
                        free.add(oxygen.GetIdx())
                elif beyond[0].GetAtomicNum() == 6 and (acyl or beyond[0].IsInRing() or not any(
                        b.GetBondTypeAsDouble() > 1 and b.GetOtherAtom(beyond[0]).GetAtomicNum() != 6
                        for b in beyond[0].GetBonds())):        # an acyl or cyano group makes an anhydride (P-67.1.3.3)
                    arms.append((beyond[0].GetIdx(), oxygen.GetIdx(), 2 * len(chain) - 1))
                elif beyond[0].GetAtomicNum() == 15 and onward is None:
                    onward, before = beyond[0], oxygen.GetIdx()
                else:
                    return None
            here = onward
        else:
            seen |= set(chain)
            rows.append(_PhosphateChain(chain, arms, free, acid))
            continue
        if chain:
            return None                     # a mixed anhydride or a branched acid
    return rows


# P-72.7 (a): anions of these groups have one anionic centre on their parent.
_ONE_CENTRE = ('[#6][CX3](=[OX1])[OX1-]', '[#6][SX4](=[OX1])(=[OX1])[OX1-]', '[OX2][SX4](=[OX1])(=[OX1])[OX1-]',
               '[#6;!$([#6]=[O,S,N])][OX1-]')


def _centres_on_one_parent(mol, oxygens):
    """P-72.7 (a): how many of the anionic ``oxygens`` belong to one parent; an olate or sulfonate may count with any."""
    from .class_followups import _matches
    from .senior_of_equal_acids import groups_on_one_parent

    acids = [row[:2] for row in _matches(mol, _ONE_CENTRE[0]) if row[3] in oxygens]
    groups = groups_on_one_parent(mol, acids) if acids else []
    sulfates = [row[-1] for row in _matches(mol, _ONE_CENTRE[2]) if row[-1] in oxygens]
    return max(max(map(len, groups), default=0) + len(oxygens) - len(acids) - len(sulfates), bool(sulfates))


def _senior_phosphates(mol, charge):
    """The equally senior phosphate groups that can be the parent of the acid or anion.

    P-72.7 (a): the parent anion has the most anionic centres; then, as among the
    free acids, a polyphosphoric acid ranks before phosphoric acid (P-42.4).
    """
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches
    from .noncarbon_acids import ESTER, organic_rank
    from .senior_inorganic_esters import _ACIDS

    rows = _phosphate_chains(mol, charge)
    # A phosphorus atom in a ring belongs to a heterocycle, a class below esters (P-41), and is no acid.
    if not rows or any(a.GetAtomicNum() == 15 and a.GetIdx() not in {i for row in rows for i in row.phosphorus}
                       and (charge or not a.IsInRing()) and a.GetFormalCharge() != 1 for a in mol.GetAtoms()):
        return []
    owned = {i for row in rows for i in row.free}
    if charge:
        others = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0} - owned - _nitro_charges(mol)
        if others - {row[-1] for query in _ONE_CENTRE for row in _matches(mol, query)}:
            return []
    else:
        if any(a.GetFormalCharge() for a in mol.GetAtoms() if a.GetIdx() not in _nitro_charges(mol)):
            return []
        phosphorus = {i for row in rows for i in row.phosphorus}
        phosphorus |= {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 15 and a.IsInRing()}
        if any(row[0] not in phosphorus for query in _ACIDS for row in _matches(mol, query)):
            return []
        # P-67.1.3.2 and P-41: a hydrogen phosphate is an ester, junior to those of carbon and sulfonic acids.
        if organic_rank(mol, phosphorus) <= ESTER:
            return []
        others = ()
    rank = (lambda row: (len(row.free), len(row.phosphorus))) if charge else (
        lambda row: (bool(row.free), len(row.phosphorus)))
    best = max(map(rank, rows))
    senior = [row for row in rows if rank(row) == best]
    return senior if best[0] > (_centres_on_one_parent(mol, others) if others else 0) and len(senior[0].phosphorus) in _ESTER_WORD else []


def senior_phosphate_name(mol, Chem, name):
    """P-67.2.5.2 and P-72.7: the ester of phosphoric or a polyphosphoric acid that ``name`` cites as a prefix, or ''."""
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    if not any(a.GetAtomicNum() == 15 for a in mol.GetAtoms()) or not _supported(mol, Chem, 400):
        return ''
    charge = -1 if any(a.GetFormalCharge() < 0 and a.GetNeighbors()[0].GetAtomicNum() == 15
                       for a in mol.GetAtoms() if a.GetDegree()) else 0
    rows = _senior_phosphates(mol, charge)
    if not name and len(rows) > 1:
        return ''                           # P-65.6.3.3.4.2: the general route weighs the organyl groups
    if len(rows) > 1 and charge and not any(row.acid for row in rows) and (text := _equal_anions(mol, Chem, rows)):
        return text if text != name else ''
    # An ester of the senior acid is the right class; -CH2-NH3(+) is still azaniumylmethyl in it (P-73.6).
    # P-72.7 (a): a hydrogen phosphate has fewer anionic centres than a phosphate beside it.
    junior = charge and not any(row.acid for row in rows) and re.search(r'hydrogen (?:di|tri)?phosphate$', name)
    # So has the anion of a diester, 'bis[2-(phosphonatooxy)ethyl] phosphate'.
    junior = junior or charge and 'phosphonatooxy' in name and re.search(r'^bis[(\[{]|[a-z)\]}] .* phosphate$', name)
    if not rows or name.rpartition(' ')[2].strip('()[]{}') == _ESTER_WORD[len(rows[0].phosphorus)] and (
            'azonia' not in name) and not junior:
        return ''
    if len(rows[0].phosphorus) == 1 and _matches(mol, _AMINO_ACID):
        return ''
    # P-14.5: of esters that differ only in their organyl groups the first in alphanumerical order.
    texts = [_phosphate_ester(mol, Chem, row, charge) for row in rows[:4]]
    if len(rows) > 4 or not all(texts):
        return ''
    text = min(texts, key=lambda text: (re.sub('[^a-z]', '', _LABELS.sub('', text)),
                                           re.sub("['\u2032]", '~', text)))     # P-14.3.5: 2 before 2'
    text = normalize_enclosing_marks(text)
    return text if text != name else ''


# P-103.1: the anion of an amino acid keeps the name of the acid beside a phosphate group.
_AMINO_ACID = '[NX3,NX4+][CX4][CX3](=[OX1])[OX1-]'
_LABELS = re.compile(r"\((?:\d*'*[RSEZrs],?)+\)-")


def _neutral_form(mol, Chem):
    """The acid of the anionic phosphates with the same configuration, or None."""
    from .senior_class_repairs import _same_labels

    neutral = Chem.RWMol(mol)
    for atom in neutral.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    for atom in neutral.GetAtoms():
        if atom.GetFormalCharge() < 0 and atom.GetNeighbors()[0].GetAtomicNum() == 15:
            atom.SetFormalCharge(0)
            atom.SetNoImplicit(False)
    related = neutral.GetMol()
    if Chem.SanitizeMol(related, catchErrors=True) or not _same_labels(neutral, related, Chem, set()):
        return None
    return related


def _junior_groups(mol, Chem, rows):
    """[(host, root, prefix)] of the ionic groups beside the equal phosphates ``rows``, or None.

    Only groups with a prefix of their own on a carbon atom count: carboxylato, azaniumyl and the
    anion of a phosphoric diester whose one side leads to every phosphate.
    """
    from .acid_class_seniority import _nitro_charges
    from .branch_rules import collect_subtree
    from .class_followups import _matches
    from .senior_inorganic_esters import _arm

    ends = {i for row in rows for i in row.phosphorus}
    cuts = [(row[0], row[1], 'carboxylato', row[3]) for row in _matches(mol, '[#6][CX3](=[OX1])[OX1-]')]
    cuts += [(row[0], row[1], 'azaniumyl', row[1]) for row in _matches(mol, '[#6][NX4H3+]')]
    for row in _matches(mol, _DIESTER_ANION):
        for host, root in ((row[0], row[1]), (row[6], row[5])):
            if not ends & set(collect_subtree(mol, root, host)):
                cuts.append((host, root, _arm(mol, Chem, root, host), row[4]))
                break
        else:
            return None
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol) - {
        i for row in rows for i in row.free}
    # A group inside the prefix of another one is no cut of its own.
    cuts = [row for row in cuts if not any(row[0] in collect_subtree(mol, other[1], other[0]) for other in cuts
                                           if other is not row)]
    inside = {i for host, root, *_rest in cuts for i in collect_subtree(mol, root, host)}
    if charged - inside or not all(row[2] for row in cuts):
        return None
    return [row[:3] for row in cuts]


def _equal_anions(mol, Chem, rows):
    """P-65.6.3.3.4.1: '... bis(phosphate)' from the '... bis(hydrogen phosphate)' of the acid, or ''."""
    from .anion_parent_repairs import exchanged_name

    cuts = _junior_groups(mol, Chem, rows)
    related = _neutral_form(mol, Chem) if cuts is not None else None
    text = exchanged_name(related, Chem, cuts) if related is not None else ''
    found = re.search(r' (bis|tris|tetrakis)\((?:di|tri|tetra)?hydrogen ((?:di|tri)?phosphate)\)$', text)
    if not found or {'bis': 2, 'tris': 3, 'tetrakis': 4}[found[1]] != len(rows) or 'phosphono' in text[:found.start()]:
        return ''
    return f'{text[:found.start()]} {found[1]}({found[2]})'


def _phosphate_ester(mol, Chem, row, charge):
    """The functional class name of one phosphate group with its organyl groups, or ''."""
    from .constants import MULT
    from .formatting import enclose_name_unit, prefix_alphabetization_key

    if not row.arms or any(mol.GetAtomWithIdx(link).IsInRing() for _root, link, _place in row.arms):
        return ''
    arms = {}
    for root, link, place in row.arms:
        text = _ion_arm(mol, Chem, root, link)
        if not text:
            return ''
        arms.setdefault(text, []).append(place)
    size = 2 * len(row.phosphorus)
    order = sorted(arms, key=prefix_alphabetization_key)
    # Low locants on the acid, first together and then in the order of citation.
    ways = [[sorted(way(k) for k in arms[text]) for text in order] for way in (int, lambda k: size - k)]
    places = min(ways, key=lambda way: (sorted(k for row in way for k in row), way))
    numbered = len(row.arms) > 1 and len(row.phosphorus) > 1
    words = []
    for text, where in zip(order, places):
        if len(where) > 1:
            text = ('di' if len(where) == 2 else MULT[len(where)]) + text if text.isalpha() else (
                {2: 'bis', 3: 'tris', 4: 'tetrakis'}.get(len(where), '') + enclose_name_unit(text))
        elif numbered and not text.isalpha():
            text = enclose_name_unit(text)
        words.append((','.join(map(str, where)) + '-' if numbered else '') + text)
    count = row.acid if charge else len(row.free)
    if count:
        words.append(('' if count == 1 else MULT[count]) + 'hydrogen')
    words.append(_ESTER_WORD[len(row.phosphorus)])
    return ' '.join(words)


def _supported(mol, Chem, limit=100):
    return not (mol.GetNumHeavyAtoms() > limit or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
        a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()))


def _onium_arms(mol, Chem, root, link, branch):
    """{onium atom: (its carbon host, prefix)} of -PR3(+), -SR2(+) ... in an arm (P-73.6), or None.

    The prefix is the name of the ion on its mononuclear hydride with 'yl'.
    """
    from .branch_rules import collect_subtree
    from .class_followups import _name

    found = {}
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if (idx not in branch or atom.GetFormalCharge() != 1 or atom.IsInRing()
                or atom.GetAtomicNum() not in (15, 16, 33, 34, 51, 52)):
            continue
        path = Chem.GetShortestPath(mol, link, idx)
        ligands = set(collect_subtree(mol, idx, path[-2]))
        if idx == root or mol.GetAtomWithIdx(path[-2]).GetAtomicNum() != 6 or any(
                a.GetFormalCharge() and a.GetIdx() != idx or a.GetChiralTag()
                for a in map(mol.GetAtomWithIdx, ligands)):
            return None
        copy = Chem.RWMol(mol)
        copy.GetAtomWithIdx(idx).SetNumExplicitHs(atom.GetTotalNumHs() + 1)
        for i in sorted({a.GetIdx() for a in mol.GetAtoms()} - ligands, reverse=True):
            copy.RemoveAtom(i)
        ion = copy.GetMol()
        text = '' if Chem.SanitizeMol(ion, catchErrors=True) else _name(Chem.RWMol(ion), Chem)
        if not re.search(r'(?:phosph|sulf|ars|sel|stib|tell)anium$', text) or ' ' in text:
            return None
        found[idx] = (ligands - {idx}, text + 'yl')
    return found


def _ion_arm(mol, Chem, root, link):
    """An organyl prefix; -NH3(+) on carbon is the prefix azaniumyl in it (P-73.6) and -COO(-) carboxylato, never part of an 'a' chain."""
    from .branch_rules import branch_prefix, collect_subtree
    from .class_followups import _free_markers, _matches
    from .component_mapping import _general_branch_stereo_is_cited
    from .phane_ring_ions import cationic_phane_arm
    from .senior_class_repairs import _same_labels, _swap
    from .senior_inorganic_esters import _arm

    branch, words = set(collect_subtree(mol, root, link)), {}
    ions = [row[0] for row in _matches(mol, '[NX4H3+][#6]') if row[0] in branch]
    phane = cationic_phane_arm(mol, Chem, link) if link not in branch else None
    if phane and phane[1] in branch:        # P-52.2.5.3: one phane, with its centres as 'ium'
        if phane[1] == root:
            return phane[2]
        oniums = {phane[1]: (set(collect_subtree(mol, phane[1], phane[0])) - {phane[1]}, phane[2])}
        ions = [i for i in ions if i not in oniums[phane[1]][0]]
    else:
        oniums = _onium_arms(mol, Chem, root, link, branch) if link not in branch else None
    texts = [*(['azaniumyl'] if ions else []), *dict.fromkeys(text for _gone, text in (oniums or {}).values())]
    free = _free_markers(mol)
    acids = [row for row in _matches(mol, '[#6][CX3](=[OX1])[OX1-]') if row[1] in branch]
    if (link in branch or root in ions or oniums is None or len(texts) > len(free)
            or acids and any(row[1] in branch for row in _matches(mol, '[#6][CX3](=[OX1])[OX2H1]'))):
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    marks = dict(zip(texts, free))
    for i in (*ions, *oniums, link):
        atom = copy.GetAtomWithIdx(i)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(False)
        if i != link:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.SetIsAromatic(False)
            number, word = marks['azaniumyl' if i in ions else oniums[i][1]]
            atom.SetAtomicNum(number)
            words[word] = ('azaniumyl' if i in ions else oniums[i][1], 1)
    for *_acid, i in acids:                 # P-72.6.1: carboxylato, written as carboxy below
        copy.GetAtomWithIdx(i).SetFormalCharge(0)
        copy.GetAtomWithIdx(i).SetNoImplicit(False)
    # The arm on its link and phosphorus atoms alone, so that nothing else of the ion changes its writer
    # while the oxygen atom keeps its rank in the configuration of the arm (P-92.2).
    cap = {n.GetIdx() for n in mol.GetAtomWithIdx(link).GetNeighbors() if n.GetAtomicNum() == 15}
    branch -= set().union(*(gone for gone, _text in oniums.values()))
    for i in sorted({a.GetIdx() for a in mol.GetAtoms()} - branch - {link} - cap, reverse=True):
        copy.RemoveAtom(i)
    mol = copy.GetMol()
    if Chem.SanitizeMol(mol, catchErrors=True) or not _same_labels(source, mol, Chem, set()):
        return ''
    root, link = (next(a.GetIdx() for a in mol.GetAtoms() if a.GetIntProp('_source') == i) for i in (root, link))
    text = _SHORT_VINYL.sub(r'\1ethen-1-yl', _arm(mol, Chem, root, link))
    if acids and 'carboxy' not in text:     # P-65.1.2.2.3: a chain end -COOH is carboxy, not hydroxy and oxo
        text = _SPLIT_PREFIX.sub('', branch_prefix(mol, root, link) or '')
        if ' ' in text or not _general_branch_stereo_is_cited(
                mol, Chem, frozenset(collect_subtree(mol, root, link)), text):
            return ''
    text = _swap(text, words) if words else text
    if acids:
        text, count = _CARBOXY.subn('carboxylato', text)
        if not count or '-oxido-' in text:
            return ''
    return '' if 'onia' in text or any(word in text for word in words) else text


_PHOSPHA_CHAIN = re.compile(r'(?:di|tri|tetra)phospha[a-z]*(?:-[\d,]+-[a-z]+)*$')


def anionic_diester_name(mol, Chem, name):
    """One of several like diester anions as the parent of a name that cites them all as prefixes, or ''.

    P-41 (class 4) and P-72.6: the parent is an anion, never the hydride. Of like
    esters the name is the first in alphabetical order (P-45.5). A chain with the
    phosphorus atoms in it keeps its skeletal replacement name (P-51.4).
    """
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches
    from .formatting import enclose_name_unit, prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks, preferred_prefix_presentation
    from .senior_inorganic_esters import _arm

    if ' ' in name or _PHOSPHA_CHAIN.search(name) or name and 'phosph' not in name or not _supported(mol, Chem):
        return ''
    rows = {row[2]: row for row in _matches(mol, _DIESTER_ANION)}
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)
    if len(rows) < 2 or charged != {row[4] for row in rows.values()} or len(rows) != sum(
            a.GetAtomicNum() == 15 for a in mol.GetAtoms()):
        return ''
    names = []
    for row in rows.values():
        arms = [_arm(mol, Chem, row[0], row[1]), _arm(mol, Chem, row[6], row[5])]
        if not all(arms):
            continue
        arms = [preferred_prefix_presentation(arm) for arm in arms]
        arms.sort(key=prefix_alphabetization_key)
        text = ('di' + arms[0] if arms[0].isalpha() else 'bis' + enclose_name_unit(arms[0])) \
            if arms[0] == arms[1] else ' '.join(arms)
        names.append((prefix_alphabetization_key(arms[0]), prefix_alphabetization_key(arms[1]), text))
    return normalize_enclosing_marks(min(names)[2] + ' phosphate') if names else ''


def _acyl_phosphonate(mol, Chem, rows):
    """P-67.3.1 and P-72.7 (a): the anion of the mixed anhydride of a carboxylic and a (poly)phosphoric acid, or ''.

    The free acid is (acyloxy)phosphonic acid, not 'acyl phosphate'; the class is that of phosphonic
    acid, so that a phosphate group with as many anionic centres is a prefix (P-42.3).
    """
    from .acid_class_seniority import _nitro_charges
    from .formatting import (_prefix_needs_parentheses, enclose_name_unit, format_prefixes,
                             prefix_alphabetization_key)
    from .prefix_presentation import normalize_enclosing_marks

    def acyl(row):
        carbon = mol.GetAtomWithIdx(row.arms[0][0])
        return not carbon.IsInRing() and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(carbon).GetAtomicNum() == 8
                                             for b in carbon.GetBonds())

    seniors = [row for row in rows if len(row.arms) == 1 and not row.acid and acyl(row)]
    others = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0} - _nitro_charges(mol) - {
        i for row in rows for i in row.free}
    if (not seniors or any(row not in seniors and len(row.phosphorus) > 1 for row in rows) or len(others) > 1
            or any(mol.GetAtomWithIdx(i).GetNeighbors()[0].GetAtomicNum() == 15 for i in others)):
        return ''
    texts = []
    for row in seniors:
        text = _ion_arm(mol, Chem, *row.arms[0][:2])
        if not text:
            return ''
        text = (enclose_name_unit(text) if _prefix_needs_parentheses(text) else text) + 'oxy'
        for _bridge in row.phosphorus[1:]:
            text = format_prefixes([('', text), ('', 'oxido')], hierarchical_enclosures=True, omit_locants=True,
                                   separate_unlocanted=True) + 'phosphoryl'
            text = enclose_name_unit(text) + 'oxy'
        texts.append(text)
    return normalize_enclosing_marks(enclose_name_unit(min(texts, key=prefix_alphabetization_key)) + 'phosphonate')


def anionic_phosphate_name(mol, Chem, name):
    """An ionized phosphate, diphosphate or triphosphate ester as the parent anion, or ''.

    P-72.6: of several such groups one is the parent anion. The choice and the
    words are those of the hydrogen phosphates (P-65.6.3.3.4.2, P-67.1.3.2).
    """
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _name
    from .phane_ring_ions import cationic_phane_arm

    if not _supported(mol, Chem) or not any(a.GetAtomicNum() == 15 for a in mol.GetAtoms()):
        return ''
    rows = _phosphate_chains(mol, -1, acyl=True)
    if rows and (text := _acyl_phosphonate(mol, Chem, rows)):
        return text if text != name else ''
    if name.endswith(tuple(_ESTER_WORD.values())) and 'phosph' not in name.rpartition(' ')[0] and (
            'phan' in name or not any(cationic_phane_arm(mol, Chem, a.GetIdx()) for a in mol.GetAtoms()
                                      if a.GetAtomicNum() == 15)):
        return ''
    if not rows or any(len(row.arms) != 1 or row.acid for row in rows) or {
            a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0} - {
            i for row in rows for i in row.free} - _nitro_charges(mol):
        return ''
    from .prefix_presentation import normalize_enclosing_marks
    if len(rows) > 1 and all(len(row.phosphorus) == 1 for row in rows) and not any(
            a.GetFormalCharge() > 0 for a in mol.GetAtoms()):
        related = _neutral_form(mol, Chem)
        if related is None:
            return ''
        text = _name(Chem.RWMol(related), Chem)
        if _HYDROGEN.search(text) and text.count('phosphonooxy') + (4 if ' tetrakis(' in text else 3 if (
                ' tris(' in text) else 2 if ' bis(' in text else 1) >= len(rows):
            new = _HYDROGEN.sub(r' \g<open>\g<word>', text).replace('phosphonooxy', 'phosphonatooxy')
            return new if new != name else ''
        return ''
    longest = max(len(row.phosphorus) for row in rows)
    senior = [row for row in rows if len(row.phosphorus) == longest]
    if len(senior) != 1 or longest not in _ESTER_WORD:
        return ''
    organyl = _ion_arm(mol, Chem, *senior[0].arms[0][:2])
    return normalize_enclosing_marks(f'{organyl} {_ESTER_WORD[longest]}') if organyl else ''


def guanidinium_name(mol, Chem, name):
    """The N-substituted guanidinium ion that ``name`` writes as an 'a' chain or a prefix, or ''.

    P-73.7 (a), (c) and (d): with one cationic centre in every possible parent
    the ion of the imidamide class is senior to aminium ions and to nitrogen
    rings; P-41: a neutral acid beside it is a prefix.
    """
    from itertools import permutations

    from .class_followups import _matches, _side
    from .formatting import format_prefixes, prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks

    if name.endswith('guanidinium') or not _supported(mol, Chem):
        return ''
    rows = {row[0]: row for row in _matches(mol, _GUANIDINIUM)}
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if len(rows) == len(charged) == 2:
        return _two_guanidinium_ions(mol, Chem, list(rows.values()))
    if len(rows) != 1 or len(charged) > 2 or any(a.GetFormalCharge() != 1 for a in charged):
        return ''
    (centre, *nitrogens), = rows.values()
    arms = []
    for nitrogen in nitrogens:
        roots = [n for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetIdx() != centre]
        if any(n.GetAtomicNum() != 6 or centre in _side(mol, n.GetIdx(), nitrogen) for n in roots):
            return ''
        arms.append([_ion_arm(mol, Chem, n.GetIdx(), nitrogen) for n in roots])
    if not any(arms) or not all(text for row in arms for text in row):
        return ''
    # P-66.4.1.2.1: N, N′ and N″ by the lowest locants, then for the prefix cited first (P-14.4).
    marks, choices = ('N', 'N′', 'N′′'), []
    for order in permutations(arms):
        cited = sorted(((text, k) for k, row in enumerate(order) for text in row),
                       key=lambda pair: (prefix_alphabetization_key(pair[0]), pair[1]))
        choices.append((sorted(k for _text, k in cited), [k for _text, k in cited], cited))
    best = min(choices, key=lambda row: row[:2])[2]
    return normalize_enclosing_marks(
        format_prefixes([(marks[k], text) for text, k in best], hierarchical_enclosures=True) + 'guanidinium')


def _two_guanidinium_ions(mol, Chem, rows):
    """P-73.5.1.2: '...bis(guanidinium)' read from the multiplicative name of the guanidines, or one ion as the parent."""
    from .anion_parent_repairs import exchanged_name
    from .class_followups import _name, _side
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_class_repairs import _same_labels
    from .senior_inorganic_esters import _arm

    if any(mol.GetAtomWithIdx(row[1]).GetDegree() != 1 or mol.GetAtomWithIdx(row[1]).GetFormalCharge() != 1 for row in rows):
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    for _centre, imine, *_amines in rows:
        copy.GetAtomWithIdx(imine).SetFormalCharge(0)
        copy.GetAtomWithIdx(imine).SetNumExplicitHs(0)
        copy.GetAtomWithIdx(imine).SetNoImplicit(False)
    base = copy.GetMol()
    if Chem.SanitizeMol(base, catchErrors=True) or not _same_labels(source, base, Chem, set()):
        return ''
    text = _name(Chem.RWMol(base), Chem)
    if text.endswith('diguanidine'):
        return text.removesuffix('diguanidine') + 'bis(guanidinium)'
    if re.search(r"bis[(\[{](?:N(?:,N)?|N['′](?:,N['′])?)-[^\"]*guanidine[)\]}]$", text):
        return text[:-2] + 'ium' + text[-1]
    names = []
    for (kept, *_other), (centre, _imine, *amines) in (rows, rows[::-1]):
        root = next((i for i in amines if kept in _side(mol, i, centre)), None)
        beyond = [n.GetIdx() for n in mol.GetAtomWithIdx(root).GetNeighbors() if n.GetIdx() != centre] if root is not None else []
        arm = _arm(mol, Chem, root, beyond[0]) if len(beyond) == 1 else ''
        text = exchanged_name(mol, Chem, [(beyond[0], root, arm)]) if arm else ''
        if text.endswith('guanidinium'):
            names.append(normalize_enclosing_marks(text))
    return min(names, default='')
