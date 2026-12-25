"""P-66.1.6, P-66.3 and P-66.4: hydrazine and carbamimidic derivatives.

A carbonic centre bearing a hydrazine is named on hydrazine
(hydrazinecarboxamide, hydrazinecarbohydrazide), since hydrazine is the
senior parent hydride of the derivative. One bearing an ester oxygen or
chalcogen beside an amide and an imide nitrogen is an ester of carbamimidic
acid. Substituent locants are 1 and 2 on the parent hydrazine, N and N' on
the nitrogen atoms of the suffix.
"""
from __future__ import annotations

from .formatting import enclose_name_unit, format_prefixes, prefix_alphabetization_key
from .modified_acid_names import (
    _arm_name,
    _competes,
    _nitro_only,
    _unmodelled,
    arm_text,
    order,
)
from .naming_methods import MethodDecision

RULE = 'P-66.1.6.1/P-66.3.1.2/P-66.4.1/P-65.6.3'
_DOUBLE = {8: 'O', 16: 'thio', 34: 'seleno', 52: 'telluro'}


def _nitrogen(mol, atom, center):
    """(arms on N, arms on N-beta or None, atoms) of one nitrogen ligand."""
    if atom.IsInRing() or atom.GetFormalCharge() or atom.GetTotalValence() != 3:
        return None
    alpha, beta, atoms = [], None, {atom.GetIdx()}
    for other in atom.GetNeighbors():
        if other.GetIdx() == center or other.GetAtomicNum() == 1:
            continue
        if order(mol, atom.GetIdx(), other.GetIdx()) != 1:
            return None
        if other.GetAtomicNum() == 7 and not other.IsInRing() and not other.GetFormalCharge():
            if beta is not None or other.GetTotalValence() != 3:
                return None
            beta = other
        else:
            alpha.append((other.GetIdx(), atom.GetIdx()))
    if beta is None:
        return alpha, None, atoms
    atoms.add(beta.GetIdx())
    far = []
    for other in beta.GetNeighbors():
        if other.GetIdx() == atom.GetIdx() or other.GetAtomicNum() == 1:
            continue
        bond = order(mol, beta.GetIdx(), other.GetIdx())
        if bond != 1 and other.GetAtomicNum() != 6 or other.GetAtomicNum() == 7 and not other.GetFormalCharge():
            return None
        far.append((other.GetIdx(), beta.GetIdx()))
    return alpha, far, atoms


def _read(mol, carbon):
    """(double kind, double arms, nitrogens, ester, atoms) of a carbonic centre."""
    if (carbon.GetAtomicNum() != 6 or carbon.IsInRing() or carbon.GetDegree() != 3
            or carbon.GetFormalCharge() or carbon.GetNumRadicalElectrons()):
        return None
    center, double, arms, nitrogens, ester, atoms = carbon.GetIdx(), None, [], [], None, {carbon.GetIdx()}
    for ligand in carbon.GetNeighbors():
        number, idx = ligand.GetAtomicNum(), ligand.GetIdx()
        bond = order(mol, center, idx)
        if number not in {7, 8, 16, 34, 52} or ligand.GetFormalCharge():
            return None
        if bond == 2:
            atoms.add(idx)
            others = [n for n in ligand.GetNeighbors() if n.GetIdx() != center and n.GetAtomicNum() > 1]
            if number != 7:
                double = _DOUBLE[number]
            elif len(others) == 1 and others[0].GetAtomicNum() == 7 and not others[0].IsInRing():
                if others[0].GetDegree() != 1 or others[0].GetTotalNumHs() != 2:
                    return None
                double = 'hydrazono'
                atoms.add(others[0].GetIdx())
            else:
                double, arms = 'imido', [(n.GetIdx(), idx) for n in others]
        elif bond != 1:
            return None
        elif number == 7:
            row = _nitrogen(mol, ligand, center)
            if row is None:
                return None
            nitrogens.append(row)
            atoms |= row[2]
        else:
            others = [n for n in ligand.GetNeighbors() if n.GetIdx() != center]
            if (ester is not None or ligand.IsInRing() or len(others) != 1 or others[0].GetAtomicNum() != 6
                    or ligand.GetTotalValence() != 2):
                return None
            ester = (_DOUBLE[number], others[0].GetIdx(), idx)
            atoms.add(idx)
    if double is None or len(nitrogens) + (ester is not None) != 2:
        return None
    return double, arms, nitrogens, ester, atoms


def _texts(mol, Chem, arms, locant):
    rows = []
    for root, blocked in arms:
        text = _arm_name(mol, Chem, root, blocked)
        if not text or ' ' in text:
            return None
        rows.append((locant, text))
    return rows


def _join(mol, Chem, groups, unlocated, located):
    rows = []
    for arms, locant in groups:
        found = _texts(mol, Chem, arms, locant)
        if found is None:
            return ''
        rows += found
    head = format_prefixes(rows, hierarchical_enclosures=True)
    if any(locant in {'1', '2'} for locant, _t in rows):
        return head + located
    return head + unlocated


def _hydrazine(mol, Chem, double, arms, nitrogens):
    """Hydrazine-1-carboxamide, -carbohydrazide and their analogues."""
    middle = {'O': '', 'thio': 'thio', 'seleno': 'seleno', 'telluro': 'telluro',
              'imido': 'ximid', 'hydrazono': 'hydrazon'}[double]
    hydrazines = [row for row in nitrogens if row[1] is not None]
    amides = [row for row in nitrogens if row[1] is None]
    if amides:
        suffix = 'carbo' + (middle or 'x') + 'amide'
        groups = [(hydrazines[0][0], '1'), (hydrazines[0][1], '2'), (amides[0][0], 'N'), (arms, "N'")]
        return _join(mol, Chem, groups, 'hydrazine' + suffix, 'hydrazine-1-' + suffix)
    suffix = 'carbo' + middle + ('o' if middle in {'ximid', 'hydrazon'} else '') + 'hydrazide'
    options = []
    for parent, other in (hydrazines, hydrazines[::-1]):
        groups = [(parent[0], '1'), (parent[1], '2'), (other[0], 'N'), (other[1], "N'"), (arms, "N''")]
        name = _join(mol, Chem, groups, 'hydrazine' + suffix, 'hydrazine-1-' + suffix)
        if name:
            options.append((-len(parent[0]) - len(parent[1]), -len(parent[0]), prefix_alphabetization_key(name), name))
    return min(options)[-1] if options else ''


def _hydrazine_dicarboxamide(mol, Chem, sites):
    """Hydrazine-1,2-dicarboxamide and its thio analogues."""
    (first, left), (second, right) = sites
    if left[0] != right[0] or left[0] not in {'O', 'thio', 'seleno'}:
        return '', set()
    rows, alphas = [], []
    for index, (center, site) in enumerate(((first, left), (second, right))):
        amide = [row for row in site[2] if row[1] is None]
        hydrazine = [row for row in site[2] if row[1] is not None]
        if len(amide) != 1 or len(hydrazine) != 1 or site[3] is not None:
            return '', set()
        others = {sites[1 - index][0]}
        if not any(root in others for root, _b in hydrazine[0][1]):
            return '', set()
        alphas.append([arm for arm in hydrazine[0][0]])
        rows.append(amide[0][0])
    owned = left[4] | right[4]
    suffix = 'dicarbo' + ('x' if left[0] == 'O' else left[0]) + 'amide'
    options = []
    for a, b in ((0, 1), (1, 0)):
        name = _join(mol, Chem, [(alphas[a], '1'), (alphas[b], '2'), (rows[a], 'N^1'), (rows[b], 'N^2')],
                     'hydrazine-1,2-' + suffix, 'hydrazine-1,2-' + suffix)
        if name:
            options.append((-len(alphas[a]), -len(rows[a]), prefix_alphabetization_key(name), name))
    return (min(options)[-1], owned) if options else ('', set())


def _ester(mol, Chem, double, arms, nitrogens, ester):
    """Esters of carbamimidic and hydrazinecarboximidic acid and of their hydrazono analogues."""
    chalcogen, root, link = ester
    alpha, beta, _atoms = nitrogens[0]
    if double not in {'imido', 'hydrazono'} or chalcogen != 'O' and (double, beta) != ('imido', None):
        return ''
    if (double, beta) != ('imido', None) and any(order(mol, root, n.GetIdx()) > 1 and not n.GetIsAromatic()
                                                 and n.GetAtomicNum() != 6 for n in mol.GetAtomWithIdx(root).GetNeighbors()):
        return ''                   # an anhydride, named on its senior acid
    organyl = arm_text(mol, Chem, root, link)
    if not organyl or ' ' in organyl:
        return ''
    if beta is None:
        word = {'imido': 'carbamimid', 'hydrazono': 'carbamohydrazon'}[double] + (
            'o' + chalcogen if chalcogen != 'O' else '') + 'ate'
        name = _join(mol, Chem, [(alpha, 'N'), (arms, "N'")], word, word)
    else:
        word = {'imido': 'carboximidate', 'hydrazono': 'carbohydrazonate'}[double]
        name = _join(mol, Chem, [(alpha, '1'), (beta, '2'), (arms, 'N')], 'hydrazine' + word, 'hydrazine-1-' + word)
    return organyl + ' ' + name if name else ''


_AMIDES = {'imido': (0, 'methanimidamide'), 'hydrazono': (1, 'methanehydrazonamide')}


def _oxy_amide(mol, Chem, sites):
    """P-66.4.1.3.1: two unlike carbonic imides on one oxygen atom.

    The senior amide is a methanimidamide or methanehydrazonamide that carries
    the other group as an (acyl)oxy prefix.
    """
    (first, left), (second, right) = sites
    if left[3] is None or right[3] is None or left[3][1:] != (second, right[3][2]) or left[3][0] != 'O':
        return '', set()
    ranked = sorted(((site[2][0][1] is not None, _AMIDES[site[0]][0]), center, site) for center, site in sites
                    if site[0] in _AMIDES)
    if len(ranked) != 2 or ranked[0][0][0] or ranked[0][2][0] == ranked[1][2][0]:
        return '', set()
    _rank, center, (double, arms, nitrogens, ester, _atoms) = ranked[0]
    word = _AMIDES[double][1]
    text = arm_text(mol, Chem, ester[2], center)
    rows = _texts(mol, Chem, nitrogens[0][0], 'N')
    more = _texts(mol, Chem, arms, "N'")
    if not text or ' ' in text or rows is None or more is None:
        return '', set()
    rows += more
    if not rows:
        return enclose_name_unit(text) + word, left[4] | right[4]
    return format_prefixes([*rows, ('C', text)], hierarchical_enclosures=True) + word, left[4] | right[4]


def hydrazidine_decision(mol, Chem):
    """(H2N-NH)2C=N-NH2 is one acid derivative, not two hydrazines on a methylene group."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 6 and atom.GetDegree() == 3 and all(
                n.GetAtomicNum() == 7 for n in atom.GetNeighbors()):
            site = _read(mol, atom)
            if site is not None and all(row[1] is not None for row in site[2]):
                return carbonic_nitrogen_decision(mol, Chem)
    return None


def carbonic_nitrogen_decision(mol, Chem):
    if mol.GetNumHeavyAtoms() > 80 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1:
        return None
    sites = []
    for atom in mol.GetAtoms():
        site = _read(mol, atom)
        if site is not None and (site[3] is not None and site[0] in _AMIDES or site[0] == 'hydrazono'
                                 or any(row[1] is not None for row in site[2])):
            sites.append((atom.GetIdx(), site))
    if not sites or len(sites) > 2 or _unmodelled(mol) and not _nitro_only(mol):
        return None
    if len(sites) == 2:
        name, owned = _hydrazine_dicarboxamide(mol, Chem, sites)
        if not name:
            name, owned = _oxy_amide(mol, Chem, sites)
        rank = 2
    else:
        double, arms, nitrogens, ester, owned = sites[0][1]
        if ester is not None:
            name, rank = _ester(mol, Chem, double, arms, nitrogens, ester), 1
        elif all(row[1] is None for row in nitrogens):
            if arms or any(row[0] for row in nitrogens):
                return None
            name, rank = 'carbonohydrazonic diamide', 2
        else:
            name, rank = _hydrazine(mol, Chem, double, arms, nitrogens), 2
    if not name or _competes(mol, (), owned, rank):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class' if ' ' in name else 'substitutive',
                          frozenset(center for center, _site in sites), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
