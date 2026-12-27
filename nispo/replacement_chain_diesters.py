"""P-51.4.1/P-65.6.3.3.4: diesters and diacids on a chain with four or more heterounits.

A chain between two carboxylic, carbamic or carbonic ester groups that is
interrupted by at least four heterounits is a replacement parent. Amide and
ester linkages inside it are cited as aza or oxa and oxo. Any branch is an
ordinary substituent prefix.
"""
from __future__ import annotations

from itertools import combinations

from .constants import ROOTS
from .naming_methods import MethodDecision
from .replacement_chain_writer import _CHAIN, _SENIOR, multiple_bonds, stem

RULE = 'P-51.4.1/P-65.6.3.3.4'
_KINDS = {'ester', 'carbamate', 'carbonate'}
_ACID_KINDS = {'acid', 'carbonic-acid'}


def replacement_chain_diester_decision(mol, Chem):
    count = mol.GetNumAtoms()
    if (not 14 <= count <= 150 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery()
                   or a.GetAtomicNum() < 2 for a in mol.GetAtoms())):
        return None
    ends = _end_groups(mol)
    if len(ends) < 2:
        return None
    plans = [plan for a, b in combinations(ends, 2) if (plan := _plan(mol, Chem, a, b)) is not None]
    if not plans or not _principal_class(mol, plans[0][1]):
        return None
    best = min(_chain_rank(mol, path) for path, *_ in plans)
    rows = [row for path, acid, arms in plans if _chain_rank(mol, path) == best
            for row in _named(mol, Chem, path, acid, arms)]
    if not rows:
        return None
    key = min(row[0] for row in rows)
    name, path, locants = min((row[1:] for row in rows if row[0] == key), key=lambda row: (len(row[0]), row[0]))
    heavy = frozenset(range(count))
    return MethodDecision(name, 'functional-class' if ' ' in name and not name.endswith('acid') else 'substitutive',
                          frozenset((path[0], path[-1])), heavy, RULE, locants,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _end_groups(mol):
    """(carbon, oxo O, O of the ester or OH group) for every C(=O)O off a ring."""
    rows = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3:
            continue
        oxygen = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8]
        oxo = [n for n in oxygen if mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 2]
        if len(oxo) == 1:
            rows += [(atom.GetIdx(), oxo[0].GetIdx(), n.GetIdx()) for n in oxygen
                     if n.GetIdx() != oxo[0].GetIdx() and not n.IsInRing()
                     and all(m.GetAtomicNum() == 6 for m in n.GetNeighbors())]
    return rows


def _plan(mol, Chem, first, last):
    """(path, acid, arms) for one chain that satisfies P-51.4.1.1, or None."""
    from .replacement_eligibility import acyclic_replacement_eligibility

    (a, oxo_a, link_a), (b, oxo_b, link_b) = first, last
    if a == b:
        return None
    path = tuple(Chem.GetShortestPath(mol, a, b))
    if len(path) < 9 or len(path) not in ROOTS or {link_a, link_b} & set(path):
        return None
    atoms = [mol.GetAtomWithIdx(i) for i in path]
    if any(x.IsInRing() or _CHAIN.get(x.GetAtomicNum()) != x.GetTotalValence() for x in atoms) or any(
            mol.GetBondBetweenAtoms(x.GetIdx(), y.GetIdx()).GetBondTypeAsDouble() != 1
            and not x.GetAtomicNum() == y.GetAtomicNum() == 6 for x, y in zip(atoms, atoms[1:])):
        return None
    acid = [mol.GetAtomWithIdx(i).GetTotalNumHs() == 1 for i in (link_a, link_b)]
    if acid[0] != acid[1] or acid[0] and 8 in (atoms[1].GetAtomicNum(), atoms[-2].GetAtomicNum()):
        return None
    if not acyclic_replacement_eligibility(
            mol, path, principal_group_atoms={oxo_a, link_a, oxo_b, link_b},
            has_principal_suffix=True, hydrazine_unit=True).eligible:
        return None
    if any(_acylated_amino_acid(mol, path, k) for k in (0, -1)):
        return None
    return path, acid[0], ((a, oxo_a, link_a), (b, oxo_b, link_b))


def _acylated_amino_acid(mol, path, end):
    """The end of a peptide, which keeps its amino acid names (P-103)."""
    inner = path[1:4] if end == 0 else path[-2:-5:-1]
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in inner]
    return numbers == [6, 7, 6] and any(
        b.GetBondTypeAsDouble() == 2 for b in mol.GetAtomWithIdx(inner[2]).GetBonds())


def _principal_class(mol, acid):
    """Whether esters (or acids) are the senior class, so both ends take the suffix."""
    from .extended_inventory import selection_inventory

    inventory = selection_inventory(mol)
    kinds = _ACID_KINDS if acid else _KINDS
    if not inventory.supported or not inventory.principal or any(g.kind not in kinds for g in inventory.principal):
        return False
    # P-51.4.1.3: no suffix group may be lost. Off the chain it would have to be a prefix.
    return True


def _chain_rank(mol, path):
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    hetero = [z for z in numbers if z != 6]
    return -len(hetero), -len(path), tuple(-hetero.count(z) for z in _SENIOR)  # P-44.3


def _named(mol, Chem, path, acid, ends):
    from .component_mapping import MappedComponent, decorate_component, mapped_general_branch
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import stereo_numbering
    from .ring_units import join_replacements

    inside, owned = set(path), set(path)
    suffix_atoms = {i for _, oxo, link in ends for i in (oxo, link)}
    owned |= suffix_atoms
    arms = [] if acid else [_arm(mol, Chem, carbon, oxo, link) for carbon, oxo, link in ends]
    if any(arm is None for arm in arms):
        return
    for arm in arms:
        if arm.atoms & owned:
            return
        owned |= arm.atoms
    prefixes = []
    for host in path:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            root = neighbor.GetIdx()
            if root in inside or root in suffix_atoms:
                continue
            if neighbor.GetAtomicNum() == 8 and neighbor.GetDegree() == 1 and mol.GetBondBetweenAtoms(
                    host, root).GetBondTypeAsDouble() == 2:
                text, members = 'oxo', frozenset((root,))
            else:
                text, members = mapped_general_branch(mol, Chem, root, host)
            if not text or root not in members or members & owned or any(c.isspace() for c in text):
                return
            owned |= members
            prefixes.append((host, text))
    if owned != set(range(mol.GetNumAtoms())):
        return
    size = len(path)
    for order, order_arms in ((path, arms), (path[::-1], arms[::-1])):
        place = {i: k for k, i in enumerate(order, 1)}
        groups = {}
        for i in order:
            number = mol.GetAtomWithIdx(i).GetAtomicNum()
            if number != 6:
                groups.setdefault(number, []).append((place[i], str(place[i]), ''))
        words = _organyl_words(mol, Chem, order_arms, size)
        if words is None:
            return
        double, triple = multiple_bonds(mol, order)
        parent = (f"{join_replacements(groups)}{stem(size, double, triple)}e-1,{size}-"
                  f"{'dioic acid' if acid else 'dioate'}")
        mapping = tuple((i, str(place[i])) for i in order)
        text = decorate_component(mol, Chem, MappedComponent(
            parent, mapping, frozenset(path), tuple((str(place[host]), text) for host, text in prefixes),
            frozenset(range(mol.GetNumAtoms())) - inside, systematic_parent=True))
        if not text:
            return
        cited = sorted((prefix_alphabetization_key(text), text, place[host]) for host, text in prefixes)
        key = (sorted(row[0] for rows in groups.values() for row in rows),
               [sorted(row[0] for row in groups.get(z, ())) for z in _SENIOR],
               sorted(double + triple), double,
               sorted(place[host] for host, _ in prefixes), [row[2] for row in cited],
               stereo_numbering(mol, dict(mapping)))
        yield key, (words + ' ' if words else '') + text, order, mapping


def _arm(mol, Chem, carbon, oxo, link):
    from .functional_inventory import CharacteristicGroup
    from .mapped_ester_general import mapped_ester_arm

    return mapped_ester_arm(mol, Chem, CharacteristicGroup('ester', carbon, (carbon, oxo, link), -1, link))


def _organyl_words(mol, Chem, arms, size):
    from .mapped_ester_general import ester_organyl_words

    if not arms:
        return ''
    return ester_organyl_words(mol, Chem, tuple(arms), ('1', str(size))) or None
