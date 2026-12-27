"""P-51.4.1.1: 'a' chains with phosphorus atoms that carry a carboxylic acid, carboxylate or aminium suffix.

Phosphoric and polyphosphoric acids are functional parents only while they are
the principal class. Beside a carboxylic acid (P-42.1), its anion or a cation
(P-41) each -O-, -P(O)(OH)- and -O- is a heterounit, and four of them in one
chain with a carbon atom make it the parent: 5-hydroxy-5,10-dioxo-4,6,9-trioxa-
5λ5-phospha...-1-oic acid. The numbering of the chain is fixed by its
heteroatoms (P-51.4.1.2).
"""
from __future__ import annotations

from .constants import MULT, ROOTS
from .heterochain_parents import _RANK, _units

_VALENCES = {6: (4,), 7: (3,), 8: (2,), 15: (3, 5), 16: (2,)}
_ACID = '[CX3;!R](=[OX1])[OX2H1]'
_ANION = '[CX3;!R](=[OX1])[OX1-]'


def phospha_chain_name(mol, Chem, name):
    """The name on the senior 'a' chain when ``name`` has another parent, or ''."""
    if not name or mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms()) or not any(
            a.GetAtomicNum() == 15 and not a.IsInRing() for a in mol.GetAtoms()):
        return ''
    group = _principal_group(mol)
    if group is None:
        return ''
    word, sites, own, amine = group
    chains = _chains(mol, Chem, sites, own, word == 'aminium')
    if not chains:
        return ''
    best = min(_seniority(mol, path) for path in chains)
    chains = [path for path in chains if _seniority(mol, path) == best]
    if _units(mol, chains[0]) < 4 or not all(any(mol.GetAtomWithIdx(i).GetAtomicNum() == 15 for i in path)
                                             for path in chains):
        return ''
    rows = [_named(mol, Chem, path, word, own, amine) for chain in chains for path in (chain, chain[::-1])]
    rows = [row for row in rows if row is not None]
    if len(rows) != 2 * len(chains):
        return ''               # P-44.4 cannot be applied to a chain that has no name
    return min(rows)[1]


def _principal_group(mol):
    """(suffix, possible chain atoms, atoms of the suffix, aminium nitrogen atom) of the only senior group, or None."""
    from .acid_class_seniority import _nitro_charges
    from .class_followups import _matches
    from .replacement_chain_suffixes import _acylated_amino_acid

    inner = _nitro_charges(mol)
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge() and a.GetIdx() not in inner]
    negative = [a for a in charged if a.GetFormalCharge() < 0]
    if negative:
        # P-72.7 (a): a phosphate group with more anionic centres would be the parent anion.
        rows = _matches(mol, _ANION)
        rest = {a.GetIdx() for a in negative} - {row[2] for row in rows}
        hosts = [mol.GetAtomWithIdx(i).GetNeighbors()[0] for i in rest]
        if (len(rows) != 1 or any(h.GetAtomicNum() != 15 or h.GetDegree() != 4 for h in hosts)
                or len({h.GetIdx() for h in hosts}) != len(hosts) or any(_linked_centres(h, hosts) for h in hosts)
                or any(n.GetAtomicNum() != 8 for h in hosts for n in h.GetNeighbors())
                or any(a.GetFormalCharge() > 0 and (a.GetAtomicNum() != 7 or a.IsInRing() or a.GetTotalValence() != 4
                                                    or a.GetTotalNumHs() not in (0, 3)) for a in charged)):
            return None
        word = 'oate'
    elif charged:
        atom = charged[0]
        if (len(charged) != 1 or atom.GetFormalCharge() != 1 or atom.GetAtomicNum() != 7 or atom.IsInRing()
                or atom.GetTotalValence() != 4 or any(b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds())
                or any(n.GetAtomicNum() != 6 or n.IsInRing() for n in atom.GetNeighbors())):
            return None
        return 'aminium', {n.GetIdx() for n in atom.GetNeighbors()}, frozenset({atom.GetIdx()}), atom.GetIdx()
    else:
        rows, word = _matches(mol, _ACID), 'oic acid'
    if len(rows) != 1 or len(_matches(mol, '[CX3](=[O,S,N])[O,S;H1,-]')) != 1 or _acylated_amino_acid(mol, rows[0][0]):
        return None
    return word, {rows[0][0]}, frozenset(rows[0][1:]), None


def _linked_centres(host, hosts):
    """Whether another anionic phosphorus atom belongs to the same polyphosphoric acid."""
    others = {h.GetIdx() for h in hosts} - {host.GetIdx()}
    return any(n.GetIdx() in others for o in host.GetNeighbors() for n in o.GetNeighbors())


def _chains(mol, Chem, sites, own, anywhere):
    """The unbranched chains between the ends of the acyclic skeleton that hold a site of the suffix."""
    allowed = set()
    for atom in mol.GetAtoms():
        i, number = atom.GetIdx(), atom.GetAtomicNum()
        if atom.IsInRing() or i in own or atom.GetFormalCharge() or number not in _VALENCES or (
                atom.GetTotalValence() not in _VALENCES[number]) or number not in (6, 15) and atom.GetDegree() < 2:
            continue
        allowed.add(i)
    near = {i: [n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in allowed] for i in allowed}
    while True:                 # P-51.4.1.4: the chain ends in a carbon or phosphorus atom
        gone = {i for i in allowed if len(near[i]) < 2 and mol.GetAtomWithIdx(i).GetAtomicNum() not in (6, 15)}
        if not gone:
            break
        allowed -= gone
        near = {i: [n for n in near[i] if n in allowed] for i in allowed}
    ends = [i for i in allowed if len(near[i]) < 2 or i in sites]
    rows = []
    for k, start in enumerate(ends):
        for end in ends[k + 1:]:
            if not anywhere and not sites & {start, end}:
                continue
            path = Chem.GetShortestPath(mol, start, end)
            if (len(path) in ROOTS and sites & set(path) and allowed.issuperset(path) and not any(
                    mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() != 1
                    and {mol.GetAtomWithIdx(a).GetAtomicNum(), mol.GetAtomWithIdx(b).GetAtomicNum()} != {6}
                    for a, b in zip(path, path[1:]))):
                rows.append(tuple(path))
    return rows


def _unsaturation(mol, path):
    orders = [mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() for a, b in zip(path, path[1:])]
    return [[k for k, order in enumerate(orders, 1) if order == kind] for kind in (2, 3)]


def _seniority(mol, path):
    """P-44.3 and P-44.4.1.1 to P-44.4.1.2."""
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    hetero = [z for z in numbers if z != 6]
    double, triple = _unsaturation(mol, path)
    return (-len(hetero), -len(path), [-hetero.count(z) for z in _RANK], -len(double) - len(triple), -len(double))


def _branch(mol, Chem, root, host):
    """(prefix, atoms) of one substituent of the chain."""
    from .class_followups import _side
    from .component_mapping import mapped_general_branch
    from .ring_frames import branch_prefix
    from .senior_inorganic_esters import _arm

    atom = mol.GetAtomWithIdx(root)
    if atom.GetAtomicNum() == 8 and atom.GetDegree() == 1:
        if atom.GetFormalCharge():
            return 'oxido', frozenset({root})
        if mol.GetBondBetweenAtoms(root, host).GetBondTypeAsDouble() == 2:
            return 'oxo', frozenset({root})
    if atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == 1 and atom.GetDegree() == 1:
        return 'azaniumyl', frozenset({root})
    members = frozenset(_side(mol, root, host))
    for text, atoms in ((_arm(mol, Chem, root, host), members), mapped_general_branch(mol, Chem, root, host),
                        branch_prefix(mol, Chem, root, host)):
        if text and atoms == members and not any(c.isspace() for c in text):
            return text, members
    return '', members


def _named(mol, Chem, path, word, own, amine):
    """(P-31.1.4 and P-45 key, name) of the chain numbered from its first atom, or None."""
    from .component_mapping import MappedComponent, decorate_component
    from .formatting import prefix_alphabetization_key
    from .parent_annotations import stereo_numbering
    from .ring_units import join_replacements

    place = {i: k for k, i in enumerate(path, 1)}
    inside, prefixes, owned, groups = set(path), [], set(path) | own, {}
    if amine is None:
        sites = [i for i in path for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in own
                 and n.GetIdx() not in place and (n.GetAtomicNum() == 6 or n.GetTotalNumHs() or n.GetFormalCharge())]
        sites = sites or [next(i for i in path if any(n.GetIdx() in own for n in mol.GetAtomWithIdx(i).GetNeighbors()))]
    else:
        sites = [min((n.GetIdx() for n in mol.GetAtomWithIdx(amine).GetNeighbors() if n.GetIdx() in inside), key=place.get)]
    for host in (*path, *(() if amine is None else (amine,))):
        atom = mol.GetAtomWithIdx(host)
        if host in inside and atom.GetAtomicNum() != 6:
            standard = {7: 3, 8: 2, 15: 3, 16: 2}[atom.GetAtomicNum()]
            valence = atom.GetTotalValence()
            groups.setdefault(atom.GetAtomicNum(), []).append(
                (place[host], str(place[host]), str(valence) if valence != standard else ''))
        for neighbour in atom.GetNeighbors():
            root = neighbour.GetIdx()
            if root in inside or root in own:
                continue
            text, members = _branch(mol, Chem, root, host)
            if not text or members & owned:
                return None
            owned |= members
            prefixes.append((host, 'N' if host == amine else str(place[host]), text))
    if owned != set(range(mol.GetNumAtoms())):
        return None
    double, triple = _unsaturation(mol, path)
    stem = join_replacements(groups) + ROOTS[len(path)]
    for where, term in ((double, 'en'), (triple, 'yn')):
        if where:
            stem += ('a' if len(where) > 1 and stem[-2:] not in ('en', 'yn') else '') + (
                f"-{','.join(map(str, where))}-{MULT[len(where)] if len(where) > 1 else ''}{term}")
    if not double and not triple:
        stem += 'an'
    where = sorted(place[i] for i in sites)
    if word.startswith('dio'):
        parent = f'{stem}e{word}'                   # P-65.1.2.1: the ends need no locants
    else:
        parent = f"{stem}{'e' if len(sites) > 1 else ''}-{','.join(map(str, where))}-{word}"
    mapping = tuple((i, str(place[i])) for i in path)
    text = decorate_component(mol, Chem, MappedComponent(
        parent, mapping, frozenset(path), tuple((where, text) for _host, where, text in prefixes),
        frozenset(range(mol.GetNumAtoms())) - inside, systematic_parent=True))
    if not text:
        return None
    numbered = [(place[host], text) for host, _where, text in prefixes if host in place]
    cited = sorted((prefix_alphabetization_key(text), text, k) for k, text in numbered)
    return ((sorted(k for rows in groups.values() for k, *_rest in rows),
             [sorted(k for k, *_rest in groups.get(z, ())) for z in _RANK],
             where, sorted(double + triple), double, -len(numbered), sorted(k for k, _text in numbered),
             [row[2] for row in cited], stereo_numbering(mol, dict(mapping)) or ()), text)
