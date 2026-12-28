"""P-51.4.1.1 and P-51.4.1.3: an 'a' chain with amide groups as the parent.

An unbranched chain with four or more heterounits beside its amide groups is a
replacement parent, N-cyclohexyl-...-tetraoxo-...-tetraazahexadecan-1-amide,
whatever amide, ester or ether links are in it. This holds only where the amide
is the senior class (P-41). The chain with most amide suffixes is senior
(P-44.1.1): three or more groups linked to it are all cited as carboxamide
(P-65.1.2.2.1), two at its ends as diamide, and a single one only where no ring
bears an amide group of its own (P-44.1.2.2) and where substitutive
nomenclature would not have more amide suffixes on one parent (P-51.4.1.3).
"""
from __future__ import annotations

import re

from .heterochain_parents import _units
from .replacement_chain_writer import _CHAIN, _SENIOR, ChainGroup, written_chains

_AMIDE = '[CX3;!R](=[OX1])[NX3;+0;!R]'       # an acyl group on a ring nitrogen atom is no amide (P-64.3)
_HYDRAZIDE = '[CX3;!R](=[OX1])[NX3;!R][#7]'  # class 12 of P-41, below the amides
# Classes 4 to 10 of P-41 off the rings. Ureas, guanidines and amidines rank below the carboxamides.
_SENIOR_GROUPS = ('[CX3](=[O,S,N])[O,S;H1,-]', '[CX3;!R](=[O,S,N])[O,S;!R]', '[S,As,B,Si,Se](=O)[O,F,Cl]',
                  '[P](=O)[O,N,S,F,Cl]', '[CX3](=[O,S])[F,Cl,Br,I]', '[P,B,Si,As][O,S]')
_LONGEST = 90


def replacement_amide_name(mol, Chem, name):
    """The amide on the 'a' chain where ``name`` has a shorter parent, or ''."""
    from .class_followups import _matches
    from .prefix_presentation import normalize_enclosing_marks

    # P-51.1.4: an 'a' chain with both amide groups goes before a multiplicative name.
    twice = re.search(r'(?<![a-z])(?:bis|di)\((?!.*(?:di|tri)(?:carbox)?amide\)$).*amide\)$', name)
    if ' ' in name or not name.endswith('amide') and not twice or not 14 <= mol.GetNumHeavyAtoms() <= 220:
        return ''
    if mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.GetAtomicNum() == 1
            for a in mol.GetAtoms()):
        return ''
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        from .prefix_only_groups import prefix_only_atoms

        if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - set(prefix_only_atoms(mol)):
            return ''
    hydrazides = {row[2] for row in _matches(mol, _HYDRAZIDE)}
    rows = [row for row in _matches(mol, _AMIDE) if row[2] not in hydrazides and _bears_carbon(mol, row[0])]
    if not rows or any(_matches(mol, query) for query in _SENIOR_GROUPS):
        return ''
    plans = _plans(mol, Chem, rows)
    if not plans or twice and len(plans[0][1]) < 2 or len(plans) > 12:
        return ''
    found = [row for path, groups in plans for row in _written(mol, Chem, path, groups)]
    return normalize_enclosing_marks(min(found)[1]) if found else ''


def _bears_carbon(mol, carbon):
    """A carboxamide, or a formamide; carbonic amides are ranked below them (P-42.2)."""
    return sum(n.GetAtomicNum() != 6 for n in mol.GetAtomWithIdx(carbon).GetNeighbors()) == 2


def _plans(mol, Chem, rows):
    """[(chain, its amide groups)] of the chains that P-44.1.1 and P-44.3 leave."""
    from .replacement_chain_polyamides import joined_amides, ring_amides, shared_chains

    shared = shared_chains(mol, Chem, rows)
    most = len(shared[0][1]) if shared else 1
    on_ring, on_carbon = ring_amides(mol, rows), joined_amides(mol, Chem, rows)
    if on_ring >= most or on_carbon > most:
        return []
    if shared:
        chains = shared
    elif on_carbon > 1:
        return []
    else:
        chains = [(path, (row,)) for row in rows for path in _chains(mol, row[0]) if _units(mol, path) > 3]
    ranked = [(chain_rank(mol, path), path, groups) for path, groups in chains]
    best = min((row[0] for row in ranked), default=None)
    return [(path, groups) for rank, path, groups in ranked if rank == best]


def chain_rank(mol, path):
    """P-44.3, then P-44.4.1.1 and P-44.4.1.2."""
    hetero = [z for i in path if (z := mol.GetAtomWithIdx(i).GetAtomicNum()) != 6]
    multiple = [order for a, b in zip(path, path[1:]) if (
        order := mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble()) > 1]
    return -len(hetero), -len(path), tuple(-hetero.count(z) for z in _SENIOR), -len(multiple), -multiple.count(2)


def onward_atoms(mol, path, phosphates=False):
    """The chain atoms that can follow the last atom of ``path``; ``phosphates`` admits -O-P(=O)(OH)-O-."""
    last = path[-1]
    return [n.GetIdx() for n in mol.GetAtomWithIdx(last).GetNeighbors()
            if n.GetIdx() not in path and not n.IsInRing() and (n.GetTotalValence() == _CHAIN.get(n.GetAtomicNum())
                                                                or phosphates and is_phosphate(n))
            and (n.GetAtomicNum() == 6 or n.GetDegree() > 1)
            and (mol.GetBondBetweenAtoms(last, n.GetIdx()).GetBondTypeAsDouble() in (1, 2)
                 or n.GetAtomicNum() == mol.GetAtomWithIdx(last).GetAtomicNum() == 6)
            and not _nitrile_carbon(n)]


def is_phosphate(atom):
    """The phosphorus atom of a neutral phosphate group that is bound to two or more organyl or phosphoryl groups."""
    near = atom.GetNeighbors()
    return atom.GetAtomicNum() == 15 and atom.GetTotalValence() == 5 and not atom.GetFormalCharge() and all(
        n.GetAtomicNum() == 8 and not n.GetFormalCharge() for n in near) and sum(n.GetDegree() == 2 for n in near) == 2


def _nitrile_carbon(atom):
    """The carbon atom of a cyano prefix is no chain atom (P-66.5.1.1.4)."""
    return atom.GetAtomicNum() == 6 and any(
        b.GetBondTypeAsDouble() == 3 and b.GetOtherAtom(atom).GetAtomicNum() == 7 for b in atom.GetBonds())


def _chains(mol, carbon):
    """The chains from the amide carbon atom to every other carbon atom that ends one."""
    start = next((n for n in mol.GetAtomWithIdx(carbon).GetNeighbors() if n.GetAtomicNum() == 6), None)
    if start is None or start.IsInRing():
        return
    yield from grown_chains(mol, (carbon, start.GetIdx()))


def grown_chains(mol, begun, barred=frozenset(), phosphates=False):
    """Every chain that goes on from ``begun`` as far as a carbon atom can end it."""
    stack = [begun]
    while stack:
        path = stack.pop()
        onward = [i for i in onward_atoms(mol, path, phosphates) if i not in barred]
        if mol.GetAtomWithIdx(path[-1]).GetAtomicNum() == 6 and (not onward or any(
                mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in onward)):
            yield path                      # a hetero branch may end without a carbon atom
        if len(path) < _LONGEST:
            stack.extend((*path, i) for i in onward)


def _written(mol, Chem, path, rows):
    """[(key, name)] of the chain with its (C, O, N) amide groups."""
    if rows[0][0] in path:          # a terminal suffix has the locant of its own carbon atom
        groups, word = [ChainGroup(c, frozenset((o, n)), ((n, ''),)) for c, o, n in rows], 'amide'
    else:                           # a carboxamide has that of its host
        groups, word = [ChainGroup(next(n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors() if n.GetIdx() in path),
                                   frozenset((c, o, n)), ((n, ''),)) for c, o, n in rows], 'carboxamide'
    return written_chains(mol, Chem, path, groups, word)
