"""P-51.4.1.1 and P-51.4.1.3: acyl prefixes on 'a' chains.

An acyl group whose unbranched chain has four or more heterounits is named from the acid on that chain,
whatever amide, ester or ether links are in it: ...-tetraoxatridecan-13-oyl (P-65.1.7.4.1), and
...-13-amido for R-CO-NH- (P-66.1.1.4.3). The terminal carbon atom of the chain is that of the group.
"""
from __future__ import annotations

import re
from functools import lru_cache

from .molecule_cache import mol_cache_dict

_YL_CARBONYL = re.compile(r"(?:az|ox|thi)a[a-z]+an-\d+-yl(?=[)\]}]carbonyl(?:[)\]}](?:amino|oxy))?$)")
_MARK = '_in_peptide_acid'
_FREE_END = '[NX3;$(N[CX3]=[OX1])][CX4][CX3](=[OX1])[OX2H1,OX1-]'
_PEPTIDE_LINK = '[NX3;!R;$(N[CX3]=[OX1])][CX4][CX3](=[OX1])[#7,#8]'


def acyl_chain_prefix(mol, Chem, root, blocked):
    """The prefix R-CO-, R-CO-O-, R-CO-NH- or R-CO-NR'- at the atom ``root``, or ''."""
    from .acyclic_parent_scope import may_hold_replacement_chain

    if not may_hold_replacement_chain(mol):
        return ''
    in_peptide_acid(mol, Chem)
    atom = mol.GetAtomWithIdx(root)
    if atom.GetAtomicNum() not in (6, 7, 8) or atom.IsInRing() or atom.GetFormalCharge() or atom.GetIsotope():
        return ''
    cache = mol_cache_dict(mol, 'acyl_chain_prefix')
    if (root, blocked) not in cache:
        cache[root, blocked] = ''                # a branch cannot hold itself
        cache[root, blocked] = _prefix(mol, Chem, atom, blocked)
    return cache[root, blocked]


def acyl_chain_spelling(mol, Chem, root, blocked, text):
    """``text``, or the prefix on its 'a' chain where that is cited as ...-yl}carbonyl (P-65.1.7.4.1)."""
    end = _YL_CARBONYL.search(text) if 'yl' in text else None
    if end is None or mol.GetAtomWithIdx(root).GetAtomicNum() not in (6, 7, 8):
        return text
    depth, k = 1, end.end()
    while depth and k:
        k -= 1
        depth += (text[k] in ')]}') - (text[k] in '([{')
    if text[:k].strip('([{'):                    # that chain is inside a larger group
        return text
    atom = mol.GetAtomWithIdx(root)
    if atom.IsInRing() or atom.GetFormalCharge() or atom.GetIsotope():
        return text
    return _prefix(mol, Chem, atom, blocked, peptides=True) or text


def acyl_chain_branch(mol, Chem, root, blocked):
    """(prefix, atoms of the branch) for the mapped writers, or ('', no atoms)."""
    from .branch_rules import collect_subtree

    text = acyl_chain_prefix(mol, Chem, root, blocked)
    return text, frozenset(collect_subtree(mol, root, blocked)) if text else frozenset()


def _prefix(mol, Chem, atom, blocked, peptides=False):
    from .formatting import enclose_name_unit

    root = atom.GetIdx()
    if atom.GetAtomicNum() == 6:
        return _acyl(mol, Chem, root, blocked, 'oyl', (), peptides) if mol.GetAtomWithIdx(blocked).GetAtomicNum() != 8 or (
            mol.GetAtomWithIdx(blocked).GetDegree() == 2) else ''
    if any(b.GetBondTypeAsDouble() != 1 for b in atom.GetBonds()):
        return ''
    around = [n for n in atom.GetNeighbors() if n.GetIdx() != blocked]
    acyls = [n.GetIdx() for n in around if _oxo(mol, n) is not None]
    if len(acyls) != 1 or any(n.GetAtomicNum() != 6 for n in around):
        return ''
    if atom.GetAtomicNum() == 8:
        text = _acyl(mol, Chem, acyls[0], root, 'oyl', (), peptides)
        return enclose_name_unit(text) + 'oxy' if text else ''
    rest = [n.GetIdx() for n in around if n.GetIdx() != acyls[0]]
    return _acyl(mol, Chem, acyls[0], root, 'amido', rest, peptides)


def _oxo(mol, atom):
    """The oxygen atom of the acyl group R-CO- on this carbon atom, or None."""
    if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3 or atom.GetIsotope():
        return None
    found = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1 and not n.GetFormalCharge()
             and not n.GetIsotope() and mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 2]
    return found[0].GetIdx() if len(found) == 1 else None


def in_peptide_acid(mol, Chem):
    """P-103.3: whether ``mol`` is, or was cut from, a peptide with a free C-terminal acid group.

    The residues of such a peptide are cited one by one.
    """
    if not mol.HasProp(_MARK):                   # copies of the molecule keep the mark
        mol.SetBoolProp(_MARK, mol.HasSubstructMatch(_query(_FREE_END)))
    return mol.GetBoolProp(_MARK)


def _holds_links(mol, chains):
    links = {row[0] for row in mol.GetSubstructMatches(_query(_PEPTIDE_LINK))}
    return any(not links.isdisjoint(path) for path in chains)


@lru_cache(maxsize=None)
def _query(text):
    from rdkit import Chem
    return Chem.MolFromSmarts(text)


def _acyl(mol, Chem, carbon, blocked, ending, on_nitrogen, peptides):
    from .branch.functional_groups import _with_substituent_atom_stereo_prefix
    from .branch_rules import collect_subtree
    from .component_mapping import _general_branch_stereo_is_cited, mapped_general_branch
    from .heterochain_parents import _units
    from .replacement_chain_amides import chain_rank, grown_chains
    from .constants import ROOTS
    from .replacement_substituent_chains import _other_element, _row, carboxy_carbons

    centre = mol.GetAtomWithIdx(carbon)
    oxygen = _oxo(mol, centre)
    start = next((n for n in centre.GetNeighbors() if n.GetIdx() not in (oxygen, blocked)), None)
    if oxygen is None or start.GetAtomicNum() != 6 or start.IsInRing() or start.GetIdx() in carboxy_carbons(mol):
        return ''
    atoms = frozenset(collect_subtree(mol, carbon, blocked))
    if blocked in atoms or any(mol.GetAtomWithIdx(i).GetIsotope() or _other_element(mol.GetAtomWithIdx(i))
                               for i in atoms):
        return ''
    # P-46.1.1 to P-46.1.4: most heteroatoms, then the longest chain.
    best, chains = None, []
    for path in grown_chains(mol, (carbon, start.GetIdx()), carboxy_carbons(mol) | {blocked, oxygen}):
        if len(path) not in ROOTS or _units(mol, path) < 4:
            continue
        rank = chain_rank(mol, path)
        if best is None or rank < best:
            best, chains = rank, []
        if rank == best:
            chains.append(path)
    if not chains or len(chains) > 12 or not peptides and in_peptide_acid(mol, Chem) and _holds_links(
            mol, chains):
        return ''
    extra = []
    for i in on_nitrogen:                        # P-66.1.1.4.3: (N-methyl...amido)
        text = mapped_general_branch(mol, Chem, i, blocked)[0]
        if not text or ' ' in text:
            return ''
        extra.append(('N', text))
    rows = [row for path in chains for way in (path, path[::-1])
            if (row := _row(mol, Chem, way, carbon, atoms - {oxygen}, ending, extra))]
    if not rows:
        return ''
    _key, text, path = min(rows)
    text = _with_substituent_atom_stereo_prefix(mol, path, text)
    owned = atoms.union(*(collect_subtree(mol, i, blocked) for i in on_nitrogen))
    return text if _general_branch_stereo_is_cited(mol, Chem, owned, text) else ''
