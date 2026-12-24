"""P-65.1.7, P-65.2 and P-66: prefixes derived from carbon acids and amides.

An acyl, imidoyl or amido prefix takes the parent, numbering and prefixes of
the acid or amide it is derived from. That acid is built from the branch,
named by the ordinary route, and its ending is changed (propanoic acid to
propanoyl, ethanimidamide to ethanimidamido). Prefixes derived from carbonic
acid are written directly. ``None`` leaves a branch to the ordinary writers.
"""
from __future__ import annotations

import re
from functools import lru_cache

from .formatting import _prefix_needs_parentheses, enclose_name_unit, format_prefixes
from .modified_acid_names import (
    Site,
    _nitrogen_ligand,
    _others,
    arm_text,
    merge_prefixes,
    order,
    replace_ending,
    split_prefixes,
)

_HALIDO = {9: 'fluorid', 17: 'chlorid', 35: 'bromid', 53: 'iodid'}
_CHALCOGENO = {8: '', 16: 'othi', 34: 'oselen', 52: 'otellur'}
_AFFIX = {16: 'thio', 34: 'seleno', 52: 'telluro'}


@lru_cache(maxsize=8192)
def _named(smiles):
    from rdkit import Chem

    from .centre_operations import _engine_name
    mol = Chem.MolFromSmiles(smiles)
    return _engine_name(mol) if mol is not None else ''


def _branch_molecule(mol, Chem, atoms, root, caps, *, drop=()):
    """The branch alone, with ``caps`` [(atomic number, bond order)] on root."""
    atoms = sorted(set(atoms) - set(drop))
    copy, index = Chem.RWMol(), {}
    for idx in atoms:
        source = mol.GetAtomWithIdx(idx)
        atom = Chem.Atom(source.GetAtomicNum())
        atom.SetFormalCharge(source.GetFormalCharge())
        atom.SetIsAromatic(source.GetIsAromatic())
        if source.GetIsAromatic() and source.GetAtomicNum() != 6 or source.GetNoImplicit():
            atom.SetNumExplicitHs(source.GetNumExplicitHs())
        index[idx] = copy.AddAtom(atom)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in index and b in index:
            copy.AddBond(index[a], index[b], bond.GetBondType())
    for number, bond in caps:
        copy.AddBond(index[root], copy.AddAtom(Chem.Atom(number)), bond)
    out = copy.GetMol()
    out.GetAtomWithIdx(index[root]).SetNoImplicit(False)
    if Chem.SanitizeMol(out, catchErrors=True):
        return None
    return out


def _simple_scope(mol, atoms):
    return not any(
        mol.GetAtomWithIdx(i).GetIsotope() or mol.GetAtomWithIdx(i).GetNumRadicalElectrons()
        or int(mol.GetAtomWithIdx(i).GetChiralTag()) or mol.GetAtomWithIdx(i).HasQuery()
        for i in atoms) and not any(
        int(b.GetStereo()) for i in atoms for b in mol.GetAtomWithIdx(i).GetBonds())


def _charged(mol, atoms):
    return any(mol.GetAtomWithIdx(i).GetFormalCharge() for i in atoms)


def _related(mol, Chem, atoms, root, caps, *, drop=()):
    from rdkit import Chem as native
    other = _branch_molecule(mol, native, atoms, root, caps, drop=drop)
    return _named(native.MolToSmiles(other)) if other is not None else ''


def _unit(text, tail):
    return (enclose_name_unit(text) if _prefix_needs_parentheses(text) else text) + tail


def _organic_acyl(mol, Chem, root, atoms):
    """R-C(=O)- on a chain whose substituents reach the acyl name."""
    from rdkit import Chem as native
    single, double = native.BondType.SINGLE, native.BondType.DOUBLE
    acids = [i for i in atoms if i != root and _is_carboxy(mol, i)]
    copy = _branch_molecule(mol, native, atoms, root, [(8, single)])
    if copy is None:
        return ''
    if acids:
        # A carboxy group in the branch would share the acid suffix. A sulfo
        # group is junior to it and is cited in exactly the same places.
        rw, order_ = native.RWMol(copy), sorted(atoms)
        for i in acids:
            carbon = rw.GetAtomWithIdx(order_.index(i))
            carbon.SetAtomicNum(16)
            rw.AddBond(carbon.GetIdx(), rw.AddAtom(native.Atom(8)), double)
        copy = rw.GetMol()
        if native.SanitizeMol(copy, catchErrors=True):
            return ''
    name = _named(native.MolToSmiles(copy))
    if not re.search(r'(?:an|en|yn)oic acid$|(?<![a-z])acetic acid$|yl\)?acetic acid$|oacetic acid$|yacetic acid$|\)acetic acid$', name) or ' ' in name[:-5]:
        return ''
    if acids:
        split = split_prefixes(name[:-5])
        if name.endswith('acetic acid'):
            match = re.fullmatch(r'(.*)acetic acid', name)
            return '' if match.group(1) != 'sulfo' else 'carboxyacetyl'
        if split is None or 'sulfo' not in [p for _l, p in split[0]] or name.count('sulfo') != 1 and (
                'disulfo' not in name):
            return ''
        rows = [(loc, 'carboxy' if p == 'sulfo' else p) for loc, p in split[0]]
        if sum(p == 'carboxy' for _l, p in rows) != len(acids):
            return ''
        name = format_prefixes(rows, hierarchical_enclosures=True) + split[1] + ' acid'
    if name.endswith('acetic acid'):
        return name[:-len('ic acid')] + 'yl'
    return name[:-len('ic acid')] + 'yl'


def _is_carboxy(mol, idx):
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetAtomicNum() != 6 or atom.GetDegree() != 3:
        return False
    ends = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
    return len(ends) == 2 and sorted(n.GetTotalNumHs() for n in ends) == [0, 1]


def _plain_alkyl(mol, root, atoms, oxo):
    rest = atoms - {root, oxo}
    return all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).IsInRing()
               and mol.GetAtomWithIdx(i).GetTotalNumHs() >= 2 for i in rest)


def _carbon_prefix(mol, Chem, atom, host, atoms):
    root = atom.GetIdx()
    if atom.IsInRing() or atom.GetDegree() not in {2, 3} or order(mol, root, host.GetIdx()) != 1:
        return ''
    double = [n for n in atom.GetNeighbors() if n.GetIdx() != host.GetIdx()
              and order(mol, root, n.GetIdx()) == 2]
    single = [n for n in atom.GetNeighbors() if n.GetIdx() != host.GetIdx()
              and order(mol, root, n.GetIdx()) == 1]
    if len(double) != 1 or len(single) > 1:
        return ''
    double = double[0]
    number = double.GetAtomicNum()
    if number not in {7, 8, 16, 34, 52}:
        return ''
    chain_host = host.GetAtomicNum() == 6 and not host.IsInRing()
    other = single[0] if single else None
    if other is not None and other.GetAtomicNum() in _HALIDO and number != 7:
        if chain_host:
            return ''
        return 'carbono' + _HALIDO[other.GetAtomicNum()] + _CHALCOGENO[number] + 'oyl'
    if number in _CHALCOGENO:
        if other is None:
            return ''
        if other.GetAtomicNum() == 6:
            ends = _others(mol, other, root)
            if len(ends) == 1 and ends[0].GetAtomicNum() == 7 and order(
                    mol, other.GetIdx(), ends[0].GetIdx()) == 3 and ends[0].GetDegree() == 1:
                return '' if chain_host else 'carbonocyanid' + _CHALCOGENO[number] + 'oyl'
            if (number == 8 and not other.IsInRing() and not _is_carboxy(mol, other.GetIdx())
                    and not chain_host and not _plain_alkyl(mol, root, atoms, double.GetIdx())
                    and any(b.GetBondTypeAsDouble() == 1 for b in [mol.GetBondBetweenAtoms(root, other.GetIdx())])
                    and not _acid_like(mol, other, root)):
                return _organic_acyl(mol, Chem, root, atoms)
            return ''
        if other.GetAtomicNum() == 8 and other.GetDegree() == 2 and not chain_host:
            end = _others(mol, other, root)[0]
            if end.GetAtomicNum() == 8 and end.GetDegree() == 1:
                return 'carbonoperoxo' + (_CHALCOGENO[number][1:] + 'o' if number != 8 else '') + 'yl'
            if number == 8 and end.GetAtomicNum() == 6 and _acyl_carbon(mol, end, other.GetIdx()):
                text = arm_text(mol, Chem, other.GetIdx(), root)
                return _unit(text, 'carbonyl') if text else ''
        return ''
    # Carbon-nitrogen double bond: imidoyl and carbonimidoyl prefixes.
    site = Site(root, None, '', '', {root})
    kind = _nitrogen_ligand(mol, site, double, 'D')
    if kind is None:
        return ''
    if other is None or other.GetAtomicNum() == 6:
        if chain_host or kind != 'N' or any(mol.GetAtomWithIdx(arm).GetAtomicNum() == 8
                                            for _slot, arm, _blocked in site.arms):
            return ''  # hydrazones and oximes keep their ylidene prefixes
        caps = [(8, Chem.BondType.SINGLE), (8, Chem.BondType.DOUBLE)]
        drop = {double.GetIdx()}
        from .branch_rules import collect_subtree
        for _slot, arm, blocked in site.arms:
            drop |= set(collect_subtree(mol, arm, blocked))
        name = _related(mol, Chem, atoms, root, caps, drop=drop)
        acyl = replace_ending(name, 1, 'imidoyl', 'carboximidoyl') if name else ''
        if other is None:
            acyl = 'methanimidoyl'
            if not site.arms:
                return ''
        rows = [('N', arm_text(mol, Chem, arm, blocked)) for _slot, arm, blocked in site.arms]
        if not acyl or ' ' in acyl or not all(text for _l, text in rows):
            return ''
        return merge_prefixes(acyl, rows)
    if chain_host:
        return ''
    if other.GetAtomicNum() == 8 and other.GetDegree() == 1 and kind == 'N' and _hydroxyl(mol, double, root):
        return 'C,N-dihydroxycarbonimidoyl'
    if other.GetAtomicNum() == 7 and not site.arms:
        kind2 = _nitrogen_ligand(mol, site, other, 'S')
        if kind2 is None or site.arms:
            return ''
        return {('NN', 'N'): 'carbamohydrazonoyl', ('N', 'NN'): 'hydrazinecarboximidoyl',
                ('NN', 'NN'): 'hydrazinecarbohydrazonoyl'}.get((kind, kind2), '')
    return ''


def _carbon_reach(mol, root, atoms):
    """Acyclic carbon atoms joined to ``root`` through acyclic carbon."""
    found, pending = set(), [root]
    while pending:
        i = pending.pop()
        if i in found:
            continue
        found.add(i)
        pending.extend(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                       if n.GetIdx() in atoms and n.GetAtomicNum() == 6 and not n.IsInRing())
    return found


def _carboxyalkyl(mol, Chem, root, blocked, atoms):
    """P-65.1.2.2.3: a carboxy group ends a substituent chain.

    A sulfo group is attached at the same places without ever being part of
    the chain, so the chain and its locants are read with sulfo groups.
    """
    from rdkit import Chem as native

    from .component_mapping import mapped_general_branch
    acids = [i for i in _carbon_reach(mol, root, atoms) if _is_carboxy(mol, i)]
    if not acids or root in acids:
        return ''
    copy = native.RWMol(mol)
    for i in acids:
        carbon = copy.GetAtomWithIdx(i)
        carbon.SetAtomicNum(16)
        copy.AddBond(i, copy.AddAtom(native.Atom(8)), native.BondType.DOUBLE)
    copy = copy.GetMol()
    if native.SanitizeMol(copy, catchErrors=True):
        return ''
    copy = native.Mol(copy.ToBinary())
    text = mapped_general_branch(copy, native, root, blocked)[0]
    if text.startswith('sulfo') and len(acids) == 1 and text.count('sulfo') == 1:
        return 'carboxy' + text[len('sulfo'):] if re.fullmatch(r'sulfo[a-z]+yl', text) else ''
    split = split_prefixes(text) if text else None
    if split is None:
        return ''
    rows = [(loc, 'carboxy' if p == 'sulfo' else p) for loc, p in split[0]]
    if sum(p == 'carboxy' for _l, p in rows) != len(acids):
        return ''
    head = format_prefixes(rows, hierarchical_enclosures=True)
    return head + ('-' if split[1][:1].isdigit() else '') + split[1]


def _carbon_ylidene(mol, Chem, root, blocked):
    """P-29.3.2/P-46: the ylidene chain through a doubly bonded carbon."""
    from .branch_rules import collect_subtree
    from .ylidene_components import carbon_ylidene
    atom = mol.GetAtomWithIdx(root)
    carbons = [n for n in _others(mol, atom, blocked) if n.GetAtomicNum() == 6 and not n.IsInRing()]
    if len(carbons) != atom.GetDegree() - 1 and len(carbons) != 1 or not carbons:
        return None
    scope = frozenset(collect_subtree(mol, root, blocked))
    if blocked in scope or len(scope) < 3 or len(scope) > 60 or _charged(mol, scope):
        return None
    found = carbon_ylidene(mol, Chem, root, blocked, scope, terminal_contraction=True)
    return (found[0], scope) if found and found[0] else None


def _acid_like(mol, atom, blocked):
    """An oxalic-type neighbour: its acid would carry both groups."""
    return any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() != 6
               for b in atom.GetBonds() if b.GetOtherAtomIdx(atom.GetIdx()) != blocked)


def _acyl_carbon(mol, atom, blocked):
    return any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() == 8
               for b in atom.GetBonds() if b.GetOtherAtomIdx(atom.GetIdx()) != blocked)


def _hydroxyl(mol, atom, blocked):
    others = _others(mol, atom, blocked)
    return len(others) == 1 and others[0].GetAtomicNum() == 8 and others[0].GetDegree() == 1


def _nitrogen_prefix(mol, Chem, atom, host, atoms):
    """-N(R')-C(=X)R and -NH-SO2-Ar as amido prefixes (P-66.1.1.4.3)."""
    from .branch_rules import collect_subtree
    root = atom.GetIdx()
    if (atom.IsInRing() or atom.GetTotalValence() != 3 or atom.GetFormalCharge()
            or order(mol, root, host.GetIdx()) != 1):
        return ''
    arms = _others(mol, atom, host.GetIdx())
    if any(order(mol, root, n.GetIdx()) != 1 for n in arms):
        return ''
    acyls = []
    for n in arms:
        doubles = [m for m in _others(mol, n, root) if order(mol, n.GetIdx(), m.GetIdx()) == 2]
        if n.GetAtomicNum() == 6 and not n.IsInRing() and len(doubles) == 1 and doubles[0].GetAtomicNum() in {
                7, 8, 16, 34, 52}:
            acyls.append((n, doubles[0]))
        elif n.GetAtomicNum() == 16 and len(doubles) in {1, 2} and all(
                m.GetAtomicNum() == 8 for m in doubles) and n.GetDegree() == len(doubles) + 2:
            acyls.append((n, None))
        elif n.GetAtomicNum() != 6:
            return ''
    if len(acyls) != 1:
        return ''
    acyl, double = acyls[0]
    others = [m for m in _others(mol, acyl, root) if double is None and order(mol, acyl.GetIdx(), m.GetIdx()) == 1
              or double is not None and m.GetIdx() != double.GetIdx()]
    if double is None:
        if len(others) != 1 or others[0].GetAtomicNum() != 6 or len(arms) != 1:
            return ''
        if others[0].IsInRing() and all(
                n.GetIsAromatic() or n.GetIdx() == acyl.GetIdx() for i in atoms
                if mol.GetAtomWithIdx(i).IsInRing() for n in mol.GetAtomWithIdx(i).GetNeighbors()) and all(
                mol.GetAtomWithIdx(i).GetAtomicNum() == 6 or i in {root, acyl.GetIdx()}
                or mol.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx() == acyl.GetIdx() for i in atoms) and len(
                atoms) == 10:
            return ''
        name = _related(mol, Chem, atoms, root, [])
        match = re.fullmatch(r'(.+(?:sulfon|sulfin))amide', name)
        return match.group(1) + 'amido' if match and ' ' not in name else ''
    if len(others) > 1 or others and others[0].GetAtomicNum() != 6:
        return ''
    if double.GetAtomicNum() == 8:
        if len(arms) == 1:
            if not others or others[0].IsInRing() or _plain_alkyl(mol, acyl.GetIdx(), atoms - {root}, double.GetIdx()):
                return ''  # established simple amido prefixes
        if any(_is_carboxy(mol, i) or i != acyl.GetIdx() and i != root and _amide_like(mol, i, root)
               for i in atoms):
            return ''
        name = _related(mol, Chem, atoms, root, [])
        if not name.endswith('amide') or ' ' in name or re.search(r'(?:di|tri|sulfon|sulfin|ox)amide$', name):
            return ''
        return name[:-1] + 'o'
    site = Site(acyl.GetIdx(), None, '', '', {acyl.GetIdx()})
    chain, ring = {16: ('thioamido', 'carbothioamido'), 34: ('selenoamido', 'carboselenoamido'),
                   52: ('telluroamido', 'carbotelluroamido')}.get(double.GetAtomicNum(), ('', ''))
    drop = {double.GetIdx()}
    if not chain:
        kind = _nitrogen_ligand(mol, site, double, 'D')
        if kind is None or kind == 'N' and double.GetDegree() > 1 and _hydroxyl(mol, double, acyl.GetIdx()):
            return ''
        chain, ring = {'N': ('imidamido', 'carboximidamido'),
                       'NN': ('hydrazonamido', 'carbohydrazonamido')}[kind]
        drop |= site.atoms - {acyl.GetIdx()}
        for _slot, arm, blocked in site.arms:
            drop |= set(collect_subtree(mol, arm, blocked))
    drop.add(root)
    rows = [('N′', arm_text(mol, Chem, arm, blocked)) for _slot, arm, blocked in site.arms]
    for n in arms:
        if n.GetIdx() != acyl.GetIdx():
            drop |= set(collect_subtree(mol, n.GetIdx(), root))
            rows.append(('N', arm_text(mol, Chem, n.GetIdx(), root)))
    if not all(text for _l, text in rows):
        return ''
    name = _related(mol, Chem, atoms, acyl.GetIdx(),
                    [(8, Chem.BondType.DOUBLE), (7, Chem.BondType.SINGLE)], drop=drop)
    name = replace_ending(name, 1, chain, ring) if name.endswith('amide') and ' ' not in name else ''
    return merge_prefixes(name, rows) if name else ''


def _amide_like(mol, idx, root):
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetAtomicNum() != 6 or atom.IsInRing():
        return False
    return _acyl_carbon(mol, atom, -1) and any(
        n.GetAtomicNum() in {7, 8, 16} and order(mol, idx, n.GetIdx()) == 1 for n in atom.GetNeighbors())


def modified_acid_prefix(mol, Chem, root, blocked):
    """(text, atoms) for a branch derived from an acid or amide, or None."""
    atom, host = mol.GetAtomWithIdx(root), mol.GetAtomWithIdx(blocked)
    number = atom.GetAtomicNum()
    if number == 8:
        if (atom.GetDegree() == 2 and not atom.IsInRing() and not atom.GetFormalCharge()
                and _hydroxyl(mol, atom, blocked) and not atom.GetIsotope()):
            end = _others(mol, atom, blocked)[0]
            if end.GetTotalNumHs() == 1 and not end.GetIsotope() and not end.GetFormalCharge():
                return 'hydroperoxy', frozenset({root, end.GetIdx()})
    if number in {8, 16, 34, 52}:
        if atom.GetDegree() != 2 or atom.IsInRing() or atom.GetFormalCharge() or atom.GetTotalValence() != 2:
            return None
        end = _others(mol, atom, blocked)
        if len(end) != 1 or end[0].GetAtomicNum() != 6 or not any(
                b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(end[0]).GetAtomicNum() != 6
                for b in end[0].GetBonds()):
            return None
        inner = modified_acid_prefix(mol, Chem, end[0].GetIdx(), root)
        if inner is None:
            return None
        tail = {8: 'oxy', 16: 'sulfanyl', 34: 'selanyl', 52: 'tellanyl'}[number]
        return _unit(inner[0], tail), inner[1] | {root}
    if number == 6 and not atom.IsInRing() and order(mol, root, blocked) == 2:
        return _carbon_ylidene(mol, Chem, root, blocked)
    if number == 6 and atom.GetTotalNumHs() and not atom.IsInRing() and all(
            b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds()):
        if host.GetAtomicNum() == 6 and not host.IsInRing() and not host.GetIsAromatic() and host.GetDegree() < 2:
            return None
        from .branch_rules import collect_subtree
        atoms = frozenset(collect_subtree(mol, root, blocked))
        if (blocked in atoms or len(atoms) < 4 or not _simple_scope(mol, atoms) or len(atoms) > 60
                or _charged(mol, atoms)):
            return None
        text = _carboxyalkyl(mol, Chem, root, blocked, atoms)
        return (text, atoms) if text else None
    if number == 6:
        if atom.IsInRing() or not any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(atom).GetAtomicNum() != 6
                                      for b in atom.GetBonds()):
            return None
    elif number != 7 or atom.IsInRing() or atom.GetDegree() < 2:
        return None
    from .branch_rules import collect_subtree
    atoms = frozenset(collect_subtree(mol, root, blocked))
    if blocked in atoms or not _simple_scope(mol, atoms) or len(atoms) > 60:
        return None
    if _charged(mol, atoms):
        from .acid_class_seniority import _nitro_charges
        if {i for i in atoms if mol.GetAtomWithIdx(i).GetFormalCharge()} - _nitro_charges(mol):
            return None
    writer = _carbon_prefix if number == 6 else _nitrogen_prefix
    text = writer(mol, Chem, atom, host, atoms)
    return (text, atoms) if text else None


_LIGAND_JOIN = re.compile(
    r'(?P<head>.+(?:yl|oxy|ylidene))(?P<tail>amino|imino|oxy|sulfanyl|selanyl|tellanyl|sulfinyl|sulfonyl|carbonyl|silyl)')


def enclosed_single_ligand(mol, root, blocked, text):
    """P-16.5.1.1: enclose a compound prefix joined to its one linking atom.

    With a single ligand on the linking atom everything before the joint is
    that ligand, so (chloromethyl)selanyl needs no parsing of its head.
    """
    if len(text) < 11 or text[0] in '([{' and text[-1] in ')]}':
        return text
    match = _LIGAND_JOIN.fullmatch(text)
    if match is None:
        return text
    atom = mol.GetAtomWithIdx(root)
    if atom.IsInRing() or sum(1 for n in atom.GetNeighbors()
                              if n.GetIdx() != blocked and n.GetAtomicNum() > 1
                              and not (n.GetAtomicNum() == 8 and n.GetDegree() == 1)) != 1:
        return text
    head = match['head']
    if not head.isalpha() or not _prefix_needs_parentheses(head) or match['tail'] == 'oxy' and head.endswith(
            ('disulfan', 'diselan')):
        return text
    if match['tail'] == 'carbonyl' and head.endswith('phenyl'):
        return text
    return enclose_name_unit(head) + match['tail']
