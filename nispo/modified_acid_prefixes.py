"""P-65.1.7, P-65.2 and P-66: prefixes derived from carbon acids and amides.

An acyl, imidoyl or amido prefix takes the parent, numbering and prefixes of
the acid or amide it is derived from. That acid is built from the branch,
named by the ordinary route, and its ending is changed (propanoic acid to
propanoyl, ethanimidamide to ethanimidamido). Prefixes derived from carbonic
acid are written directly. ``None`` leaves a branch to the ordinary writers.
"""
from __future__ import annotations

import re

from .constants import ROOTS
from .formatting import _prefix_needs_parentheses, enclose_name_unit, format_prefixes
from .modified_acid_names import (
    _PLAIN_PREFIX,
    Site,
    _enclosed_end,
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


_NAMES: dict[str, str] = {}


def _named(smiles):
    """The name of a related structure; an answer cut short by a self-reference is not kept."""
    from rdkit import Chem

    from .centre_operations import _engine_name, self_references
    if smiles in _NAMES:
        return _NAMES[smiles]
    before = self_references()
    mol = Chem.MolFromSmiles(smiles)
    name = _engine_name(mol) if mol is not None else ''
    if name or before == self_references():
        if len(_NAMES) >= 8192:
            _NAMES.clear()
        _NAMES[smiles] = name
    return name


def _branch_molecule(mol, Chem, atoms, root, caps, *, drop=()):
    """The branch alone, with ``caps`` [(atomic number, bond order)] on root."""
    if _configured(mol, atoms):
        return _configured_branch(mol, Chem, set(atoms) - set(drop), root, caps)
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


def _configured(mol, atoms):
    return any(int(mol.GetAtomWithIdx(i).GetChiralTag()) or any(
        int(b.GetStereo()) for b in mol.GetAtomWithIdx(i).GetBonds()) for i in atoms)


def _configured_branch(mol, Chem, atoms, root, caps):
    """The capped branch with its configuration, or None if a descriptor would change."""
    from .stereochemistry import _indexed_bond_stereochemistry, assigned_atom_stereochemistry

    def labels(graph, index):
        """Descriptors of the kept atoms and bonds under their original numbers."""
        rows = {index[i]: text for i, text in assigned_atom_stereochemistry(
            graph, Chem, atom_order='idx', include_pseudo=True) if i in index}
        rows.update((frozenset({index[a], index[b]}), text) for a, b, text in _indexed_bond_stereochemistry(
            graph, Chem) if a in index and b in index)
        return rows

    copy = Chem.RWMol(mol)
    for number, bond in caps:
        copy.AddBond(root, copy.AddAtom(Chem.Atom(number)), bond)
    for i in reversed(range(mol.GetNumAtoms())):
        if i not in atoms:
            copy.RemoveAtom(i)
    order_ = sorted(atoms)
    out = copy.GetMol()
    cut = out.GetAtomWithIdx(order_.index(root))
    cut.SetNoImplicit(False)
    if Chem.SanitizeMol(out, catchErrors=True):
        return None
    out = Chem.Mol(out)
    before, after = labels(mol, {i: i for i in atoms}), labels(out, dict(enumerate(order_)))
    tagged = {i for i in atoms if int(mol.GetAtomWithIdx(i).GetChiralTag())}
    return out if before == after and tagged <= before.keys() else None


def _simple_scope(mol, atoms, *, configured=False):
    return not any(
        mol.GetAtomWithIdx(i).GetIsotope() or mol.GetAtomWithIdx(i).GetNumRadicalElectrons()
        or mol.GetAtomWithIdx(i).HasQuery() for i in atoms) and (configured or not _configured(mol, atoms))


def _acyl_configuration(mol, root, atoms):
    """Whether every configuration of a C- or N-rooted acyl branch lies off its C=X bonds."""
    near = [mol.GetAtomWithIdx(root), *(n for n in mol.GetAtomWithIdx(root).GetNeighbors() if n.GetIdx() in atoms)]
    return not any(int(b.GetStereo()) or int(a.GetChiralTag()) and a.GetAtomicNum() != 6 for a in near[:1]
                   for b in a.GetBonds()) and not any(
        int(b.GetStereo()) and 6 != b.GetOtherAtom(a).GetAtomicNum() for a in near for b in a.GetBonds())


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
    if copy is None or acids and _configured(mol, atoms):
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
        if (number == 8 and other.GetAtomicNum() == 7 and other.GetDegree() == 2 and not other.IsInRing()
                and other.GetTotalNumHs() == 1 and not chain_host):
            end = _others(mol, other, root)[0]
            if end.GetAtomicNum() == 16 and end.GetTotalValence() == 6 and sum(
                    n.GetAtomicNum() == 8 and n.GetDegree() == 1 for n in end.GetNeighbors()) == 2:
                # P-66.1.1.4.1.1: (methanesulfonyl)carbamoyl is not cut at its nitrogen atom.
                text = arm_text(mol, Chem, end.GetIdx(), other.GetIdx())
                return enclose_name_unit(text) + 'carbamoyl' if text and ' ' not in text else ''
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
    if other is not None and other.GetAtomicNum() not in {6, 7}:
        return _carbonimidoyl(mol, Chem, root, double, other)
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
        if kind2 is None:
            return ''
        if site.arms:
            # A substituted hydrazine keeps its own locants.
            rows = [('2' if slot.endswith('β') else '1', arm_text(mol, Chem, arm, blocked))
                    for slot, arm, blocked in site.arms]
            if kind2 != 'NN' or not all(text for _l, text in rows) or any(
                    mol.GetAtomWithIdx(arm).GetAtomicNum() == 7 and text != 'nitroso'
                    for (_l, text), (_s, arm, _b) in zip(rows, site.arms)):
                return ''
            return format_prefixes(rows, hierarchical_enclosures=True) + (
                'hydrazine-1-carboximidoyl' if kind == 'N' else 'hydrazine-1-carbohydrazonoyl')
        return {('NN', 'N'): 'carbamohydrazonoyl', ('N', 'NN'): 'hydrazinecarboximidoyl',
                ('NN', 'NN'): 'hydrazinecarbohydrazonoyl'}.get((kind, kind2), '')
    return ''


def _carbonimidoyl(mol, Chem, root, double, other):
    """P-65.2.1.5: -C(=N-R)-X on the divalent acyl group of carbonimidic acid.

    A halogen is part of the acid name (carbonochloridimidoyl); every other
    ligand is a prefix with the italic locant C. Writing the group as
    (X)(imino)methyl would leave open which atom carries X.
    """
    site = Site(root, None, '', '', {root})
    kind = _nitrogen_ligand(mol, site, double, 'N')
    if kind is None or kind == 'NN' and site.arms or len(site.arms) > 1:
        return ''
    rows = [('N', arm_text(mol, Chem, arm, blocked)) for _slot, arm, blocked in site.arms]
    ending = 'imidoyl' if kind == 'N' else 'ohydrazonoyl'
    if other.GetAtomicNum() in _HALIDO:
        if other.GetDegree() != 1 or other.GetIsotope():
            return ''
        parent = 'carbono' + _HALIDO[other.GetAtomicNum()] + ending
    else:
        if other.IsInRing() or other.GetFormalCharge() and other.GetAtomicNum() not in {15, 16}:
            return ''
        parent = 'carbon' + ending
        rows.insert(0, ('C', arm_text(mol, Chem, other.GetIdx(), root)))
    if not all(text for _locant, text in rows) or any(' ' in text for _locant, text in rows):
        return ''
    text = format_prefixes(rows, hierarchical_enclosures=True)
    return re.sub('^N,C-', 'C,N-', text) + parent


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
    scope = frozenset(collect_subtree(mol, root, blocked))
    if not carbons and atom.GetDegree() == 3 and blocked not in scope and len(scope) <= 60 and not _charged(
            mol, scope) and not int(mol.GetBondBetweenAtoms(root, blocked).GetStereo()):
        # P-29.6.2.3 and P-62.2.1.1.1: anilino(phenyl)methylidene
        ends = _others(mol, atom, blocked)
        if sorted(n.GetAtomicNum() for n in ends) == [6, 7] and all(order(mol, root, n.GetIdx()) == 1 for n in ends):
            texts = [arm_text(mol, Chem, n.GetIdx(), root) for n in ends]
            if all(texts) and any(text.endswith('anilino') for text in texts):
                return format_prefixes([('', text) for text in texts], omit_locants=True, hierarchical_enclosures=True,
                                       separate_unlocanted=True) + 'methylidene', scope
    if len(carbons) != atom.GetDegree() - 1 and len(carbons) != 1 or not carbons:
        return None
    if blocked in scope or len(scope) < 3 or len(scope) > 60 or _charged(mol, scope):
        return None
    found = carbon_ylidene(mol, Chem, root, blocked, scope, terminal_contraction=True)
    if not found or not found[0]:
        return None
    from .ylidene_configuration import shared_bond_label
    label = shared_bond_label(mol, Chem, root, blocked)
    if label:
        # P-93.5.1.4: the parent cites the configuration of this bond.
        from .molecule_cache import mol_cache_dict
        mol_cache_dict(mol, 'exocyclic_parent_bond_stereo')[(root, blocked, found[0], scope)] = label
    return found[0], scope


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


def _oxy_imidohydrazido(mol, Chem, atom, host):
    """-NH-NH-C(=NH)-OR as a C-(R-oxy)methanimidohydrazido prefix (P-66.4.2.3.4)."""
    path = [host, atom]
    for number in (7, 6):
        near = [n for n in _others(mol, path[-1], path[-2].GetIdx())]
        if (len(near) != 1 or near[0].GetAtomicNum() != number or near[0].IsInRing()
                or order(mol, path[-1].GetIdx(), near[0].GetIdx()) != 1):
            return ''
        path.append(near[0])
    carbon = path[-1]
    near = _others(mol, carbon, path[-2].GetIdx())
    imide = [n for n in near if n.GetAtomicNum() == 7 and order(mol, carbon.GetIdx(), n.GetIdx()) == 2]
    link = [n for n in near if n.GetAtomicNum() in {8, 16} and n.GetDegree() == 2 and not n.IsInRing()]
    if len(near) != 2 or len(imide) != 1 or len(link) != 1 or imide[0].GetDegree() != 1:
        return ''
    text = arm_text(mol, Chem, link[0].GetIdx(), carbon.GetIdx())
    if not text or ' ' in text:
        return ''
    text = re.sub(r'^\(([a-z]+)\)(?=(?:oxy|sulfanyl)$)', r'\1', text)
    return 'C-' + (f'({text})' if _prefix_needs_parentheses(text) else text) + 'methanimidohydrazido'


def _nitrogen_prefix(mol, Chem, atom, host, atoms):
    """-N(R')-C(=X)R and -NH-SO2-Ar as amido prefixes (P-66.1.1.4.3)."""
    from .branch_rules import collect_subtree
    root = atom.GetIdx()
    if atom.GetDegree() == 2 and host.GetAtomicNum() == 6:
        text = _oxy_imidohydrazido(mol, Chem, atom, host)
        if text:
            return text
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
        elif n.GetAtomicNum() == 16 and _sulfur_imide(mol, n, root):
            # P-66.4.1.3: the prefix of an imidamide of sulfur ends in 'amido'.
            if len(arms) != 1 or _sulfur_imide(mol, n, root)[0].GetAtomicNum() != 6:
                return ''
            name = _related(mol, Chem, atoms, root, [])
            match = re.fullmatch(r'(.+(?:sulfinimid|sulfonimid|sulfonodiimid))amide', name)
            return match.group(1) + 'amido' if match and ' ' not in name else ''
        elif n.GetAtomicNum() not in {6, 8, 9, 17, 35, 53}:
            return ''
    if len(acyls) != 1:
        return ''
    acyl, double = acyls[0]
    if any(n.GetAtomicNum() not in {6, 16} for n in arms) and (double is None or double.GetAtomicNum() not in {16, 34, 52}):
        return ''               # the oxygen acids are read by acid_amido_prefix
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


def _acid_masks(mol, atoms, root):
    """Carboxy groups that would compete with the acid at ``root``, as the halogen that stands for them.

    Chlorine sorts next to 'carboxy' and is never a suffix or part of a chain,
    so it holds the place and the citation order of a carboxy prefix (P-65.1.2.2.3).
    """
    acids = [i for i in atoms if i != root and _is_carboxy(mol, i)]
    if not acids:
        return [], 0, ''
    present = {mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms}
    number, word = next(((n, w) for n, w in ((17, 'chloro'), (35, 'bromo')) if n not in present), (0, ''))
    return (acids, number, word) if number else None


def _descriptors(Chem, mol):
    """CIP descriptors of the atoms and, keyed by their two ends, of the double bonds."""
    from .stereochemistry import _indexed_bond_stereochemistry, assigned_atom_stereochemistry
    mol = Chem.Mol(mol)
    rows = dict(assigned_atom_stereochemistry(mol, Chem, atom_order='idx', include_pseudo=True))
    rows.update((frozenset((a, b)), text) for a, b, text in _indexed_bond_stereochemistry(mol, Chem))
    return rows


def _same_descriptors(Chem, copy, wanted):
    """Turn the configurations of ``copy`` until every descriptor is the wanted one."""
    stereo = Chem.BondStereo
    other = {stereo.STEREOE: stereo.STEREOZ, stereo.STEREOZ: stereo.STEREOE,
             stereo.STEREOCIS: stereo.STEREOTRANS, stereo.STEREOTRANS: stereo.STEREOCIS}
    for _attempt in range(3):
        found = _descriptors(Chem, copy)
        wrong = [i for i, text in wanted.items() if found.get(i) != text]
        if not wrong:
            return found.keys() == wanted.keys()
        if any({found.get(i), wanted[i]} not in ({'R', 'S'}, {'E', 'Z'}) for i in wrong):
            return False
        for i in wrong:
            if isinstance(i, frozenset):
                bond = copy.GetBondBetweenAtoms(*i)
                if bond.GetStereo() not in other:
                    return False
                bond.SetStereo(other[bond.GetStereo()])
            else:
                copy.GetAtomWithIdx(i).InvertChirality()
    return False


def _acyl_acid_name(mol, atoms, root):
    """The name of the acid R-COOH of an acyl branch, its own acid groups as carboxy prefixes."""
    from rdkit import Chem as native

    copy = _branch_molecule(mol, native, atoms, root, [(8, native.BondType.SINGLE)])
    masks = _acid_masks(mol, atoms, root)
    if copy is None or masks is None:
        return ''
    acids, number, word = masks
    if acids and any(b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms and int(b.GetStereo()) > 1
                     and b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 7 for b in mol.GetBonds()):
        return ''  # P-44.1.2.2: the ring acid beyond a configured N=N bond is the parent, not this prefix
    if acids:
        order_ = sorted(atoms)
        wanted = _descriptors(native, copy) if _configured(mol, atoms) else {}
        rw, gone = native.RWMol(copy), []
        for i in acids:
            carbon = rw.GetAtomWithIdx(order_.index(i))
            gone += [n.GetIdx() for n in carbon.GetNeighbors() if n.GetAtomicNum() == 8]
            carbon.SetAtomicNum(number)
        kept = [i for i in range(rw.GetNumAtoms()) if i not in gone]
        for i in sorted(gone, reverse=True):
            rw.RemoveAtom(i)
        copy = rw.GetMol()
        if native.SanitizeMol(copy, catchErrors=True) or not _same_descriptors(native, copy, {
                frozenset(map(kept.index, i)) if isinstance(i, frozenset) else kept.index(i): text
                for i, text in wanted.items()}):
            return ''
    name = _named(native.MolToSmiles(copy))
    if acids:
        if word not in name:
            return ''
        from .prefix_presentation import normalize_enclosing_marks
        # P-16.5.1.1: (carboxymethoxy)imino
        name = re.sub(r'carboxymethoxy(?=imino)', '(carboxymethoxy)', name.replace(word, 'carboxy'))
        name = normalize_enclosing_marks(name)
    return name


def _acetic_rows(head):
    """Prefixes of a substituted acetic acid, whose locant 2 the acid leaves out (P-14.3.4.6)."""
    rows, at = [], 0
    while at < len(head):
        if head[at] in '([{':
            end = _enclosed_end(head, at)
            if end < 0:
                return None
            rows.append(('2', head[at + 1:end - 1]))
            at = end
            continue
        word = re.match(r'[a-z]+', head[at:])
        if word is None or rows:
            return None
        text = word.group(0)
        times = next((n for w, n in (('di', 2), ('tri', 3)) if text.startswith(w)
                      and text[len(w):] in _PLAIN_PREFIX), 1)
        if times == 1 and text in {'bis', 'tris'}:
            return None
        rows += [('2', text[{1: 0, 2: 2, 3: 3}[times]:])] * times
        at += len(text)
    return rows


def _anilino(mol, Chem, atoms, root, arms):
    """P-62.2.1.1.1: -N(R)-C6H5 is N-R-anilino."""
    if not any(n.GetIsAromatic() for n in arms):
        return ''
    name = _related(mol, Chem, atoms, root, [])
    return name[:-len('aniline')] + 'anilino' if name.endswith('aniline') and ' ' not in name else ''


def _diazenyl_descriptor(name):
    """P-93.4.2.1: the descriptor of the one N=N bond stands with diazenyl, 4-[(E)-phenyldiazenyl]benzamido."""
    from .prefix_presentation import normalize_enclosing_marks
    found = re.match(r'\([EZ]\)-', name)
    ends = [m.end() for m in re.finditer(r'diazenyl(?=[)\]}])', name)]
    if found is None or len(ends) != 1 or name.count('diazen') != 1:
        return name
    depth, at = 0, ends[0] - 1
    while at >= found.end() and (depth or name[at] not in '([{'):
        depth += (name[at] in ')]}') - (name[at] in '([{')
        at -= 1
    if at < found.end():
        return name
    return normalize_enclosing_marks(name[found.end():at + 1] + found.group(0) + name[at + 1:])


def _formyl(mol, atom):
    return atom.GetAtomicNum() == 6 and atom.GetDegree() == 2 and atom.GetTotalNumHs() == 1 and any(
        n.GetAtomicNum() == 8 and order(mol, atom.GetIdx(), n.GetIdx()) == 2 for n in atom.GetNeighbors())


def acid_amido_prefix(mol, Chem, root, blocked, atoms):
    """P-66.1.1.4.3: -N(R')-CO-R takes the name of the amide with 'amido' for 'amide'.

    The acid R-COOH is senior to every amide, so its name keeps the numbering
    of the acyl group whatever amide, ester or acid groups R carries.
    """
    from .branch_rules import collect_subtree
    atom, host = mol.GetAtomWithIdx(root), mol.GetAtomWithIdx(blocked)
    if (atom.GetAtomicNum() != 7 or atom.IsInRing() or atom.GetFormalCharge() or atom.GetTotalValence() != 3
            or host.GetAtomicNum() != 6 or order(mol, root, blocked) != 1 or len(atoms) > 120
            or not _simple_scope(mol, atoms, configured=True)):
        return ''
    arms = _others(mol, atom, blocked)
    # The amide nitrogen may also carry hydroxy, alkoxy or halogen (P-65.1.3.4, P-66.1.1.4.3).
    if not arms or any(n.GetAtomicNum() not in {6, 8, 9, 16, 17, 35, 53} or n.GetAtomicNum() == 8 and n.IsInRing()
                       or order(mol, root, n.GetIdx()) != 1 for n in arms):
        return ''
    hetero = next((n for n in arms if n.GetAtomicNum() not in {6, 16}), None)
    if hetero is not None and len(arms) == 2 and any(_formyl(mol, n) for n in arms):
        text = arm_text(mol, Chem, hetero.GetIdx(), root)
        return merge_prefixes('formamido', [('N', text)]) if text and ' ' not in text else ''
    acyls = [n for n in arms if not n.IsInRing() and (n.GetAtomicNum() == 16 or _acyl_carbon(mol, n, root))]
    if not acyls:
        return _anilino(mol, Chem, atoms, root, arms) if hetero is None else ''
    if not host.IsInRing() and _acyl_carbon(mol, host, root):
        return ''
    if _charged(mol, atoms):
        return ''
    if len(acyls) == 2:
        # P-66.1.2: N-acetylacetamido; a ring acid is senior to a chain acid.
        on_ring = [any(m.IsInRing() for m in _others(mol, n, root)) for n in acyls]
        texts = [arm_text(mol, Chem, n.GetIdx(), root) for n in acyls]
        if any(n.GetAtomicNum() != 6 for n in acyls) or on_ring[0] == on_ring[1] and texts[0] != texts[1]:
            return ''
        acyls = [acyls[on_ring.index(max(on_ring))]]
    acyl = acyls[0]
    rows = []
    for n in arms:
        if n.GetIdx() != acyl.GetIdx():
            text = arm_text(mol, Chem, n.GetIdx(), root)
            if not text or ' ' in text:
                return ''
            rows.append(('N', text))
    if acyl.GetAtomicNum() == 16:
        if sorted((n.GetAtomicNum(), order(mol, acyl.GetIdx(), n.GetIdx()))
                  for n in _others(mol, acyl, root)) not in ([(6, 1), (8, 2)], [(6, 1), (8, 2), (8, 2)]):
            return ''
        name = _related(mol, Chem, frozenset(collect_subtree(mol, acyl.GetIdx(), root)), acyl.GetIdx(),
                        [(7, Chem.BondType.SINGLE)])
        return merge_prefixes(name[:-1] + 'o', rows) if re.search(
            r'(?<!di)sulf[oi]namide$', name) and ' ' not in name else ''
    ends = [n for n in _others(mol, acyl, root) if order(mol, acyl.GetIdx(), n.GetIdx()) == 1]
    if (len(ends) != 1 or acyl.GetDegree() != 3 or not (ends[0].GetAtomicNum() == 6 or ends[0].IsInRing()
                                                        and ends[0].GetAtomicNum() == 7)
            or not ends[0].IsInRing() and _acid_like(mol, ends[0], acyl.GetIdx())
            and any(n.GetAtomicNum() in {7, 8} and order(mol, ends[0].GetIdx(), n.GetIdx()) == 1
                    for n in _others(mol, ends[0], acyl.GetIdx()))):
        return ''  # oxamoylamino and the prefixes of oxalic acid have their own rules
    name = _acyl_acid_name(mol, frozenset(collect_subtree(mol, acyl.GetIdx(), root)), acyl.GetIdx())
    if not name.endswith(' acid') or ' ' in name[:-5]:
        return ''
    name = _diazenyl_descriptor(name)
    if name.endswith('acetic acid'):
        stereo = re.match(r'\((?:\d*[RSEZrs],?)+\)-', name)
        head = stereo.group(0) if stereo else ''
        if name[len(head):len(head) + 1].isdigit():
            return merge_prefixes(name[:-len('ic acid')] + 'amido', rows)
        found = _acetic_rows(name[len(head):-len('acetic acid')])
        if found is None:
            return ''
        return head + format_prefixes([*found, *rows], hierarchical_enclosures=True) + 'acetamido'
    if name.endswith('carboxylic acid') and not re.search(r'di?carboxylic acid$', name):
        name = name[:-len('ylic acid')] + 'amido'
    elif name.endswith('benzoic acid'):
        name = name[:-len('oic acid')] + 'amido'
    elif re.search(r'(?:an|en|yn)(?:-\d+-)?oic acid$', name):      # an 'a' chain keeps its locant (P-51.4.1.2)
        name = name[:-len('oic acid')] + 'amido'
    else:
        return ''
    return merge_prefixes(name, rows)


def _sulfur_imide(mol, atom, blocked):
    """(ligand, imide nitrogens, oxygens) of -S(=NH)R, -S(=O)(=NH)R and -S(=NH)2R, or None."""
    if (atom.GetAtomicNum() != 16 or atom.IsInRing() or atom.GetFormalCharge() or atom.GetTotalNumHs()
            or order(mol, atom.GetIdx(), blocked) != 1 or atom.GetTotalValence() not in {4, 6}):
        return None
    others = _others(mol, atom, blocked)
    single = [n for n in others if order(mol, atom.GetIdx(), n.GetIdx()) == 1]
    double = [n for n in others if order(mol, atom.GetIdx(), n.GetIdx()) == 2]
    imides = [n for n in double if n.GetAtomicNum() == 7]
    if (len(single) != 1 or not imides or len(single) + len(double) != len(others)
            or 2 * len(double) + 2 != atom.GetTotalValence() or any(
                n.GetDegree() > 1 or n.GetFormalCharge() or n.GetAtomicNum() not in {7, 8} for n in double)):
        return None
    return single[0], imides, len(double) - len(imides)


def _sulfur_imidoyl(mol, Chem, atom, blocked):
    """P-65.3.2.3: H2N-S(=NH)- is S-aminosulfinimidoyl."""
    row = _sulfur_imide(mol, atom, blocked)
    if row is None or row[0].GetAtomicNum() != 7:
        return _organyl_sulfur_imidoyl(mol, Chem, atom, blocked)
    ligand, imides, oxygens = row
    if ligand.IsInRing() or ligand.GetFormalCharge() or ligand.GetTotalValence() != 3:
        return ''
    text = arm_text(mol, Chem, ligand.GetIdx(), atom.GetIdx())
    if not text:
        return ''
    if not text.isalpha():
        text = enclose_name_unit(text)
    elif _prefix_needs_parentheses(text):
        text = f'({text})'
    kind = 'sulfonodiimidoyl' if len(imides) == 2 else 'sulfonimidoyl' if oxygens else 'sulfinimidoyl'
    return f'S-{text}{kind}'


def _organyl_sulfur_imidoyl(mol, Chem, atom, blocked):
    """P-65.3.2.2.2: CH3-S(=O)(=NH)- is methanesulfonimidoyl, from methanesulfonimidic acid."""
    from .branch_rules import collect_subtree
    arms = _others(mol, atom, blocked)
    single = [n for n in arms if order(mol, atom.GetIdx(), n.GetIdx()) == 1]
    double = [n for n in arms if order(mol, atom.GetIdx(), n.GetIdx()) == 2]
    atoms = frozenset(collect_subtree(mol, atom.GetIdx(), blocked))
    if (atom.IsInRing() or atom.GetFormalCharge() or atom.GetTotalNumHs() or order(mol, atom.GetIdx(), blocked) != 1
            or len(single) != 1 or single[0].GetAtomicNum() != 6 or not any(n.GetAtomicNum() == 7 for n in double)
            or any(n.GetAtomicNum() not in {7, 8} for n in double) or len(double) not in {1, 2}
            or blocked in atoms or len(atoms) > 60 or not _simple_scope(mol, atoms) or _charged(mol, atoms)):
        return ''
    name = _related(mol, Chem, atoms, atom.GetIdx(), [(8, Chem.BondType.SINGLE)])
    return name[:-len('ic acid')] + 'oyl' if re.search(
        r'sulf(?:on|in)(?:di)?imidic acid$', name) and ' ' not in name[:-5] else ''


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
    if number == 16:
        text = _sulfur_imidoyl(mol, Chem, atom, blocked)
        if text:
            from .branch_rules import collect_subtree
            return text, frozenset(collect_subtree(mol, root, blocked))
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
    if number == 6 and atom.GetDegree() == 3 and not atom.IsInRing() and not atom.GetIsotope():
        ends = _others(mol, atom, blocked)
        if (order(mol, root, blocked) == 1 and all(
                n.GetAtomicNum() == 8 and n.GetDegree() == 1 and not n.GetIsotope() for n in ends)
                and sorted((n.GetFormalCharge(), order(mol, root, n.GetIdx()), n.GetTotalNumHs())
                           for n in ends) == [(-1, 1, 0), (0, 2, 0)]):
            return 'carboxylato', frozenset({root, *(n.GetIdx() for n in ends)})  # P-72.6.1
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
    if blocked not in atoms and number == 7 and len(atoms) <= 60 and not _acyl_configuration(mol, root, atoms):
        text = _configured_imidamido(mol, Chem, atom, host, atoms)
        return (text, atoms) if text else None
    if blocked in atoms or len(atoms) > 60 or not _simple_scope(
            mol, atoms, configured=_acyl_configuration(mol, root, atoms)):
        return None
    if _charged(mol, atoms):
        from .acid_class_seniority import _nitro_charges
        if {i for i in atoms if mol.GetAtomWithIdx(i).GetFormalCharge()} - _nitro_charges(mol):
            return None
    writer = _carbon_prefix if number == 6 else _nitrogen_prefix
    text = writer(mol, Chem, atom, host, atoms)
    return (text, atoms) if text else None


def _configured_imidamido(mol, Chem, atom, host, atoms):
    """P-66.4.1.3.3: -NH-C(=NR)R' with the descriptor of its C=N bond before the name, (E)-N'-methylethanimidamido."""
    from .molecule_cache import mol_cache_dict
    from .ring_frames import _without_junction
    from .stereochemistry import assigned_bond_stereochemistry

    ends = [(n.GetIdx(), b.GetOtherAtomIdx(n.GetIdx())) for n in atom.GetNeighbors() if n.GetAtomicNum() == 6
            and n.GetIdx() != host.GetIdx() for b in n.GetBonds() if b.GetStereo()
            and b.GetOtherAtom(n).GetAtomicNum() == 7]
    if len(ends) != 1 or _charged(mol, atoms):
        return ''
    label = next((d for a, b, d in assigned_bond_stereochemistry(mol, Chem) if {a, b} == set(ends[0])), '')
    plain = _without_junction(mol, Chem, *ends[0]) if label else None
    root = atom.GetIdx()
    if plain is None or not _simple_scope(plain, atoms, configured=_acyl_configuration(plain, root, atoms)):
        return ''
    text = _nitrogen_prefix(plain, Chem, plain.GetAtomWithIdx(root), plain.GetAtomWithIdx(host.GetIdx()), atoms)
    if not text.endswith('imidamido') or text.startswith('('):
        return ''
    text = f'({label})-{text}'
    mol_cache_dict(mol, 'rendered_mapped_branch_bond_stereo')[(*ends[0], text, frozenset(atoms))] = label
    return text


_ALKYL_PARENT = re.compile(r"(?P<root>[a-z]+?)(?P<ene>(?:a?-[\d,]+-(?:di|tri|tetra)?(?:en|yn))*)(?:-1-)?yl")
_CARBON_ROOTS = {root: count for count, root in ROOTS.items()}


_OXOALKYL = {8: ('oxo', 'oyl'), 16: ('sulfanylidene', 'ethioyl'), 34: ('selanylidene', 'eselenoyl'),
             52: ('tellanylidene', 'etelluroyl')}


def acyl_from_oxoalkyl(mol, root, blocked, text):
    """P-65.1.7.2: 2-chloro-1-oxopropyl is cited as 2-chloropropanoyl, and
    2-chloro-1-sulfanylidenepropyl as 2-chloropropanethioyl.

    Only the spelling changes. The prefixes, their locants and the
    descriptors of the original branch stay as they were written.
    """
    if '(oxo)methyl' in text or text.startswith('oxo'):
        from .acyl_chain_prefixes import carbonyl_from_oxomethyl
        text = carbonyl_from_oxomethyl(mol, root, blocked, text)
    if not any(word in text for word, _ending in _OXOALKYL.values()) or text[0] in '[{':
        return text
    atom, host = mol.GetAtomWithIdx(root), mol.GetAtomWithIdx(blocked)
    if text == '1-oxo-methyl' and host.GetAtomicNum() == 7 and atom.GetTotalNumHs() == 1:
        return 'formyl'
    if (atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3
            or order(mol, root, blocked) != 1 or host.GetAtomicNum() == 6 and not host.IsInRing()):
        return text
    around = [n for n in atom.GetNeighbors() if n.GetIdx() != blocked]
    kinds = sorted((n.GetAtomicNum(), order(mol, root, n.GetIdx())) for n in around)
    if (len(kinds) != 2 or kinds[0] != (6, 1) or kinds[1][0] not in _OXOALKYL or kinds[1][1] != 2
            or any(n.GetAtomicNum() != 6 and (n.GetIsotope() or n.GetDegree() != 1) for n in around)):
        return text
    word, ending = _OXOALKYL[kinds[1][0]]
    stereo = re.match(r'\((?:\d+[RSEZrs],?)+\)-', text)
    head = stereo.group(0) if stereo else ''
    split = split_prefixes(text[len(head):])
    if split is None:
        return text
    rows, parent = split
    match = _ALKYL_PARENT.fullmatch(parent)
    count = _CARBON_ROOTS.get(match['root']) if match else None
    if (count is None or count < 2 or [p for loc, p in rows if loc == '1'] != [word]
            or any(not loc.isdigit() for loc, _ in rows)):
        return text
    rows.remove(('1', word))
    if count > 2:
        prefix = format_prefixes(rows, hierarchical_enclosures=True)
        ene = match['ene']
        parent = match['root'] + (ene or 'an') + ending
        return head + prefix + parent
    if match['ene'] or any(p.endswith('ylidene') and not re.search(r'(?:sulf|sel|tell)anylidene$', p)
                          for _, p in rows):
        return text
    prefix = format_prefixes([('', p) for _, p in rows], omit_locants=True,
                             hierarchical_enclosures=True, separate_unlocanted=True)
    return head.replace('2', '', 1) + prefix + ('acetyl' if ending == 'oyl' else 'ethan' + ending)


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
