"""Prefixes of acyclic cationic groups (P-73.6).

Every prefix adds 'yl' or 'ylidene' to the name of the cation: an N-substituted
group =N(+) is the ylidene of its aminium ion, as N-methylmethanaminiumylidene
is, and never a substituted azaniumylidene.
"""
from __future__ import annotations

import re
from contextvars import ContextVar

from .molecule_cache import mol_cache_dict


def aminiumylidene_prefix(mol, root, host):
    """P-73.6: methanaminiumylidene for the nitrogen atom ``root`` doubly bound to ``host``, or ''."""
    cache = mol_cache_dict(mol, 'aminiumylidene_prefixes')
    if (root, host) not in cache:
        cache[root, host] = _aminiumylidene(mol, root, host)
    return cache[root, host]


def _aminiumylidene(mol, root, host):
    from rdkit import Chem

    from .branch_rules import collect_subtree
    from .class_followups import _name

    atom, bond = mol.GetAtomWithIdx(root), mol.GetBondBetweenAtoms(root, host)
    if (atom.GetAtomicNum() != 7 or atom.GetFormalCharge() != 1 or atom.IsInRing() or atom.GetIsotope()
            or bond is None or bond.GetBondTypeAsDouble() != 2 or atom.GetDegree() < 2):
        return ''
    scope = set(collect_subtree(mol, root, host))
    if host in scope or any(
            n.GetAtomicNum() != 6 or n.GetFormalCharge() for n in atom.GetNeighbors()) or any(
            mol.GetAtomWithIdx(i).GetFormalCharge() and i != root or mol.GetAtomWithIdx(i).GetIsotope()
            or mol.GetAtomWithIdx(i).GetNumRadicalElectrons() or int(mol.GetAtomWithIdx(i).GetChiralTag())
            for i in scope):
        return ''
    copy = Chem.RWMol(mol)
    centre = copy.GetAtomWithIdx(root)
    centre.SetNumExplicitHs(4 - (atom.GetDegree() - 1))
    centre.SetNoImplicit(True)
    name = _name(copy, Chem, {a.GetIdx() for a in mol.GetAtoms()} - scope)
    return name + 'ylidene' if name.endswith(('aminium', 'anilinium')) and ' ' not in name else ''


_BARE_RING_ION = re.compile(r'(?:azol|purin)[a-z]*-[0-9]+-ium-[0-9]+-yl$')


def ring_ium_prefix(mol, root, host, prefix):
    """P-14.7.1 and P-73.1.1: the ring cation with its indicated hydrogen, 1H-imidazol-3-ium-4-yl, or ``prefix``."""
    if 'H-' in prefix or not _BARE_RING_ION.search(prefix):
        return prefix
    from rdkit import Chem

    from .centre_parents import Declined, Namer

    try:
        text = Namer(mol, Chem).prefix(root, host)
    except Declined:
        return prefix
    return text if re.search('H-', text) and 'λ' not in text and text.endswith('yl') else prefix


_LINKED_ACIDS = re.compile(r"4,4['′]-(?P<link>[(\[{].*[)\]}]|[a-z]+)dibenzoic acid")


def composite_linker(graph, Chem, near, far):
    """P-15.3.1.2: the name of a symmetrical link of several parts, as it stands between two benzoic acids, or ''.

    ``graph`` is the link with a free valence at ``near`` and ``far``. Its
    own groups are junior to the acids, so that they cannot change its name.
    """
    from .centre_operations import _engine_name
    from .modified_acid_names import _enclosed_end

    model = Chem.RWMol(graph)
    for atom in model.GetAtoms():
        if atom.GetNumRadicalElectrons():
            atom.SetNumRadicalElectrons(0)
    for site in (near, far):
        start = model.GetNumAtoms()
        model.InsertMol(Chem.MolFromSmiles('c1ccc(C(=O)O)cc1'))
        model.AddBond(site, start, Chem.BondType.SINGLE)
    model = model.GetMol()
    if Chem.SanitizeMol(model, catchErrors=True):
        return ''
    match = _LINKED_ACIDS.fullmatch(_engine_name(model) or '')
    if match is None:
        return ''
    link = match['link']
    if link[0] not in '([{':
        return link
    return link[1:-1] if _enclosed_end(link, 0) == len(link) else ''


_MODELS_UNDER_WAY = ContextVar('cationic_arm_models', default=frozenset())
_ARM_ON_BENZOATE = re.compile(r'4-(?P<arm>[(\[{].*[)\]}]|[a-z]+)benzoate')


def cationic_arm(namer, scope, start, parent):
    """P-65.1.7.4.1, P-66.1.1.4 and P-73.6: an acyl, acylamino or carbamoyl prefix with cationic groups, or ''.

    The anion of an acid is senior to every group of the arm, so the benzoate that carries it shows its prefix.
    """
    from rdkit import Chem

    from .centre_operations import _engine_name
    from .centre_parents import Declined, _configuration
    from .modified_acid_names import _enclosed_end

    if namer.order(start, parent) != 1 or start in namer.ring_atoms:
        return ''
    cache = mol_cache_dict(namer.mol, 'cationic_arms')
    if (start, parent) in cache:
        return cache[start, parent]
    cache[start, parent] = ''
    model = Chem.RWMol(namer.mol)
    Chem.Kekulize(model, clearAromaticFlags=True)
    model.ReplaceAtom(parent, Chem.Atom(6))
    for i in sorted(set(range(namer.mol.GetNumAtoms())) - scope - {parent}, reverse=True):
        model.RemoveAtom(i)
    index = {old: new for new, old in enumerate(sorted(scope | {parent}))}
    ring = model.GetNumAtoms()
    model.InsertMol(Chem.MolFromSmiles('C(=CC=C1C(=O)[O-])C=C1'))
    model.AddBond(index[parent], ring, Chem.BondType.SINGLE)
    model = Chem.RWMol(model)
    # The stand-in of the parent becomes a ring atom of the benzoate itself.
    model.RemoveBond(index[parent], ring)
    for bond in list(model.GetAtomWithIdx(ring).GetBonds()):
        other = bond.GetOtherAtomIdx(ring)
        model.AddBond(index[parent], other, bond.GetBondType())
    model.RemoveAtom(ring)
    model = model.GetMol()
    if Chem.SanitizeMol(model, catchErrors=True):
        return ''
    try:
        labels = _configuration(model, Chem)
    except Declined:
        return ''
    if labels != {frozenset(index[i] for i in unit): label for unit, label in namer.labels.items() if unit <= scope}:
        return ''
    # The model itself is not named through its own arm.
    text, under_way = Chem.MolToSmiles(model), _MODELS_UNDER_WAY.get()
    if text in under_way:
        raise Declined
    token = _MODELS_UNDER_WAY.set(under_way | {text})
    try:
        name = _engine_name(model) or ''
    finally:
        _MODELS_UNDER_WAY.reset(token)
    match = _ARM_ON_BENZOATE.fullmatch(name)
    if match is None or 'azonia' in match['arm']:
        return ''
    arm = match['arm']
    if arm[0] in '([{':
        arm = arm[1:-1] if _enclosed_end(arm, 0) == len(arm) else ''
    if re.search(r'yl[)\]}]*carbonyl', arm):
        from .ionic_acyl_arms import ionic_acyl_arm
        arm = ionic_acyl_arm(namer.mol, Chem, start, parent) or arm      # P-65.1.7.4: the ring takes -carbonyl
    cache[start, parent] = arm
    return arm
