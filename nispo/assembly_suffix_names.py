"""P-28.2/P-31.1.4: suffixes on an assembly of two identical ring systems.

The bare assembly fixes the locants of the bond between the rings; among its
equivalent numberings the principal groups get the lowest locants, unprimed
before primed, then all the prefixes together.
"""
from __future__ import annotations

import re

from .constants import MULT
from .formatting import format_prefixes
from .modified_acid_names import arm_text
from .naming_methods import MethodDecision

RULE = 'P-28.2.1/P-31.1.4.3/P-44'
_SUFFIXES = (
    ('[c][CX3](=O)[OX2H1]', 'carboxylic acid'), ('[c][SX4](=O)(=O)[OX2H1]', 'sulfonic acid'),
    ('[c][CX2]#[NX1]', 'carbonitrile'), ('[c][OX2H1]', 'ol'), ('[c][SX2H1]', 'thiol'), ('[c][NX3H2]', 'amine'),
)
_SENIOR_ELSEWHERE = '[C,S,P;!a](=[O,S,N])'


def _key(locant):
    match = re.match(r"(\d+)([a-z]?)('*)([a-z]?)", locant)
    return int(match[1]), match[2] or match[4], len(match[3])


def _bare(mol, Chem, atoms):
    copy = Chem.RWMol(mol)
    for i in atoms:
        copy.GetAtomWithIdx(i).SetIntProp('_source', i)
    for i in sorted(set(range(mol.GetNumAtoms())) - set(atoms), reverse=True):
        copy.RemoveAtom(i)
    bare = copy.GetMol()
    if Chem.SanitizeMol(bare, catchErrors=True):
        return None, ()
    sources = [a.GetIntProp('_source') for a in bare.GetAtoms()]
    for atom in bare.GetAtoms():
        atom.ClearProp('_source')
    return bare, sources


def assembly_suffix_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 70 or len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or a.GetNumRadicalElectrons() or int(a.GetChiralTag())
                   for a in mol.GetAtoms()) or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    joints = [b for b in mol.GetBonds() if not b.IsInRing() and b.GetBeginAtom().GetIsAromatic()
              and b.GetEndAtom().GetIsAromatic()]
    ringed = {a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()}
    if len(joints) != 1 or not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ringed):
        return None
    from .branch_rules import collect_subtree
    ends = joints[0].GetBeginAtomIdx(), joints[0].GetEndAtomIdx()
    halves = []
    for start, other in (ends, ends[::-1]):
        half, pending = {start}, [start]
        while pending:
            for bond in mol.GetAtomWithIdx(pending.pop()).GetBonds():
                for n in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()):
                    if bond.IsInRing() and n not in half:
                        half.add(n)
                        pending.append(n)
        halves.append(half)
    if halves[0] | halves[1] != ringed or len(halves[0]) != len(halves[1]):
        return None
    texts = []
    for half in halves:
        bare, _sources = _bare(mol, Chem, half)
        texts.append(Chem.MolToSmiles(bare) if bare is not None else None)
    if texts[0] is None or texts[0] != texts[1] or texts[0] == 'c1ccccc1':
        return None
    query, suffix = next(((mol.GetSubstructMatches(Chem.MolFromSmarts(q)), s) for q, s in _SUFFIXES
                          if mol.HasSubstructMatch(Chem.MolFromSmarts(q))), ((), ''))
    if not query:
        return None
    groups = {m[0]: set(m[1:]) for m in query}
    taken = set().union(*groups.values())
    if len(groups) != len(query) or any(
            set(m) - taken - ringed for m in mol.GetSubstructMatches(Chem.MolFromSmarts(_SENIOR_ELSEWHERE))):
        return None
    branches = []
    for i in sorted(ringed):
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in ringed or n.GetIdx() in groups.get(i, ()):
                continue
            text = arm_text(mol, Chem, n.GetIdx(), i)
            if not text or taken & set(collect_subtree(mol, n.GetIdx(), i)):
                return None
            branches.append((i, text))
    bare, sources = _bare(mol, Chem, ringed)
    if bare is None:
        return None
    from .api import _engine
    result, mapping = _engine().name_mapped_result(bare)[:2]
    mapping, parent = dict(mapping), result.name
    if len(mapping) != len(sources) or not re.fullmatch(r"\d+,\d+'-bi[a-z]+", parent):
        return None
    best = None
    for match in bare.GetSubstructMatches(bare, uniquify=False, maxMatches=64):
        locants = {sources[atom]: mapping[i] for i, atom in enumerate(match)}
        ends_of = sorted((locants[i] for i in groups), key=_key)
        rows = [(locants[i], text) for i, text in branches]
        key = ([_key(x) for x in ends_of], sorted(_key(x) for x, _t in rows), [_key(x) for x, _t in sorted(
            rows, key=lambda r: r[1])])
        if best is None or key < best[0]:
            best = key, ends_of, rows
    _order, cited, rows = best
    count = MULT[len(cited)] if len(cited) > 1 else ''
    prefixes = format_prefixes(rows, hierarchical_enclosures=True)
    name = f"{prefixes}[{parent}]-{','.join(cited)}-{count}{suffix}"
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'substitutive', frozenset(groups), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
