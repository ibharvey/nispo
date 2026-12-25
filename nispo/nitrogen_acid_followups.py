"""Functional classes of imidic acids named from the esters of their parts (P-65.7, P-66.4).

Each rule cuts the molecule into acid residues, names every residue as its
methyl ester by the ordinary route and joins the acid words. A residue whose
name is not a plain ester declines the rule.
"""
from __future__ import annotations

import re

from .modified_acid_names import arm_text

_CLASS = {8: 'peroxyanhydride', 16: 'dithioperoxyanhydride', 34: 'diselenoperoxyanhydride'}


def _acid_word(mol, Chem, carbon, blocked):
    """'ethanimidic' for the acyl residue on ``carbon``, or ''."""
    from . import class_followups as c
    copy = Chem.RWMol(mol)
    oxygen = c._bond(copy, carbon, 8, Chem.BondType.SINGLE)
    c._bond(copy, oxygen, 6, Chem.BondType.SINGLE)
    keep = c._side(mol, carbon, blocked)
    name = c._name(copy, Chem, {a.GetIdx() for a in mol.GetAtoms()} - keep)
    match = re.fullmatch(r'methyl (\S+)ate', name)
    return match.group(1) + 'ic' if match else ''


def imidic_peroxyanhydride(mol, Chem, _n):
    """P-65.7.3: R-C(=NH)-S-S-C(=NH)-R' and the mixed peroxyanhydrides of imidic acids."""
    from . import class_followups as c
    rows = c._matches(mol, '[CX3;!R](=[O,S,N])[OX2,SX2,Se;!R][OX2,SX2,Se;!R][CX3;!R]=[O,S,N]')
    if len(rows) != 1 or not {7} & {mol.GetAtomWithIdx(rows[0][i]).GetAtomicNum() for i in (1, 5)}:
        return ''
    left, _x, first, second, right, _y = rows[0]
    word = _CLASS.get(mol.GetAtomWithIdx(first).GetAtomicNum())
    if mol.GetAtomWithIdx(second).GetAtomicNum() != mol.GetAtomWithIdx(first).GetAtomicNum() or word is None:
        return ''
    # Any other acid, ester or amide outside the two residues needs its own comparison.
    if len({m[0] for m in c._matches(mol, '[CX3](=[O,S,N])[O,S,Se,N,F,Cl,Br,I]')}) != 2 or c._matches(
            mol, '[S,P,Se,As,B,Si;!R]=,-[OX1,OX2H1,NX3]'):
        return ''
    acids = {_acid_word(mol, Chem, left, first), _acid_word(mol, Chem, right, second)}
    if '' in acids:
        return ''
    from .formatting import prefix_alphabetization_key
    return ' '.join([*sorted(acids, key=prefix_alphabetization_key), word])


def imidophosphenic(mol, Chem, _n):
    """P-62.3.1.2, P-68.3.2.3.1: X-P(=O)=N-R is a phosphanylidene prefix, or a phosphanone parent.

    The group is no salt: neither its oxygen nor its phosphorus atom is an ionic centre."""
    from . import class_followups as c
    from .amine_oxide_names import _run
    from .prefix_presentation import normalize_enclosing_marks
    rows = c._matches(mol, '[OX1;$([O]=[P+0]),$([O-]-[P+])]~[PX3;!R]=[NX2;!R]')
    if len(rows) != 1 or mol.GetRingInfo().NumRings() and c._matches(mol, 'C1CCC1'):
        return ''
    oxygen, phosphorus, nitrogen = rows[0]
    ligand = next(n for n in mol.GetAtomWithIdx(phosphorus).GetNeighbors()
                  if n.GetIdx() not in {oxygen, nitrogen})
    if c.order(mol, phosphorus, ligand.GetIdx()) != 1:
        return ''
    text = arm_text(mol, Chem, ligand.GetIdx(), phosphorus)
    ends = [n.GetIdx() for n in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if n.GetIdx() != phosphorus]
    if not text or ' ' in text or not ends:
        return ''
    copy = Chem.RWMol(mol)
    ring = [c._bond(copy, nitrogen, 6, Chem.BondType.DOUBLE)]
    for _k in range(3):
        ring.append(c._bond(copy, ring[-1], 6, Chem.BondType.SINGLE))
    copy.AddBond(ring[0], ring[-1], Chem.BondType.SINGLE)
    name = c._name(copy, Chem, c._side(mol, phosphorus, nitrogen))
    if re.search(r'(?:acid|ate|amide|hydrazide|nitrile|al|aldehyde)$', name):
        return c.exchange(name, {'cyclobutylidene': _run([text, 'oxo']) + '-λ5-phosphanylidene'})
    arm = arm_text(mol, Chem, ends[0], nitrogen)
    if not arm or ' ' in arm:
        return ''
    imino = _run([arm]) + 'imino'
    return normalize_enclosing_marks(_run([text, imino]) + '-λ5-phosphanone')


# Groups that an amine ranks below, cited as prefixes beside an amine oxide.
_SENIOR = ('[CX3;!R;$(*=[O,S,N]);!$(*(=[O,S,N])([#6])[#6])]', 'C#N', '[OX2H1]', '[SX2H1]', '[SX4;!R](=O)=O',
           '[PX4;!R]=O', '[NX3;!R;!$([N+]);!$(NC=[O,S,N]);!$(N[!#6;!#1])]')


def amine_oxide(mol, Chem, _n):
    """P-62.5: R-NH2, R2NH and R3N oxides are named on the amine; every other group is a prefix."""
    from . import class_followups as c
    rows = c._matches(mol, '[N;!R;X3,X4;$([N+][OX1-]),$([N;v5]=[OX1])]([OX1])[#6]')
    oxides = {row[0]: row[1] for row in rows}
    if len(oxides) != 1 or any(a.GetFormalCharge() and a.GetIdx() not in {*oxides, *oxides.values()}
                               for a in mol.GetAtoms()):
        return ''
    (nitrogen, oxygen), = oxides.items()
    atom = mol.GetAtomWithIdx(nitrogen)
    if any(n.GetIdx() != oxygen and (n.GetAtomicNum() != 6 or c.order(mol, nitrogen, n.GetIdx()) != 1
                                     or any(b.GetBondTypeAsDouble() == 2 and not b.GetIsAromatic()
                                            for b in n.GetBonds())) for n in atom.GetNeighbors()):
        return ''
    senior = [m[0] for smarts in _SENIOR for m in c._matches(mol, smarts) if m[0] != nitrogen]
    if atom.GetDegree() == 4 and not c._matches(mol, '[CX3](=O)[O,N,S]'):
        return ''                   # the tertiary amine route covers the junior groups
    distances = Chem.GetDistanceMatrix(mol)[nitrogen]
    cuts, gone = [], set()
    for root in sorted(set(senior), key=lambda i: distances[i]):
        if root in gone:
            continue
        host = min((n.GetIdx() for n in mol.GetAtomWithIdx(root).GetNeighbors()), key=lambda i: distances[i])
        if mol.GetAtomWithIdx(host).GetAtomicNum() != 6 or c.order(mol, host, root) != 1:
            return ''
        # The acyl carbon atom of an ester or amide on a chain belongs to the chain (P-65.6.3.2.3).
        kept = [] if mol.GetAtomWithIdx(host).IsInRing() or mol.GetAtomWithIdx(host).GetIsAromatic() else [
            m for m in c._matches(mol, '[CX3;!R](=[OX1])[$([OX2]([#6])[#6]),$([NX3])]') if m[0] == root]
        if kept:
            _carbon, oxo, link = kept[0]
            cuts += [(root, oxo, 'oxo'), (root, link, arm_text(mol, Chem, link, root))]
        else:
            cuts.append((host, root, arm_text(mol, Chem, root, host)))
        gone |= c._side(mol, root, host)
    copy = Chem.RWMol(mol)
    copy.RemoveBond(nitrogen, oxygen)
    c._turn(copy, nitrogen, 7)
    copy.GetAtomWithIdx(oxygen).SetFormalCharge(0)
    # The oxygen atom leaves as a separate atom, so that every index stays valid.
    name = _amine_with(copy, Chem, cuts, oxygen)
    if not re.search(r'(?:amine|aniline)$', name) or 'diamine' in name or 'imine' in name:
        return ''
    return name + ' N-oxide'


def _amine_with(copy, Chem, cuts, oxygen):
    from . import class_followups as c
    from .formatting import prefix_alphabetization_key
    # Markers in the order of their texts, so that ties are numbered alike.
    texts = sorted({text for _h, _r, text in cuts}, key=prefix_alphabetization_key)
    free = sorted(c._free_markers(copy), key=lambda row: row[1])
    if len(texts) > len(free) or any(not text or ' ' in text for text in texts):
        return ''
    words, removed, base = dict(zip(texts, free)), {oxygen}, copy.GetMol()
    for host, root, text in cuts:
        c._bond(copy, host, words[text][0], Chem.BondType.SINGLE)
        removed |= c._side(base, root, host)
    name = c._name(copy, Chem, removed)
    return c.exchange(name, {word: text for text, (_n, word) in words.items()}) if words and name else name


ROUTES = (
    (lambda n: n[7] and n[8], amine_oxide, 'P-62.5'),
    (lambda n: n[15] and n[7] and n[8], imidophosphenic, 'P-62.3.1.2/P-68.3.2.3.1'),
    (lambda n: n[7] and n[8] + n[16] + n[34] >= 2, imidic_peroxyanhydride, 'P-65.7.3'),
)
