"""Suffix operations on closed-shell names for cations and N radicals (P-71.3, P-73.2).

Two bounded operations, each proven by naming a related neutral structure with
the full engine and then changing only the final operation term:

* P-73.2 "ylium" cations, formed by hydride loss: every charged atom is +1 and
  has one bond fewer than its standard neutral valence. The same graph with a
  radical centre in place of each cationic centre is named (``-yl``, ``-oxyl``,
  ``-aminyl``, ``-diyl``...) and ``ium`` is added to each ``yl`` ending.
* P-71.3.2 radicals on acyclic amine, amide and imine nitrogen: the hydrogen
  lost from the nitrogen is put back, the amine/amide/imine is named, and its
  suffix becomes aminyl, amidyl, iminyl (one hydrogen lost) or aminylidene,
  amidylidene (two lost). Several identical centres take bis(...) forms.

Anything else (mixed charges, radicals elsewhere, onium centres, rings at the
centre, names whose suffix doesn't match every centre) is declined.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

RULE_YLIUM = 'P-73.2.2/P-73.2.3'
RULE_N_RADICAL = 'P-71.3.2'

_NEUTRAL_VALENCE = {5: 3, 6: 4, 7: 3, 8: 2, 14: 4, 15: 3, 16: 2, 32: 4, 33: 3,
                    34: 2, 50: 4, 51: 3, 52: 2, 82: 4}
_MULT = {2: 'bis', 3: 'tris', 4: 'tetrakis'}
_COUNT = {2: 'di', 3: 'tri', 4: 'tetra'}


@dataclass(frozen=True)
class CentreName:
    name: str
    rule: str


def _engine_name(mol):
    """Name a related structure as a fresh molecule, free of the caller's
    cached properties, so it is named exactly as it would be on its own."""
    from rdkit import Chem
    from .api import _name_molecule
    try:
        fresh = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
        if fresh is None or fresh.GetNumAtoms() != mol.GetNumAtoms():
            return ''
        # The related structure is a separate naming task: it gets the same
        # final general-recovery step an outer call would give it.
        from .rule_engine import _GENERAL_DELIVERY_DEPTH
        token = _GENERAL_DELIVERY_DEPTH.set(0)
        try:
            return _name_molecule(fresh) or ''
        finally:
            _GENERAL_DELIVERY_DEPTH.reset(token)
    except Exception:
        return ''


def _plain(mol):
    if mol.GetNumAtoms() > 96 or mol.GetStereoGroups():
        return False
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1 or atom.GetIsotope() or int(atom.GetChiralTag()):
            return False
    return not any(int(b.GetStereo()) for b in mol.GetBonds())


def _ylium(mol, Chem):
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if not charged:
        return None
    centres = []
    for atom in charged:
        neutral = _NEUTRAL_VALENCE.get(atom.GetAtomicNum())
        if (atom.GetFormalCharge() != 1 or neutral is None
                or atom.GetTotalValence() != neutral - 1):
            return None
        centres.append(atom.GetIdx())
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()
           if a.GetIdx() not in centres):
        return None
    working = Chem.RWMol(mol)
    for idx in centres:
        atom = working.GetAtomWithIdx(idx)
        atom.SetFormalCharge(0)
        atom.SetNumRadicalElectrons(1)
        atom.SetNoImplicit(True)
    radical = working.GetMol()
    try:
        Chem.SanitizeMol(radical)
    except Exception:
        return None
    if any(radical.GetAtomWithIdx(i).GetNumRadicalElectrons() != 1 for i in centres):
        return None
    name = _engine_name(radical)
    if not name:
        return None
    if len(centres) == 1:
        if name == 'phenyl':
            # P-73.2.2.1: benzenylium; phenylium is not used.
            return CentreName('benzenylium', RULE_YLIUM)
        if not name.endswith('yl') or name.endswith('diyl') or name.endswith('triyl'):
            return None
        return CentreName(name + 'ium', RULE_YLIUM)
    count = _COUNT.get(len(centres))
    match = re.fullmatch(r'(.*-)([\d,]+)-' + (count or '#') + r'yl', name)
    if not match or match.group(2).count(',') != len(centres) - 1:
        return None
    return CentreName(match.group(1) + match.group(2) + '-' + _MULT[len(centres)] + '(ylium)',
                      RULE_YLIUM)


def _n_class(mol, idx, Chem):
    atom = mol.GetAtomWithIdx(idx)
    bonds = list(atom.GetBonds())
    if any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds):
        if len(bonds) == 1 and bonds[0].GetOtherAtom(atom).GetAtomicNum() == 6:
            return 'imine'
        return None
    if any(b.GetBondType() != Chem.BondType.SINGLE for b in bonds):
        return None
    if any(n.GetAtomicNum() != 6 for n in atom.GetNeighbors()):
        return None
    for neighbour in atom.GetNeighbors():
        for bond in neighbour.GetBonds():
            other = bond.GetOtherAtom(neighbour)
            if bond.GetBondType() == Chem.BondType.DOUBLE and other.GetAtomicNum() != 6:
                if other.GetAtomicNum() == 8 and len(list(atom.GetNeighbors())) == 1:
                    return 'amide'
                return None
    return 'amine'


def _n_radical(mol, Chem):
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    radicals = [a for a in mol.GetAtoms() if a.GetNumRadicalElectrons()]
    if not radicals or any(a.GetAtomicNum() != 7 or a.IsInRing() for a in radicals):
        return None
    lost = {a.GetNumRadicalElectrons() for a in radicals}
    if len(lost) != 1:
        return None
    lost = lost.pop()
    working = Chem.RWMol(mol)
    for atom in radicals:
        a = working.GetAtomWithIdx(atom.GetIdx())
        a.SetNumRadicalElectrons(0)
        a.SetNumExplicitHs(atom.GetTotalNumHs() + lost)
        a.SetNoImplicit(True)
    capped = working.GetMol()
    try:
        Chem.SanitizeMol(capped)
    except Exception:
        return None
    kinds = {_n_class(capped, a.GetIdx(), Chem) for a in radicals}
    if len(kinds) != 1 or None in kinds:
        return None
    kind = kinds.pop()
    if kind == 'imine' and lost != 1:
        return None
    if lost == 2 and any(n.IsInRing() for a in radicals for n in a.GetNeighbors()):
        # Bounded to the acyclic hosts the source shows (butan-2-aminylidene);
        # ring-attached nitrenes keep the azanylidene prefix construction.
        return None
    centres = {a.GetIdx() for a in radicals}
    # Every nitrogen that the closed-shell suffix could cite must be a centre,
    # so the suffix count proves which atoms the operation applies to.
    for atom in capped.GetAtoms():
        if (atom.GetAtomicNum() == 7 and atom.GetIdx() not in centres
                and not atom.IsInRing() and _n_class(capped, atom.GetIdx(), Chem) == kind):
            return None
    name = _engine_name(capped)
    if not name:
        return None
    ending = {'amine': 'amin', 'amide': 'amid', 'imine': 'imin'}[kind]
    term = ending + ('ylidene' if lost == 2 else 'yl')
    k = len(centres)
    if k == 1:
        match = re.fullmatch(r'(.*[a-z\-])(?<!di)(?<!tri)(?<!tetra)' + ending + 'e', name)
        if not match or match.group(1).endswith(('di', 'tri', 'tetra')):
            return None
        return CentreName(match.group(1) + term, RULE_N_RADICAL)
    count = _COUNT.get(k)
    if count is None:
        return None
    match = re.fullmatch(r'(.*?)' + count + r'((?:carbox)?)' + ending + 'e', name)
    if not match or '(' in match.group(1)[-1:]:
        return None
    return CentreName(match.group(1) + _MULT[k] + '(' + match.group(2) + term + ')',
                      RULE_N_RADICAL)


_ACID_TO_ACYL = (
    ('carbothioic O-acid', 'carbothioyl'), ('carboselenoic O-acid', 'carboselenoyl'),
    ('carboximidic acid', 'carboximidoyl'), ('carboxylic acid', 'carbonyl'),
    ('thioic O-acid', 'thioyl'), ('selenoic O-acid', 'selenoyl'),
    ('imidic acid', 'imidoyl'), ('oic acid', 'oyl'),
    ('phosphinic acid', 'phosphinoyl'), ('phosphonic acid', 'phosphonoyl'),
    ('sulfonic acid', 'sulfonyl'), ('sulfinic acid', 'sulfinyl'),
)


def _acid_centre(mol, idx, Chem):
    atom = mol.GetAtomWithIdx(idx)
    if atom.GetAtomicNum() not in (6, 15, 16) or atom.IsInRing():
        return False
    return any(b.GetBondType() == Chem.BondType.DOUBLE
               and b.GetOtherAtom(atom).GetAtomicNum() in (7, 8, 16, 34)
               for b in atom.GetBonds())


def _acyl_radical(mol, Chem):
    """P-71.3.3 / P-65.1.7: acyl radicals from the acid of the same name."""
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    radicals = [a for a in mol.GetAtoms() if a.GetNumRadicalElectrons()]
    if (not radicals or any(a.GetNumRadicalElectrons() != 1 or a.GetTotalNumHs()
                            or not _acid_centre(mol, a.GetIdx(), Chem) for a in radicals)):
        return None
    if len({a.GetAtomicNum() for a in radicals}) != 1:
        return None
    working = Chem.RWMol(mol)
    centres = [a.GetIdx() for a in radicals]
    for idx in centres:
        working.GetAtomWithIdx(idx).SetNumRadicalElectrons(0)
        oxygen = working.AddAtom(Chem.Atom(8))
        working.AddBond(idx, oxygen, Chem.BondType.SINGLE)
    capped = working.GetMol()
    try:
        Chem.SanitizeMol(capped)
    except Exception:
        return None
    element = radicals[0].GetAtomicNum()
    acids = [a.GetIdx() for a in capped.GetAtoms()
             if a.GetAtomicNum() == element and _acid_centre(capped, a.GetIdx(), Chem)
             and any(n.GetAtomicNum() == 8 and n.GetTotalNumHs() == 1 and n.GetDegree() == 1
                     for n in a.GetNeighbors())]
    if sorted(acids) != sorted(centres):
        return None
    name = _engine_name(capped)
    k = len(centres)
    for acid, acyl in _ACID_TO_ACYL:
        if not name.endswith(acid):
            continue
        stem = name[:-len(acid)]
        if k == 1:
            if stem.endswith(('di', 'tri', 'tetra')):
                return None
        else:
            count = _COUNT.get(k)
            if not count or not stem.endswith(count):
                return None
        return CentreName(stem + acyl, 'P-71.3.3/P-65.1.7')
    return None


_PREFIX_ANION = {
    'carboxylic': ((r'(?<![a-z])((?:di|tri|tetra|bis\(|tris\()?)carboxy(?!l)', r'\1carboxylato'),),
    'sulfonic': ((r'(?<![a-z])((?:di|tri|tetra|bis\(|tris\()?)hydroxysulfonyl', r'\1sulfonato'),
                 (r'(?<![a-z])((?:di|tri|tetra|bis\(|tris\()?)sulfo(?![nx])', r'\1sulfonato')),
    'ol': ((r'(?<![a-z])((?:di|tri|tetra|bis\(|tris\()?)hydroxy(?!l)', r'\1oxido'),),
    'thiol': ((r'(?<![a-z])((?:di|tri|tetra|bis\(|tris\()?)sulfanyl(?![a-z])', r'\1sulfido'),),
}


def _anion_class(mol, atom, Chem):
    """Class of the acid or hydroxy group whose O-H/S-H the anion lost."""
    if atom.GetAtomicNum() == 7:
        # P-72.2.2.2 amide anions: N-H loss from an amine (aminide).
        if (not atom.IsInRing() and atom.GetDegree() in (1, 2)
                and all(b.GetBondType() == Chem.BondType.SINGLE for b in atom.GetBonds())
                and any(n.GetAtomicNum() == 6 for n in atom.GetNeighbors())
                and not any(n.GetAtomicNum() == 6 and any(
                    b.GetBondType() == Chem.BondType.DOUBLE
                    and b.GetOtherAtom(n).GetAtomicNum() in (7, 8, 16)
                    for b in n.GetBonds()) for n in atom.GetNeighbors())):
            return 'amine'
        return None
    if atom.GetDegree() != 1 or atom.IsInRing():
        return None
    bond = atom.GetBonds()[0]
    if bond.GetBondType() != Chem.BondType.SINGLE:
        return None
    host = bond.GetOtherAtom(atom)
    doubles = [b.GetOtherAtom(host) for b in host.GetBonds()
               if b.GetBondType() == Chem.BondType.DOUBLE]
    if atom.GetAtomicNum() == 16:
        return 'thiol' if host.GetAtomicNum() == 6 and not doubles else None
    if atom.GetAtomicNum() != 8:
        return None
    if host.GetAtomicNum() == 6:
        if not doubles and not any(b.GetBondType() == Chem.BondType.TRIPLE for b in host.GetBonds()):
            if not host.GetIsAromatic() and any(
                    n.GetAtomicNum() not in (1, 6)
                    for n in host.GetNeighbors() if n.GetIdx() != atom.GetIdx()):
                return None
            # Alkoxides keep their alkoxy-derived names (propoxide, P-72.2.2.2).
            return 'ol' if host.GetIsAromatic() else None
        if (len(doubles) == 1 and doubles[0].GetAtomicNum() == 8 and not host.IsInRing()
                and sum(n.GetAtomicNum() == 8 for n in host.GetNeighbors()) == 2):
            return 'carboxylic'
        return None
    if (host.GetAtomicNum() == 16 and len(doubles) == 2
            and all(d.GetAtomicNum() == 8 for d in doubles) and host.GetDegree() == 4):
        return 'sulfonic'
    return None


_IDE_ELEMENTS = {6, 14, 15, 32, 33, 50, 82}
_CONTRACTED_YL = (('silyl', 'silan'), ('germyl', 'german'), ('stannyl', 'stannan'),
                  ('plumbyl', 'plumban'), ('methyl', 'methan'), ('phenyl', 'benzen'))


def _carbanion(mol, Chem, charged):
    """P-72.2.2.1: hydron loss from a parent hydride, named from the radical
    of the same graph with each yl ending changed to ide."""
    centres = []
    for atom in charged:
        neutral = _NEUTRAL_VALENCE.get(atom.GetAtomicNum())
        if (atom.GetAtomicNum() not in _IDE_ELEMENTS or atom.GetFormalCharge() != -1
                or atom.GetTotalValence() != neutral - 1):
            return None
        centres.append(atom.GetIdx())
    working = Chem.RWMol(mol)
    for idx in centres:
        atom = working.GetAtomWithIdx(idx)
        atom.SetFormalCharge(0)
        atom.SetNumRadicalElectrons(1)
        atom.SetNoImplicit(True)
    radical = working.GetMol()
    try:
        Chem.SanitizeMol(radical)
    except Exception:
        return None
    name = _engine_name(radical)
    if not name:
        return None
    if len(centres) == 1:
        for short, full in _CONTRACTED_YL:
            if name.endswith(short) and not name.endswith('-' + short):
                return CentreName(name[:-len(short)] + full + 'ide', 'P-72.2.2.1')
        if name.endswith('anyl'):
            return CentreName(name[:-2] + 'ide', 'P-72.2.2.1')
        if not re.search(r'-\d+[a-z]?(?:\(\d+H\))?-yl$', name):
            return None
        return CentreName(name[:-2] + 'ide', 'P-72.2.2.1')
    count = _COUNT.get(len(centres))
    match = re.fullmatch(r'(.*-)([\d,]+)-' + (count or '#') + r'yl', name)
    if not match or match.group(2).count(',') != len(centres) - 1:
        return None
    return CentreName(match.group(1) + match.group(2) + '-' + count + 'ide', 'P-72.2.2.1')


_CARBON_ACIDS = {'benzoic', 'acetic', 'formic', 'oxalic', 'phthalic', 'isophthalic',
                 'terephthalic', 'acrylic', 'methacrylic', 'cinnamic'}


def _anion(mol, Chem, charged=None):
    """P-72.2.2: anions from acids and hydroxy compounds by hydron loss.

    ``charged`` lists the anionic centres; cationic centres elsewhere (P-74
    zwitterions) are kept as they are and named by the engine.
    """
    if charged is None:
        charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if all(a.GetAtomicNum() in _IDE_ELEMENTS for a in charged):
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            return None
        return _carbanion(mol, Chem, charged)
    if any(a.GetFormalCharge() != -1 or a.GetNumRadicalElectrons()
           or (a.GetTotalNumHs() and a.GetAtomicNum() != 7) for a in charged):
        return None
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None
    classes = {}
    for atom in charged:
        kind = _anion_class(mol, atom, Chem)
        if kind is None:
            return None
        classes.setdefault(kind, []).append(atom.GetIdx())
    working = Chem.RWMol(mol)
    for atom in charged:
        a = working.GetAtomWithIdx(atom.GetIdx())
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
        a.SetNoImplicit(True)
    neutral = working.GetMol()
    try:
        Chem.SanitizeMol(neutral)
    except Exception:
        return None
    # Each anion class must be wholly ionized, so that every suffix or prefix
    # of that class in the neutral name refers to an anionic group.
    for kind, members in classes.items():
        same = [a.GetIdx() for a in neutral.GetAtoms() if a.GetAtomicNum() in (8, 16)
                and a.GetTotalNumHs() == 1 and _anion_class(neutral, a, Chem) == kind]
        if sorted(same) != sorted(members):
            return None
    name = _engine_name(neutral)
    if not name or ' ' in name.replace(' acid', ''):
        return None
    changed = set()
    match = re.fullmatch(r'(.*?)((?:di|tri|tetra)?)((?:carboxylic|sulfonic|[a-z]*oic|[a-z]+ic) acid)', name)
    if match:
        acid = match.group(3)
        if acid.startswith('sulfonic'):
            kind = 'sulfonic'
        elif ((acid.endswith(('carboxylic acid', 'oic acid'))
               and not re.search(r'(?:thi|selen|tellur|imid|hydrazon|hydrazid|nitr)oic acid$',
                                 acid))
              or acid.split()[0] in _CARBON_ACIDS):
            kind = 'carboxylic'
        else:
            return None
        if kind not in classes:
            return None
        name = match.group(1) + match.group(2) + match.group(3)[:-len('ic acid')] + 'ate'
        changed.add(kind)
    else:
        if 'amine' in classes and name.endswith('amine') and len(classes['amine']) == 1:
            name = name[:-len('amine')] + 'aminide'
            changed.add('amine')
        for kind, word in (('thiol', 'thiol'), ('ol', 'ol')):
            if changed:
                break
            if not name.endswith(word) or kind not in classes:
                continue
            stem = name[:-len(word)]
            if kind == 'ol' and stem.endswith('thi'):
                break
            if kind == 'ol' and stem.endswith('phen') and len(classes['ol']) == 1:
                name = stem + 'oxide'
            else:
                count = next((k for k, v in _COUNT.items() if stem.endswith(v)), None)
                if count:
                    name = stem[:-len(_COUNT[count])] + _MULT[count] + '(' + word + 'ate)'
                elif stem.endswith('-') or stem[-1:].isalpha():
                    name = stem + word + 'ate'
                else:
                    return None
            changed.add(kind)
            break
    if not changed:
        return None
    for kind in classes:
        for pattern, replacement in _PREFIX_ANION.get(kind, ()):
            name, n = re.subn(pattern, replacement, name)
            if n:
                changed.add(kind)
    if set(classes) - changed:
        return None
    return CentreName(name, 'P-72.2.2')


_UNIT_NAMES = {
    # P-71.4 / P-72.6 / P-73.6 multiplicative names: terminal operation units
    # (SMILES with the attachment as *) and the name cited after bis(...).
    '[O]*': 'oxyl', '[S]*': 'sulfanyl', '[Se]*': 'selanyl', '[Te]*': 'tellanyl',
    '[O]O*': 'peroxyl', '[CH2]*': 'methyl', '[SiH2]*': 'silyl',
    '[O+]*': 'oxylium', '[S+]*': 'sulfanylium', '[Se+]*': 'selanylium',
    '[Te+]*': 'tellanylium', '[S+]S*': 'disulfanylium', '[Se+][Se]*': 'diselanylium',
    'O=[S+](*)=O': 'dioxo-λ6-sulfanylium',
    '[CH2-]*': 'methanide', '[SiH2-]*': 'silanide', '[GeH2-]*': 'germanide',
    '[PH-]*': 'phosphanide', '[AsH-]*': 'arsanide', '[SbH-]*': 'stibanide',
    '[PH3+]*': 'phosphanium', '[AsH3+]*': 'arsanium', '[SbH3+]*': 'stibanium',
}


_UNIT_KEYS = None


def _unit(mol, centre, others, Chem):
    """Atoms of the terminal unit around ``centre`` and its cut bond."""
    from rdkit.Chem import rdmolops
    target = min(others, key=lambda o: len(rdmolops.GetShortestPath(mol, centre, o)))
    path = list(rdmolops.GetShortestPath(mol, centre, target))
    cut = 0
    if mol.GetAtomWithIdx(centre).GetAtomicNum() != 6:
        while (cut + 1 < len(path)
               and mol.GetAtomWithIdx(path[cut + 1]).GetAtomicNum() in (8, 16)
               and not mol.GetAtomWithIdx(path[cut + 1]).IsInRing()
               and mol.GetAtomWithIdx(path[cut + 1]).GetDegree() == 2):
            cut += 1
    inner, outer = path[cut], path[cut + 1]
    seen, stack = {inner}, [inner]
    while stack:
        atom = mol.GetAtomWithIdx(stack.pop())
        for n in atom.GetNeighbors():
            i = n.GetIdx()
            if i in seen or (atom.GetIdx() == inner and i == outer):
                continue
            seen.add(i)
            stack.append(i)
    if outer in seen:
        return None
    return frozenset(seen), inner, outer


def _multiplied(mol, Chem):
    centres = [a for a in mol.GetAtoms() if a.GetFormalCharge() or a.GetNumRadicalElectrons()]
    if len(centres) < 2 or len(centres) > 4:
        return None
    signature = {(a.GetAtomicNum(), a.GetFormalCharge(), a.GetNumRadicalElectrons(),
                  a.GetTotalNumHs()) for a in centres}
    if len(signature) != 1:
        return None
    ids = [a.GetIdx() for a in centres]
    units, attachments, unit_smiles = set(), [], set()
    for idx in ids:
        found = _unit(mol, idx, [o for o in ids if o != idx], Chem)
        if found is None:
            return None
        atoms, inner, outer = found
        if atoms & units:
            return None
        units |= atoms
        attachments.append(outer)
        piece = Chem.RWMol()
        index = {}
        for a in sorted(atoms):
            source = mol.GetAtomWithIdx(a)
            new = Chem.Atom(source.GetAtomicNum())
            new.SetFormalCharge(source.GetFormalCharge())
            new.SetNumRadicalElectrons(source.GetNumRadicalElectrons())
            new.SetNumExplicitHs(source.GetTotalNumHs())
            new.SetNoImplicit(True)
            index[a] = piece.AddAtom(new)
        dummy = piece.AddAtom(Chem.Atom(0))
        for bond in mol.GetBonds():
            b, e = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if b in index and e in index:
                piece.AddBond(index[b], index[e], bond.GetBondType())
        piece.AddBond(index[inner], dummy, Chem.BondType.SINGLE)
        try:
            unit_smiles.add(Chem.MolToSmiles(piece.GetMol()))
        except Exception:
            return None
    if len(unit_smiles) != 1:
        return None
    global _UNIT_KEYS
    if _UNIT_KEYS is None:
        _UNIT_KEYS = {}
        for key, value in _UNIT_NAMES.items():
            parsed = Chem.MolFromSmiles(key)
            if parsed is not None:
                _UNIT_KEYS[Chem.MolToSmiles(parsed)] = value
    unit_key = unit_smiles.pop()
    unit_name = _UNIT_KEYS.get(unit_key)
    if unit_name is None:
        # A substituted carbanion unit: name it with its attachment as H.
        capped = Chem.MolFromSmiles(unit_key.replace('*', '[H]'))
        if capped is None:
            return None
        capped = Chem.RemoveHs(capped)
        unit_name = _engine_name(capped)
        if not unit_name.endswith('methanide') or unit_name == 'methanide':
            return None
    if unit_name in ('methyl', 'methanide') and any(
            not mol.GetAtomWithIdx(a).IsInRing() for a in attachments):
        # Centres on an acyclic carbon linker belong to the chain parent.
        return None
    # The linker, as a radical at each attachment, names the multiplying prefix.
    keep = [a for a in range(mol.GetNumAtoms()) if a not in units]
    linker = Chem.RWMol()
    index = {}
    for a in keep:
        source = mol.GetAtomWithIdx(a)
        new = Chem.Atom(source.GetAtomicNum())
        new.SetFormalCharge(source.GetFormalCharge())
        new.SetIsAromatic(source.GetIsAromatic())
        new.SetNumExplicitHs(source.GetTotalNumHs())
        new.SetNoImplicit(True)
        new.SetNumRadicalElectrons(attachments.count(a))
        index[a] = linker.AddAtom(new)
    for bond in mol.GetBonds():
        b, e = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if b in index and e in index:
            linker.AddBond(index[b], index[e], bond.GetBondType())
    linker_mol = linker.GetMol()
    try:
        Chem.SanitizeMol(linker_mol)
    except Exception:
        return None
    if any(a.GetFormalCharge() for a in linker_mol.GetAtoms()):
        return None
    prefix = _engine_name(linker_mol)
    match = re.fullmatch(r'benzene-(\d,\d)-diyl', prefix)
    if match:
        prefix = match.group(1) + '-phenylene'
    match = re.fullmatch(r'(cyclo[a-z]+)ylidene', prefix)
    if match and len(set(attachments)) == 1:
        prefix = match.group(1) + 'ane-1,1-diyl'
    if not re.search(r'(?:-[\d,]+-(?:di|tri|tetra)yl|phenylene|dicarbonyl)$', prefix):
        return None
    k = len(ids)
    multiplier = (_COUNT[k] + unit_name) if unit_name == 'methyl' else (_MULT[k] + '(' + unit_name + ')')
    return CentreName('(' + prefix + ')' + multiplier, 'P-71.4/P-72.6/P-73.6')


_RING_ANION_PREFIX = (
    ('sulfonic', r'(?:hydroxysulfonyl|sulfo)', 'sulfonate'),
    ('carboxylic', r'carboxy', 'carboxylate'),
    ('ol', r'hydroxy', 'olate'),
    ('thiol', r'sulfanyl', 'thiolate'),
)


def _protonated(mol, Chem, atoms):
    working = Chem.RWMol(mol)
    for atom in atoms:
        a = working.GetAtomWithIdx(atom.GetIdx())
        a.SetFormalCharge(0)
        a.SetNumExplicitHs(atom.GetTotalNumHs() + 1)
        a.SetNoImplicit(True)
    out = working.GetMol()
    try:
        Chem.SanitizeMol(out)
    except Exception:
        return None
    return out


def _cation_in_parent(mol, Chem, anion):
    """1,1-dimethylpiperidin-1-ium-4-sulfonate: the onium parent keeps the
    cationic centre and the anionic group becomes its suffix."""
    kind = _anion_class(mol, anion, Chem)
    pattern = next(((p, suffix) for k, p, suffix in _RING_ANION_PREFIX if k == kind), None)
    if pattern is None:
        return None
    neutral = _protonated(mol, Chem, [anion])
    if neutral is None:
        return None
    name = _engine_name(neutral)
    if not name or not re.search(r'-\d+-ium$', name):
        return None
    prefix, suffix = pattern
    found = list(re.finditer(r'(?:^|(?<=-)|(?<=\())(\d+)-\(?' + prefix + r'\)?(?=-|[a-z(]|$)', name))
    if len(found) != 1:
        return None
    match = found[0]
    start, end = match.start(), match.end()
    if name[start - 1:start] == '(':
        return None
    before, after = name[:start], name[end:]
    if after.startswith('-'):
        after = after[1:]
    elif before.endswith('-'):
        before = before[:-1]
    rest = before + after
    if not rest or rest.startswith('-'):
        return None
    return CentreName(rest + '-' + match.group(1) + '-' + suffix, 'P-74.1')


def _onium_substituent(mol, Chem, cation, attachment):
    """Name of the cationic substituent at ``cation`` bonded to ``attachment``."""
    keep = set()
    stack = [cation.GetIdx()]
    while stack:
        idx = stack.pop()
        if idx in keep:
            continue
        keep.add(idx)
        for n in mol.GetAtomWithIdx(idx).GetNeighbors():
            if n.GetIdx() != attachment and n.GetIdx() not in keep:
                stack.append(n.GetIdx())
    if attachment in keep:
        return None, None
    piece = Chem.RWMol(mol)
    centre = piece.GetAtomWithIdx(cation.GetIdx())
    centre.SetNumExplicitHs(cation.GetTotalNumHs() + 1)
    centre.SetNoImplicit(True)
    for idx in sorted((a for a in range(mol.GetNumAtoms()) if a not in keep), reverse=True):
        piece.RemoveAtom(idx)
    piece = piece.GetMol()
    try:
        Chem.SanitizeMol(piece)
    except Exception:
        return None, None
    name = _engine_name(piece)
    if not name or not name.endswith('ium'):
        return None, None
    if cation.IsInRing():
        if not re.search(r'-(\d+)-ium$', name):
            return None, None
        return name + '-' + re.search(r'-(\d+)-ium$', name).group(1) + '-yl', keep
    return name + 'yl', keep


def _cation_as_prefix(mol, Chem, negative, cation):
    """3-(N,N-dimethylethanaminiumyl)propanoate: the anion names the parent
    and the cationic group is cited as an -iumyl prefix (P-74.1, P-74.2)."""
    if any(a.GetAtomicNum() == 53 for a in mol.GetAtoms()):
        return None
    links = [n for n in cation.GetNeighbors()]
    best = None
    for link in links:
        name, keep = _onium_substituent(mol, Chem, cation, link.GetIdx())
        if name is None or any(a.GetIdx() in keep for a in negative):
            continue
        rest = [a for a in range(mol.GetNumAtoms()) if a not in keep]
        if best is None or len(rest) > len(best[2]):
            best = (name, link.GetIdx(), rest, keep)
    if best is None:
        return None
    name, link, rest, keep = best
    if re.search(r'aminiumyl$', name):
        # The 2013 aminiumyl prefix (N,N-dimethylethanaminiumyl) is not read by
        # OPSIN 2.9; it waits on a decision about OPSIN-unreadable names.
        return None
    working = Chem.RWMol(mol)
    iodine = working.AddAtom(Chem.Atom(53))
    working.AddBond(link, iodine, Chem.BondType.SINGLE)
    for idx in sorted(keep, reverse=True):
        working.RemoveAtom(idx)
    probe = working.GetMol()
    try:
        Chem.SanitizeMol(probe)
    except Exception:
        return None
    probe = Chem.MolFromSmiles(Chem.MolToSmiles(probe))
    if probe is None:
        return None
    if any(a.GetFormalCharge() > 0 for a in probe.GetAtoms()):
        return None
    found = _anion(probe, Chem)
    if found is not None:
        text = found.name
    elif negative[0].GetAtomicNum() == 6:
        text = _engine_name(probe)
        if not text.endswith('ide'):
            return None
    else:
        return None
    if text.count('iodo') != 1:
        return None
    if re.search(r'(?:di|tri|tetra)iodo', text):
        return None
    return CentreName(text.replace('iodo', '(' + name + ')'), 'P-74.1')


def _zwitterion(mol, Chem):
    """P-74: zwitterions with one cationic and one anionic centre."""
    negative = [a for a in mol.GetAtoms() if a.GetFormalCharge() < 0]
    positive = [a for a in mol.GetAtoms() if a.GetFormalCharge() > 0]
    if len(positive) != 1 or positive[0].GetFormalCharge() != 1 or len(negative) != 1:
        return None
    if negative[0].GetFormalCharge() != -1:
        return None
    cation = positive[0]
    if cation.GetAtomicNum() not in (7, 8, 15, 16, 33, 34, 51, 52):
        return None
    if cation.GetNumRadicalElectrons() or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None
    if cation.GetTotalNumHs():
        return None
    # A charge pair on one double/triple bond (N-oxide drawn N+=O-) is not handled here.
    if any(n.GetFormalCharge() < 0 and mol.GetBondBetweenAtoms(cation.GetIdx(), n.GetIdx())
           .GetBondType() != Chem.BondType.SINGLE for n in cation.GetNeighbors()):
        return None
    # Iminium and nitrilium prefixes (N-methylethaniminiumyl) are not read by OPSIN 2.9.
    if any(b.GetBondType() != Chem.BondType.SINGLE and not b.GetIsAromatic()
           for b in cation.GetBonds()):
        return None
    if negative[0].GetIdx() in [n.GetIdx() for n in cation.GetNeighbors()] and \
            negative[0].GetAtomicNum() != 6:
        return None
    found = None
    if cation.IsInRing() and negative[0].GetAtomicNum() != 6:
        found = _cation_in_parent(mol, Chem, negative[0])
    if found is None and not (cation.IsInRing() and negative[0].IsInRing()
                              and Chem.GetSymmSSSR(mol) and any(
                                  cation.GetIdx() in r and negative[0].GetIdx() in r
                                  for r in mol.GetRingInfo().AtomRings())):
        found = _cation_as_prefix(mol, Chem, negative, cation)
    return found


def centre_operation_name(mol, Chem):
    """Return a :class:`CentreName` for a supported ion or radical."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or not _plain(mol):
        return None
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        if all(a.GetFormalCharge() <= 0 for a in mol.GetAtoms()):
            found = _anion(mol, Chem)
        elif any(a.GetFormalCharge() < 0 for a in mol.GetAtoms()):
            found = _zwitterion(mol, Chem)
        else:
            found = _ylium(mol, Chem)
    else:
        found = _n_radical(mol, Chem) or _acyl_radical(mol, Chem)
    return found or _multiplied(mol, Chem)
