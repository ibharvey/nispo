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
from contextvars import ContextVar
from dataclasses import dataclass

from .prefix_only_groups import azido_or_diazo_atom, nitro_charge

RULE_DELOCALIZED = 'P-76.1'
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


# The related structures being named now, and how often one of them asked for its own name.
_UNDER_WAY: ContextVar[frozenset[str]] = ContextVar('nispo_structures_under_way', default=frozenset())
_SELF_REFERENCES = [0]


def self_references():
    """A count that changes when a name was given up because it asked for itself."""
    return _SELF_REFERENCES[0]


def _engine_name(mol):
    """Name a related structure as a fresh molecule, free of the caller's
    cached properties, so it is named exactly as it would be on its own."""
    from rdkit import Chem
    from .api import _name_molecule
    under_way = None
    try:
        smiles = Chem.MolToSmiles(mol)
        if smiles in _UNDER_WAY.get():
            _SELF_REFERENCES[0] += 1
            return ''
        fresh = Chem.MolFromSmiles(smiles)
        if fresh is None or fresh.GetNumAtoms() != mol.GetNumAtoms():
            return ''
        under_way = _UNDER_WAY.set(_UNDER_WAY.get() | {smiles})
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
    finally:
        if under_way is not None:
            _UNDER_WAY.reset(under_way)


def _supported(mol):
    return (mol.GetNumAtoms() <= 96 and not mol.GetStereoGroups()
            and not any(a.GetAtomicNum() == 1 or a.GetIsotope() for a in mol.GetAtoms()))


def _configured(mol):
    return (any(int(a.GetChiralTag()) for a in mol.GetAtoms())
            or any(int(b.GetStereo()) for b in mol.GetBonds()))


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
        parent = _delocalized_parent(mol, name)
        if parent:
            return CentreName(parent + 'ylium', RULE_DELOCALIZED)
        amine = _aminoxylium(mol, centres[0], Chem) if mol.GetAtomWithIdx(centres[0]).GetAtomicNum() == 8 else ''
        return CentreName(amine or name + 'ium', RULE_YLIUM)
    count = _COUNT.get(len(centres))
    # Nitrogen centres already cited as bis(aminyl) or bis(carboxamidyl).
    match = re.fullmatch(r'(.*)' + _MULT.get(len(centres), '#') + r'\(((?:amin|(?:carbox)?amid)yl)\)', name)
    if match and all(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in centres):
        return CentreName(name[:-1] + 'ium)', RULE_YLIUM)
    match = re.fullmatch(r'(.*-)([\d,]+)-' + (count or '#') + r'yl', name)
    if not match or match.group(2).count(',') != len(centres) - 1:
        return None
    return CentreName(match.group(1) + match.group(2) + '-' + _MULT[len(centres)] + '(ylium)',
                      RULE_YLIUM)


def _delocalized_parent(mol, name):
    """P-76.1: no locants where the charge belongs to a whole fused ring system.

    That holds for a bare mancude hydrocarbon whose atoms share 4n + 2
    electrons. Position 1 is asked for, since the bare name is read that way.
    """
    match = re.fullmatch(r'1H-(.+en)-1-yl', name)
    count = mol.GetNumAtoms()
    if not match or count % 4 != 3 or mol.GetRingInfo().NumRings() < 2 or any(
            atom.GetAtomicNum() != 6 or not atom.IsInRing() or atom.GetIsotope()
            or not atom.GetFormalCharge() and atom.GetTotalDegree() != 3 for atom in mol.GetAtoms()):
        return None
    return match.group(1)


def _aminoxylium(mol, oxygen, Chem):
    """N-methylmethanaminoxylium: the oxylium suffix on the amine (P-73.2.3.3)."""
    nitrogen = next(iter(mol.GetAtomWithIdx(oxygen).GetNeighbors()), None)
    if (nitrogen is None or nitrogen.GetAtomicNum() != 7 or nitrogen.IsInRing()
            or _configured(mol)):
        return ''
    working = Chem.RWMol(mol)
    atom = working.GetAtomWithIdx(nitrogen.GetIdx())
    atom.SetNumExplicitHs(nitrogen.GetTotalNumHs() + 1)
    atom.SetNoImplicit(True)
    working.RemoveAtom(oxygen)
    amine = working.GetMol()
    try:
        Chem.SanitizeMol(amine)
    except (ValueError, RuntimeError):
        return ''
    name = _engine_name(amine)
    if not re.search(r'(?<!di)(?<!tri)(?<!tetr)amine$', name or '') or '(amine)' in name:
        return ''
    if sum(_n_class(amine, a.GetIdx(), Chem) == 'amine' for a in amine.GetAtoms()
           if a.GetAtomicNum() == 7 and not a.IsInRing()) != 1:
        return ''
    return name[:-1] + 'oxylium'


def _n_class(mol, idx, Chem):
    atom = mol.GetAtomWithIdx(idx)
    bonds = list(atom.GetBonds())
    if any(b.GetBondType() == Chem.BondType.DOUBLE for b in bonds):
        # Imines of lambda-5 phosphanes and arsanes are named alike.
        if len(bonds) == 1 and bonds[0].GetOtherAtom(atom).GetAtomicNum() in (6, 15, 33):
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
        # Bounded to acyclic hosts, as in the rule's own examples;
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
    if kind == 'imine':
        # Only the nitrogen centre would need the P locants to be cited.
        name = re.sub(r'^(?:P,P,P|As,As,As)-(?=[a-z]*-(?:λ|lambda)5-)', '', name)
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
    ('imidic acid', 'imidoyl'), ('oic acid', 'oyl'), ('acetic acid', 'acetyl'),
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
        if element != (15 if acid.startswith('phosph') else 16 if acid.startswith('sulf') else 6):
            return None  # the suffix names another acid group of the molecule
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
    # '(...)sulfanyl' is a thioether and 'disulfanyl' a chain of two sulfur atoms; only -SH itself loses a hydron.
    'thiol': ((r'(?<![a-z)\]}])((?:bis\(|tris\()?)sulfanyl(?!id|sulf)', r'\1sulfido'),),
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
    single = False
    # Each anion class must be wholly ionized, so that every suffix or prefix
    # of that class in the neutral name refers to an anionic group.
    for kind, members in classes.items():
        same = [a.GetIdx() for a in neutral.GetAtoms() if a.GetAtomicNum() in (8, 16)
                and a.GetTotalNumHs() == 1 and _anion_class(neutral, a, Chem) == kind]
        if kind == 'ol':
            # The word 'hydroxy' does not tell which hydroxy group lost its hydron.
            same += [a.GetIdx() for a in neutral.GetAtoms() if a.GetAtomicNum() == 8 and a.GetTotalNumHs() == 1
                     and a.GetDegree() == 1 and not a.GetNeighbors()[0].GetIsAromatic()
                     and a.GetNeighbors()[0].GetAtomicNum() in (6, 7) and _anion_class(neutral, a, Chem) is None]
        if sorted(same) != sorted(members):
            single = kind == 'carboxylic' and len(classes) == 1 and _ring_carboxylate(neutral, members, same)
            if not single:
                return None
    name = _engine_name(neutral)
    if single and not re.search(r'-\d+[a-z]?-carboxylic acid$|benzoic acid$', name):
        return None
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
        if re.search(r'(?:yl|[)\]}])diazenecarboxylate$', name):
            # Without locants the organyl group reads as that of an ester.
            name = f'2-{name[:-len("diazenecarboxylate")]}diazene-1-carboxylate'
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
            if kind == 'thiol' and len(classes[kind]) != (count or 1):
                return None                 # 'sulfanyl' of a side arm would lose the charge of that atom
            changed.add(kind)
            break
    if not changed:
        return None
    for kind in () if single else classes:
        for pattern, replacement in _PREFIX_ANION.get(kind, ()):
            name, n = re.subn(pattern, replacement, name)
            if n:
                changed.add(kind)
    if set(classes) - changed:
        return None
    return CentreName(name, 'P-72.2.2')


def _ring_carboxylate(mol, members, acids):
    """P-41 and P-72.2.2.2.1.1: whether one carboxylate on a ring is beside acids on chains only.

    The suffix of the neutral acid, whose parent is that ring, is then the anionic group.
    """
    def on_ring(oxygen):
        carbon = mol.GetAtomWithIdx(oxygen).GetNeighbors()[0]
        return any(n.IsInRing() for n in carbon.GetNeighbors())
    return len(members) == 1 and on_ring(members[0]) and not any(on_ring(i) for i in acids if i not in members)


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
    """A ring onium parent with an anionic suffix: the onium parent keeps the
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
    if sum(name.count(mark, 0, start) for mark in '([{') != sum(name.count(mark, 0, start) for mark in ')]}'):
        return None                 # the group belongs to a substituent of the cation, not to its ring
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
    """An ammonium-type substituent on an anion: the anion names the parent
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
    if mol.GetAtomWithIdx(0).HasProp('_source'):
        # P-92.1: iodine in the place of the cation must leave every descriptor as it was.
        from .senior_class_repairs import _same_labels
        probe.GetAtomWithIdx(probe.GetNumAtoms() - 1).SetIntProp('_source', -1)
        if any(mol.GetAtomWithIdx(i).GetChiralTag() for i in keep) or not _same_labels(mol, probe, Chem, {-1}):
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
    # Iminium and nitrilium prefixes (N-methylethaniminiumyl) are named here
    # too; OPSIN 2.9 cannot read them (see the README's list).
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


RULE_ONIUM_SUFFIX = 'P-73.1.1.2'

_MULTIPLIER = {1: '', 2: 'di', 3: 'tri', 4: 'tetra', 5: 'penta', 6: 'hexa',
               7: 'hepta', 8: 'octa', 9: 'nona'}
_ALKYL = {1: 'methyl', 2: 'ethyl', 3: 'propyl', 4: 'butyl'}


def _suffix_n_class(atom):
    """Classify an acyclic nitrogen bonded only to carbon (and hydrogen) as
    the nitrogen of an amine, an amide or a nitrile, or None."""
    if atom.GetAtomicNum() != 7 or atom.IsInRing() or atom.GetIsAromatic():
        return None
    heavy = list(atom.GetNeighbors())
    if not heavy or any(n.GetAtomicNum() != 6 or n.GetFormalCharge() for n in heavy):
        return None
    bonds = [b.GetBondTypeAsDouble() for b in atom.GetBonds()]
    if bonds == [3.0]:
        return 'nitrile'
    if any(b != 1.0 for b in bonds):
        return None
    acyl = [n for n in heavy
            if any(b.GetBondTypeAsDouble() == 2.0
                   and b.GetOtherAtom(n).GetDegree() == 1
                   and (b.GetOtherAtom(n).GetAtomicNum() == 8
                        or b.GetOtherAtom(n).GetAtomicNum() == 7 and not b.GetOtherAtom(n).GetFormalCharge()
                        and b.GetOtherAtom(n).GetTotalNumHs() == 1)
                   for b in n.GetBonds())]
    if acyl:
        return 'amide' if len(acyl) == 1 else None
    if any(n.GetIsAromatic() is False and any(b.GetBondTypeAsDouble() != 1.0
                                              for b in n.GetBonds())
           for n in heavy):
        # Enamine-like or imine-carbon neighbours are not plain amines.
        return None
    return 'amine'


def _removable_alkyl(mol, atom):
    """An unbranched acyclic alkyl group on ``atom`` that has an identical
    twin on the same atom: (first atom index, carbon count), or None."""
    from rdkit import Chem
    groups = []
    for n in atom.GetNeighbors():
        chain = [n]
        prev, cur = atom, n
        ok = True
        while True:
            if cur.GetAtomicNum() != 6 or cur.IsInRing() or cur.GetFormalCharge() \
                    or cur.GetIsAromatic() or cur.GetNumRadicalElectrons():
                ok = False
                break
            if any(b.GetBondTypeAsDouble() != 1.0 for b in cur.GetBonds()):
                ok = False
                break
            nxt = [x for x in cur.GetNeighbors() if x.GetIdx() != prev.GetIdx()]
            if not nxt:
                break
            if len(nxt) != 1:
                ok = False
                break
            prev, cur = cur, nxt[0]
            chain.append(cur)
        if ok and len(chain) in _ALKYL:
            groups.append((n.GetIdx(), len(chain), [c.GetIdx() for c in chain]))
    for i, (start, size, chain) in enumerate(groups):
        if any(size == other[1] for j, other in enumerate(groups) if j != i):
            return start, size, chain
    return None


def _alkyl_count(atom, size):
    """The number of unbranched alkyl groups with ``size`` carbon atoms on ``atom``."""
    count = 0
    for start in atom.GetNeighbors():
        length, previous, current = 0, atom, start
        while (current.GetAtomicNum() == 6 and not current.IsInRing() and current.GetDegree() < 3
               and all(b.GetBondTypeAsDouble() == 1 for b in current.GetBonds())):
            length += 1
            following = [n for n in current.GetNeighbors() if n.GetIdx() != previous.GetIdx()]
            if not following:
                count += length == size
                break
            previous, current = current, following[0]
    return count


def _ranks_without(mol, neutral, removed, Chem):
    """Symmetry classes of the atoms of ``mol`` that are left in ``neutral``."""
    left = [i for i in range(mol.GetNumAtoms()) if i not in set(removed)]
    return dict(zip(left, Chem.CanonicalRankAtoms(neutral, breakTies=False)))


def _kept_groups(mol, atom, size, sizes, rank, charged):
    """How many alkyl groups of ``size`` the neutral name leaves on ``atom``, or None when that is ambiguous."""
    def kept(other):
        return _alkyl_count(other, size) - (sizes.get(other.GetIdx()) == size)
    count = kept(atom)
    rivals = [a for a in charged if a.GetIdx() != atom.GetIdx() and sizes.get(a.GetIdx()) != size and kept(a) == count]
    return count if all(rank[a.GetIdx()] == rank[atom.GetIdx()] for a in rivals) else None


def _add_n_locants(name, alkyl, labels):
    """Add one more N-locant to the ``alkyl`` prefix of ``name`` for each label.

    ``labels`` holds, per quaternary centre, the count of these groups it keeps in
    ``name``, and ``None`` when another centre with as many cannot be told from it.
    """
    pattern = re.compile(r'(?:(?<=^)|(?<=[-(\[]))((?:N[\^\d′\']*,)*N[\^\d′\']*|'
                         r'(?:[\w\^′\']+,)*[\w\^′\']+)-(di|tri|tetra|penta|hexa|hepta|octa)?'
                         + alkyl + r'(?!idene|idyne|ene)')
    found = [m for m in pattern.finditer(name)
             if any(loc.startswith('N') for loc in m.group(1).split(','))]
    if len(found) != 1:
        return None
    match = found[0]
    locants = match.group(1).split(',')
    expected = _MULTIPLIER.get(len(locants))
    if expected is None or (match.group(2) or '') != expected:
        return None
    present = sorted({loc for loc in locants if loc.startswith('N')})
    if None in labels:
        return None
    chosen = []
    for kept in sorted(labels, reverse=True):
        label = next((loc for loc in present if loc not in chosen and locants.count(loc) == kept), None)
        if label is None:
            return None
        chosen.append(label)
    for label in chosen:
        last = max(i for i, loc in enumerate(locants) if loc == label)
        locants.insert(last + 1, label)
    mult = _MULTIPLIER.get(len(locants))
    if not mult:
        return None
    return name[:match.start()] + ','.join(locants) + '-' + mult + alkyl + name[match.end():]


def _onium_suffix_name(name, kinds):
    """Turn a neutral amine/amide/nitrile name into its cation name."""
    counts = {k: kinds.count(k) for k in set(kinds)}
    if set(counts) - {'amine', 'amide', 'nitrile'}:
        return None
    if name.endswith('aniline'):
        head, word, kind, count = name[:-1], 'ium', 'amine', 1
    else:
        match = re.search(r'(di|tri|tetra)?(carbox|carbo)?(amine|amide|nitrile)$', name)
        if not match:
            return None
        mult, stem, base = match.groups()
        kind = base
        if (stem == 'carbox') != (base == 'amide' and stem is not None) \
                or (stem == 'carbo' and base != 'nitrile'):
            return None
        count = {None: 1, 'di': 2, 'tri': 3, 'tetra': 4}[mult]
        word = (stem or '') + {'amine': 'aminium', 'amide': 'amidium',
                               'nitrile': 'nitrilium'}[base]
        if count > 1:
            word = _MULT[count] + '(' + word + ')'
        head = name[:match.start()]
    if counts.get(kind, 0) < count:
        return None
    prefixes = 0

    def _prefix(m):
        nonlocal prefixes
        n = {None: 1, 'di': 2, 'tri': 3}[m.group(1)]
        prefixes += n
        return (_MULT[n] + '(azaniumyl)') if n > 1 else 'azaniumyl'
    head = re.sub(r'(?<![a-z])(di|tri)?amino', _prefix, head)
    if re.search(r'(?<![a-z])(?:amino|carbamoyl|cyano|iminio|amido|anilino)', head):
        return None
    amine_left = counts.get('amine', 0) - (count if kind == 'amine' else 0)
    if prefixes != amine_left:
        return None
    if kind != 'amine' and counts.get(kind, 0) != count:
        return None
    if kind != 'amine' and set(counts) - {kind, 'amine'}:
        return None
    if kind == 'amine' and set(counts) - {'amine'}:
        return None
    return head + word


def _onium_suffix(mol, Chem):
    """P-73.1.1.2 aminium, anilinium, amidium and nitrilium suffixes: acyclic
    ammonium-type centres on carbon are named from the neutral amine, amide
    or nitrile (one hydrogen, or one duplicated alkyl group, taken off each
    centre) with the suffix changed to its cationic form (P-73.1.1.2)."""
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if not charged or any(a.GetFormalCharge() != 1 for a in charged):
        return None
    kinds, quaternary = [], []
    for atom in charged:
        if atom.GetAtomicNum() != 7 or atom.GetNumRadicalElectrons():
            return None
        kind = _suffix_n_class(atom)
        if kind is None:
            return None
        if atom.GetTotalNumHs() == 0:
            if kind == 'nitrile':
                return None
            quaternary.append(atom)
        kinds.append(kind)
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None
    for atom in mol.GetAtoms():
        if not atom.GetFormalCharge() and atom.GetAtomicNum() == 7 \
                and _suffix_n_class(atom) is not None:
            return None
    working = Chem.RWMol(mol)
    removed = []
    sizes = {}
    for atom in quaternary:
        found = _removable_alkyl(mol, atom)
        if found is None:
            return None
        start, size, chain = found
        sizes[atom.GetIdx()] = size
        removed.extend(chain)
    for atom in charged:
        a = working.GetAtomWithIdx(atom.GetIdx())
        a.SetFormalCharge(0)
        if atom.GetTotalNumHs():
            a.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
        else:
            a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
    for idx in sorted(removed, reverse=True):
        working.RemoveAtom(idx)
    neutral = working.GetMol()
    try:
        Chem.SanitizeMol(neutral)
    except Exception:
        return None
    name = _engine_name(neutral)
    if not name:
        return None
    name = re.sub(r'\^\((\d+)\)', r'^\1', name)
    if quaternary:
        rank = _ranks_without(mol, neutral, removed, Chem)
        for size in sorted(set(sizes.values())):
            labels = [_kept_groups(mol, atom, size, sizes, rank, charged) for atom in quaternary
                      if sizes[atom.GetIdx()] == size]
            name = _add_n_locants(name, _ALKYL[size], labels)
            if name is None:
                return None
    out = _onium_suffix_name(name, kinds)
    if out is None:
        return None
    return CentreName(out, RULE_ONIUM_SUFFIX)


def centre_operation_name(mol, Chem):
    """Return a :class:`CentreName` for a supported ion or radical."""
    if mol is None or len(Chem.GetMolFrags(mol)) != 1 or not _supported(mol):
        return None
    if _configured(mol):
        return _configured_ion(mol, Chem)
    return _unconfigured_name(mol, Chem)


def _unconfigured_name(mol, Chem):
    if any(a.GetFormalCharge() for a in mol.GetAtoms()):
        # The charges in nitro and azido prefixes are only spelling.
        ions = [a for a in mol.GetAtoms() if a.GetFormalCharge() and not nitro_charge(a) and not azido_or_diazo_atom(a)]
        if ions and any(a.GetFormalCharge() > 0 for a in mol.GetAtoms()) and all(
                a.GetFormalCharge() < 0 for a in ions):
            found = _anion(mol, Chem, ions) if len({_anion_class(mol, a, Chem) for a in ions}) == 1 else None
            if found:
                return found
        if all(a.GetFormalCharge() <= 0 for a in mol.GetAtoms()):
            found = _anion(mol, Chem)
        elif any(a.GetFormalCharge() < 0 for a in mol.GetAtoms()):
            found = _cumulative(mol, Chem) or _zwitterion(mol, Chem)
        else:
            found = _ylium(mol, Chem) or _onium_suffix(mol, Chem)
    else:
        found = _n_radical(mol, Chem) or _acyl_radical(mol, Chem)
    return found or _multiplied(mol, Chem) or _cumulative(mol, Chem)


def _configured_ion(mol, Chem):
    """P-91.3: the parent of the constitution, with its CIP descriptors."""
    if not any(a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()) or any(
            b.GetStereo() > Chem.BondStereo.STEREOTRANS for b in mol.GetBonds()):
        return None
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    plain = centre_operation_name(flat, Chem)
    if plain is None:
        return None
    cumulative = _cumulative(flat, Chem)
    if cumulative is None:
        found = _configured_zwitterion(mol, Chem, plain)
    else:
        found = _cumulative(mol, Chem) if cumulative.name == plain.name else None
    if found is not None:
        return found
    # The other operations name related neutral structures. Their result counts
    # when it is the name of the constitution with every descriptor added.
    from .configuration_census import cites_configuration
    from .configured_parent_choice import without_configuration
    from .ylidene_configuration import _bare_enclosures
    found = _unconfigured_name(mol, Chem)
    if (found is None or not cites_configuration(mol, Chem, found.name)
            or _bare_enclosures(without_configuration(found.name)) != _bare_enclosures(plain.name)):
        return None
    return found


_DESCRIPTORS = re.compile(r'\((?:\d+[a-z]?(?:\^\d+)?\'*[RSEZrs],?)+\)-?')


def _configured_zwitterion(mol, Chem, plain):
    """P-74.1 and P-91.3: a configured anion with one cationic prefix."""
    source = Chem.Mol(mol)
    for atom in source.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    found = _zwitterion(source, Chem)
    marks = str.maketrans('[]{}', '()()')
    if found is None or _DESCRIPTORS.sub('', found.name).translate(marks) != plain.name.translate(marks):
        return None
    return found


def _cumulative(mol, Chem):
    """P-70.3: several centres on one parent, or centres in prefixes."""
    from .centre_parents import RULE, centre_parent_name
    name = centre_parent_name(mol, Chem)
    return CentreName(name, RULE) if name else None
