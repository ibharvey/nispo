"""Cumulative-suffix names for ions, zwitterions and radicals (P-7).

One parent hydride carries the senior centres and every other centre on the
same skeleton, cited as cumulative suffixes in the order ium, ylium, ide,
uide, yl (P-70.3). Centres elsewhere become prefixes: ylo (P-71.5), oxido,
carboxylato, phosphanidyl (P-72.6), azaniumyl, pyridin-1-ium-1-yl (P-73.6).

The skeleton is a ring system, an unbranched carbon chain, an unbranched
chain of one heteroatom, or a mononuclear hydride. A nitrogen centre on a
carbon skeleton may be its amine suffix (aminyl, aminide, aminium), and
anionic acid, hydroxy and sulfanyl groups may be suffixes of a skeleton that
already carries a cationic centre (P-74.1.2).

Every heavy atom must be owned exactly once, either by the parent or by a
named prefix; anything not covered by these rules is declined.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from .formatting import _simple_locant_yl_prefix, elides_terminal_e, prefix_alphabetization_key

RULE = 'P-70.3/P-71.5/P-72.6/P-73.6'
MAX_ATOMS = 60

_VALENCE = {5: 3, 6: 4, 7: 3, 8: 2, 9: 1, 13: 3, 14: 4, 15: 3, 16: 2, 17: 1,
            31: 3, 32: 4, 33: 3, 34: 2, 35: 1, 49: 3, 50: 4, 51: 3, 52: 2,
            53: 1, 81: 3, 82: 4, 83: 3}
_HYDRIDE = {5: 'borane', 6: 'methane', 7: 'azane', 8: 'oxidane', 9: 'fluorane',
            13: 'alumane', 14: 'silane', 15: 'phosphane', 16: 'sulfane',
            17: 'chlorane', 31: 'gallane', 32: 'germane', 33: 'arsane',
            34: 'selane', 35: 'bromane', 49: 'indigane', 50: 'stannane',
            51: 'stibane', 52: 'tellane', 53: 'iodane', 81: 'thallane',
            82: 'plumbane', 83: 'bismuthane'}
# P-71.7(c), P-72.7(d), P-73.7(c): seniority of the atom carrying the centre.
_ATOM_RANK = {z: i for i, z in enumerate(
    (7, 15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81, 8, 16, 34, 52,
     9, 17, 35, 53, 6))}
# Hantzsch-Widman and replacement term order (P-22.2.2, P-15.4.1.2).
_A_TERMS = {53: 'ioda', 8: 'oxa', 16: 'thia', 34: 'selena', 52: 'tellura', 7: 'aza',
            15: 'phospha', 33: 'arsa', 51: 'stiba', 83: 'bisma', 14: 'sila',
            32: 'germa', 50: 'stanna', 82: 'plumba', 5: 'bora', 13: 'aluma', 31: 'galla', 49: 'inda',
            81: 'thalla'}
_COUNT = {2: 'di', 3: 'tri', 4: 'tetra', 5: 'penta', 6: 'hexa', 7: 'hepta',
          8: 'octa', 9: 'nona', 10: 'deca'}
_BIS = {2: 'bis', 3: 'tris', 4: 'tetrakis'}
_YL = {1: 'yl', 2: 'ylidene', 3: 'ylidyne'}
_CONTRACTING = {6, 14, 32, 50, 82}


# P-72.2.2.2.2: anions of peroxols, by the bound and the terminal chalcogen.
_PEROXOLATES = {
    (8, 8): 'peroxolate', (16, 16): 'dithioperoxolate', (34, 34): 'diselenoperoxolate',
    (52, 52): 'ditelluroperoxolate', (8, 16): 'OS-thioperoxolate', (16, 8): 'SO-thioperoxolate',
    (8, 34): 'OSe-selenoperoxolate', (34, 8): 'SeO-selenoperoxolate',
    (8, 52): 'OTe-telluroperoxolate', (52, 8): 'TeO-telluroperoxolate',
    (16, 34): 'SSe-selenothioperoxolate', (34, 16): 'SeS-selenothioperoxolate'}
# P-72.7(e): order of the anionic suffixes, that of the acids and hydroxy
# compounds they come from (P-41).
_ATE = {'oate': 0, 'carboxylate': 0, 'sulfonate': 1, 'phosphonate': 2,
        'olate': 3, 'thiolate': 4, 'carboximidate': 0, 'imidate': 0,
        **{word: 3 for word in _PEROXOLATES.values()}}


class Declined(Exception):
    """The structure is outside the rules implemented here."""


@dataclass(frozen=True)
class Centre:
    """Operations on one atom: how many of each cumulative suffix."""
    idx: int
    ium: int = 0
    ylium: int = 0
    ide: int = 0
    uide: int = 0
    yl: int = 0
    lam: int = 0        # nonstandard bonding number of the parent hydride

    @property
    def kind(self):
        """The class deciding parent seniority: radical, anion, cation."""
        return ('radical' if self.yl else
                'anion' if self.ide or self.uide else 'cation')


@dataclass
class Skeleton:
    """A parent hydride with one permitted numbering."""
    kind: str                       # 'ring', 'chain', 'mono'
    name: str                       # without the operations, final e kept
    locants: dict                   # atom -> locant string
    ring_system: object = None
    indicated: tuple = ()           # indicated hydrogen locants
    added: str = ''                 # added hydrogen locant
    added_to: int = -1
    hydro: tuple = ()               # hydro prefix locants
    unsaturated: tuple = ()         # ene/yne locants
    contraction: str = ''           # stem taking yl/ylium/ide without a locant
    seniority: tuple = ()
    numbered: bool = True
    acid: str = ''                  # name of a mononuclear acid anion parent
    mancude: bool = False           # a ring that takes hydro prefixes instead of ene
    beside: tuple = ()              # added hydrogen locants for a suffix
    hydrogen_rank: tuple = (False, 0)


@dataclass
class Suffix:
    """A characteristic-group suffix carried by the skeleton."""
    kind: str                       # aminium, aminide, carboxylate, ...
    atoms: frozenset
    site: int
    centre: int
    bis: bool = False
    nitrogen: bool = False


@dataclass
class Candidate:
    skeleton: Skeleton
    atoms: frozenset
    suffixes: tuple = ()

    @property
    def owned(self):
        """Atoms cited by the parent and its characteristic-group suffixes."""
        return self.atoms.union(*(s.atoms for s in self.suffixes))


def _loc_key(text):
    match = re.match(r'(N?)\^?(\d*)([a-z]*)', str(text))
    return (0 if match.group(1) else 1, int(match.group(2) or 0), match.group(3), str(text))


def _loc_list(values):
    return tuple(sorted(values, key=_loc_key))


def _set_key(values):
    return tuple(_loc_key(v) for v in _loc_list(values))


# ---------------------------------------------------------------- centres


def classify(mol):
    """Centres of the molecule, or Declined for an unsupported state."""
    neutral = _neutral_charge_groups(mol)
    centres = {}
    for atom in mol.GetAtoms():
        idx, charge = atom.GetIdx(), atom.GetFormalCharge()
        radicals = atom.GetNumRadicalElectrons()
        if idx in neutral or not charge and not radicals:
            continue
        number = atom.GetAtomicNum()
        standard = _VALENCE.get(number)
        if standard is None or atom.GetDegree() == 0 and (number, charge, radicals) != (8, 0, 1):
            raise Declined
        bonds = atom.GetTotalValence()
        if charge == 0:
            total = bonds + radicals
            if radicals > 3 or total < standard or (total - standard) % 2:
                raise Declined
            centres[idx] = Centre(idx, yl=radicals, lam=total if total != standard else 0)
            continue
        if charge == 1:
            if bonds == standard - 1 and radicals in (0, 2):
                centres[idx] = Centre(idx, ylium=1)
                continue
            if radicals > 1:
                raise Declined
            if number in (5, 6, 14, 32, 50, 82):
                if bonds + radicals != standard - 1:
                    raise Declined
                centres[idx] = Centre(idx, ylium=1, yl=radicals)
                continue
            total = bonds + radicals - 1
            if total < standard or (total - standard) % 2:
                raise Declined
            centres[idx] = Centre(idx, ium=1, yl=radicals,
                                  lam=total if total != standard else 0)
            continue
        if charge == 2:
            if bonds != standard - 2:
                raise Declined
            centres[idx] = Centre(idx, ylium=2)
            continue
        if charge == -2:
            if radicals or bonds != standard - 2:
                raise Declined
            centres[idx] = Centre(idx, ide=2)
            continue
        if charge != -1:
            raise Declined
        total = bonds + radicals
        if total == standard - 1:
            centres[idx] = Centre(idx, ide=1, yl=radicals)
            continue
        multiple = any(b.GetBondTypeAsDouble() > 1 for b in atom.GetBonds())
        if total > standard and (total - 1 - standard) % 2 == 0:
            if radicals and number in (16, 34, 52) and not multiple and atom.IsInRing() and total == standard + 1:
                # Only the lambda hydride has a hydrogen atom to lose on this atom.
                centres[idx] = Centre(idx, ide=1, yl=radicals, lam=total + 1)
                continue
            if radicals and (multiple or number in (16, 34, 52)):
                raise Declined
            if multiple:
                # An oxo group on the centre needs the bonds of the lambda
                # hydride, which then loses one hydron (P-72.2.2.1).
                if number not in (16, 34, 52) or total != standard + 1:
                    raise Declined
                centres[idx] = Centre(idx, ide=1, lam=total + 1)
                continue
            # P-72.8: adding hydride to the lower bonding number is preferred;
            # a ring atom needing lambda either way loses a hydron instead.
            hydride = total - 1
            if atom.IsInRing() and hydride != standard:
                centres[idx] = Centre(idx, ide=1, lam=total + 1)
            else:
                centres[idx] = Centre(idx, uide=1, yl=radicals,
                                      lam=hydride if hydride != standard else 0)
            continue
        raise Declined
    return centres


def _neutral_charge_groups(mol):
    """Atoms of nitro, azido and isocyano groups, neutral prefixes. Diazo and
    diazonium groups have names of their own (P-61.4, P-73.2.2.3)."""
    out = set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 7 or atom.GetFormalCharge() != 1:
            continue
        negative = [n for n in atom.GetNeighbors() if n.GetFormalCharge() == -1
                    and n.GetDegree() == 1 and not n.GetNumRadicalElectrons()]
        if len(negative) != 1 or atom.GetTotalValence() != 4 or atom.GetNumRadicalElectrons():
            continue
        orders = {n.GetIdx(): mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble()
                  for n in atom.GetNeighbors()}
        if negative[0].GetAtomicNum() == 8 and any(
                n.GetAtomicNum() == 8 and orders[n.GetIdx()] == 2 and not n.GetFormalCharge()
                for n in atom.GetNeighbors()):
            out |= {atom.GetIdx()} | {n.GetIdx() for n in atom.GetNeighbors()
                                      if n.GetAtomicNum() == 8 and n.GetDegree() == 1}
        elif negative[0].GetAtomicNum() == 6 and orders[negative[0].GetIdx()] == 3:
            out |= {atom.GetIdx(), negative[0].GetIdx()}
        elif (negative[0].GetAtomicNum() == 7 and atom.GetDegree() == 2
              and sorted(orders.values()) == [2.0, 2.0]):
            if not all(n.GetAtomicNum() == 7 for n in atom.GetNeighbors()):
                raise Declined
            out |= {atom.GetIdx()} | set(orders)
    return out


def _configuration(mol, Chem):
    """{atoms of the unit: descriptor}, assigned on the whole graph."""
    from .stereochemistry import assigned_atom_stereochemistry, assigned_bond_stereochemistry
    tagged = [a.GetIdx() for a in mol.GetAtoms() if int(a.GetChiralTag())]
    double = [b for b in mol.GetBonds() if int(b.GetStereo()) > 1]
    if not tagged and not double:
        return {}
    labels = {frozenset((i,)): label for i, label in assigned_atom_stereochemistry(
        mol, Chem, include_pseudo=True)}
    labels.update((frozenset((a, b)), label)
                  for a, b, label in assigned_bond_stereochemistry(mol, Chem))
    if len(labels) != len(tagged) + len(double):
        raise Declined
    return labels


# ---------------------------------------------------------------- the engine


class Namer:
    def __init__(self, mol, Chem, exchanged=(), labels=None):
        self.mol, self.Chem = mol, Chem
        # CIP descriptors of the whole ion: single atoms, and double bonds.
        self.labels = _configuration(mol, Chem) if labels is None else labels
        self.kek = Chem.Mol(mol)
        Chem.Kekulize(self.kek, clearAromaticFlags=True)
        self.neighbours = {a.GetIdx(): tuple(n.GetIdx() for n in a.GetNeighbors())
                           for a in mol.GetAtoms()}
        self.ring_atoms = {i for r in mol.GetRingInfo().AtomRings() for i in r}
        from .mapped_ring_parents import ring_systems
        self.systems = ring_systems(mol)
        self.depth = 0
        self.ammonium = {}            # _ammonium_prefix of each part
        self.centres = classify(mol)
        self._ring_lambda_cations()
        self._check_groups()
        # Neutral atoms with a non-standard bonding number.
        self.raised = {a.GetIdx(): a.GetTotalValence() for a in mol.GetAtoms()
                       if a.GetIdx() not in self.centres and not a.GetFormalCharge()
                       and a.GetTotalValence() > _VALENCE.get(a.GetAtomicNum(), 99)}
        self.alternatives = self._charge_isomers(exchanged)

    def _charge_isomers(self, exchanged):
        """Azolium rings with the charge drawn on the other nitrogen atom.

        Both drawings are one structure, so the numbering rules choose
        between them. With hydrogen on both nitrogen atoms the drawn form is
        kept, as for other ring tautomers. Returns (ring atoms, namer) pairs."""
        out = []
        Chem = self.Chem
        for ring in self.mol.GetRingInfo().AtomRings():
            key = frozenset(ring)
            if len(ring) != 5 or key in exchanged or len(exchanged) > 2:
                continue
            atoms = [self.mol.GetAtomWithIdx(i) for i in ring]
            if not all(a.GetIsAromatic() for a in atoms):
                continue
            charged = [a for a in atoms if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1
                       and a.GetIdx() in self.centres and not a.GetNumRadicalElectrons()]
            if len(charged) != 1:
                continue
            for other in atoms:
                if (other.GetAtomicNum() != 7 or other.GetFormalCharge()
                        or other.GetNumRadicalElectrons()
                        or other.GetDegree() + other.GetTotalNumHs() != 3
                        or other.GetTotalNumHs() and charged[0].GetTotalNumHs()):
                    continue
                copy = Chem.RWMol(self.kek)
                old, new = copy.GetAtomWithIdx(charged[0].GetIdx()), copy.GetAtomWithIdx(other.GetIdx())
                if not self._move_double_bond(copy, ring, old, new):
                    continue
                mol = copy.GetMol()
                try:
                    Chem.SanitizeMol(mol)
                    out.append((key, Namer(mol, Chem, (*exchanged, key), self.labels)))
                except (Declined, ValueError, RuntimeError):
                    continue
        return out

    def _move_double_bond(self, copy, ring, old, new):
        """Shift the alternating path from the charged to the other atom."""
        from rdkit.Chem import BondType
        size = len(ring)
        a, b = ring.index(old.GetIdx()), ring.index(new.GetIdx())
        for step in (1, -1):
            path = [ring[a]]
            i = a
            while i != b:
                i = (i + step) % size
                path.append(ring[i])
            if len(path) % 2 == 0:
                continue
            bonds = [copy.GetBondBetweenAtoms(x, y) for x, y in zip(path, path[1:])]
            wanted = [BondType.DOUBLE if k % 2 == 0 else BondType.SINGLE for k in range(len(bonds))]
            if [bond.GetBondType() for bond in bonds] != wanted:
                continue
            for bond in bonds:
                bond.SetBondType(BondType.SINGLE if bond.GetBondType() == BondType.DOUBLE
                                 else BondType.DOUBLE)
            old.SetFormalCharge(0)
            new.SetFormalCharge(1)
            return True
        return False

    def _ring_lambda_cations(self):
        """P-73.3, P-73.4: a ring heteroatom holding more ring bonds than its
        standard bonding number has no hydrogen to add to. The parent takes
        the lambda state two units higher and loses a hydride ion."""
        for i, centre in list(self.centres.items()):
            number = self.z(i)
            standard = _VALENCE.get(number, 0)
            if (not centre.ium or centre.yl or centre.lam or i not in self.ring_atoms
                    or number not in (7, 8, 15, 16, 17, 33, 34, 35, 51, 52, 53, 83)):
                continue
            around = [n for n in self.neighbours[i] if n in self.ring_atoms
                      and self.kek.GetBondBetweenAtoms(i, n).IsInRing()]
            bonds = sum(self.order(i, n) for n in around)
            if bonds != standard + 1 or standard == 3 and len(around) < 3:
                continue
            if standard == 2 and len(around) != 2:
                continue        # a bridgehead sulfur takes the ium suffix
            self.centres[i] = Centre(i, ylium=1, lam=standard + 2)

    def _check_groups(self):
        """Leave centres that belong to acid, amide, imine and amidine names
        to the routes naming those classes, and neutral hydrides of a
        non-standard bonding number, whose lambda is not cited here."""
        for atom in self.mol.GetAtoms():
            i = atom.GetIdx()
            if (i not in self.centres and atom.GetTotalNumHs() and not atom.GetFormalCharge()
                    and atom.GetTotalValence() > _VALENCE.get(atom.GetAtomicNum(), 99)
                    and all(self.order(i, n) == 1 or self.z(n) not in (7, 8, 16, 34, 52)
                            for n in self.neighbours[i])):
                raise Declined
        for i, c in self.centres.items():
            if i in self.ring_atoms:
                continue
            number, around = self.z(i), self.neighbours[i]
            multiple = [n for n in around if self.order(i, n) > 1]
            # P-75.4: an ionic ligand of the radical carbon is a prefix, as in ethoxy(oxido)(phenyl)methyl.
            if number == 6 and self._acyl_carbon(i) and (
                    c.yl and not any(n in self.centres and self.centres[n].ide and len(self.neighbours[n]) == 1
                                     for n in around) or c.ylium and len(self.centres) == 1):
                raise Declined
            if number in (15, 16, 33, 34, 51, 52) and multiple and not c.ide and any(
                    self.z(n) != 6 for n in multiple):
                raise Declined
            if number == 7 and c.ide and len(around) == 1 and all(
                    n in self.centres and self.centres[n].yl for n in around):
                continue                        # azanidylidene on the radical carbon atom
            if number == 7:
                if any(self._acyl_carbon(n) for n in around) and multiple:
                    raise Declined
                for n in multiple:
                    if self.z(n) != 6:
                        continue
                    if not c.ium:
                        raise Declined      # iminide, iminylium, iminyl
                    if n not in self.ring_atoms and any(
                            self.z(m) == 7 for m in self.neighbours[n] if m != i):
                        raise Declined

    # -- graph helpers

    def z(self, idx):
        return self.mol.GetAtomWithIdx(idx).GetAtomicNum()

    def hydrogens(self, idx):
        return self.mol.GetAtomWithIdx(idx).GetTotalNumHs()

    def order(self, a, b):
        return int(self.kek.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble())

    def side(self, root, blocked):
        """Atoms reached from ``root`` without crossing to ``blocked``."""
        seen, stack = {root}, [root]
        while stack:
            atom = stack.pop()
            for n in self.neighbours[atom]:
                if atom == root and n == blocked or n in seen:
                    continue
                if n == blocked:
                    raise Declined
                seen.add(n)
                stack.append(n)
        return frozenset(seen)

    # -- complete names

    def name(self):
        scope = frozenset(range(self.mol.GetNumAtoms()))
        kinds = {c.kind for c in self.centres.values()}
        if self.labels:
            return self._configured_name(scope, kinds)
        principal = ('radical' if 'radical' in kinds else
                     'anion' if 'anion' in kinds else 'cation')
        if principal != 'radical':
            self._decline_functional_class_dipoles()
        if principal == 'cation' and any(
                c.ium and self.z(c.idx) == 7 and any(
                    self.z(n) == 7 and any(self._acyl_carbon(m) for m in self.neighbours[n])
                    for n in self.neighbours[c.idx]) for c in self.centres.values()):
            return self._hydrazidium()
        if len(self.centres) == 1:
            i, centre = next(iter(self.centres.items()))
            if centre.ium and centre.yl and self.z(i) == 7 and any(
                    self.order(i, n) == 3 for n in self.neighbours[i]):
                return self._nitriliumyl(scope, i)
            self._leave_single_centre(i, centre)
        best, group = None, []
        for candidate in self.candidates(scope):
            key = self.seniority(candidate, principal)
            if key is None:
                continue
            if best is None or key < best:
                best, group = key, [candidate]
            elif key == best:
                group.append(candidate)
        if not group:
            raise Declined
        cores = {c.owned for c in group}
        separate = [c for c in cores if not any(c & other for other in cores if other != c)]
        if len(cores) > 1 and separate and not self._unlike_hydrides(group, cores):
            try:
                return self._multiplicative(group, cores)
            except Declined:
                if principal != 'cation' or any(c.suffixes for c in group) and len(self.centres) != len(cores):
                    raise       # P-73.6: otherwise the other cation is a prefix of the one with most prefixes
        # Low locants, then the largest number of prefixes.
        rows = [self.render(c, None) for c in group]
        for ring, other in self.alternatives:
            if ring <= group[0].atoms:
                rows += other._rows(scope, None, frozenset(group[0].atoms), len(group[0].suffixes))
        return min(rows)[1]

    def _configured_name(self, scope, kinds):
        """The name of one parent with its CIP descriptors."""
        if 'radical' in kinds and len(self.centres) > 1:
            raise Declined
        principal = 'radical' if 'radical' in kinds else 'anion' if 'anion' in kinds else 'cation'
        self._decline_functional_class_dipoles()
        rows = []
        for candidate in self.candidates(scope):
            key = self.seniority(candidate, principal)
            if key is not None:
                rows.append((key, candidate))
        if not rows:
            raise Declined
        best = min(key for key, _ in rows)
        group = [c for key, c in rows if key == best]
        cores = {c.owned for c in group}
        if len(cores) > 1 and principal != 'cation' and any(
                not any(c & other for other in cores if other != c) for c in cores):
            raise Declined      # a multiplied parent needs one descriptor set per unit
        rows = [self.render(c, None) for c in group]
        for ring, other in self.alternatives:
            if ring <= group[0].atoms:
                rows += other._rows(scope, None, frozenset(group[0].atoms), len(group[0].suffixes))
        return min(rows)[1]

    def _descriptors(self, atoms, locants, blocked):
        """[(locant, descriptor)] of the configured units of one parent; a
        double bond to a substituent belongs to the parent atom."""
        found = []
        for unit, label in self.labels.items():
            inside = [i for i in unit if i in atoms]
            if not inside or len(unit) == 2 and blocked in unit:
                continue
            if any(i not in locants for i in inside):
                raise Declined
            found.append((min((locants[i] for i in inside), key=_loc_key), label))
        return sorted(found, key=lambda pair: _loc_key(pair[0]))

    def _configured(self, scope):
        return any(unit <= scope for unit in self.labels)

    def _hydrazidium(self):
        """P-73.1.2.1: a cation centred on the terminal nitrogen atom of an
        unsubstituted hydrazide, with every other substituent on it."""
        from .centre_operations import _engine_name
        if len(self.centres) != 1:
            raise Declined
        (i, centre), = self.centres.items()
        near = [n for n in self.neighbours[i] if self.z(n) == 7]
        if centre.ium != 1 or centre.yl or centre.lam or i in self.ring_atoms or len(near) != 1:
            raise Declined
        if any(self.order(i, n) != 1 for n in self.neighbours[i]) or near[0] in self.ring_atoms:
            raise Declined
        keep = self.side(near[0], i)
        if self.hydrogens(near[0]) != 1 or any(self.z(k) not in (6, 7, 8) for k in keep):
            raise Declined
        fragment, index = self._fragment(keep, near[0], None)
        graph = self.Chem.RWMol(fragment)
        host = graph.GetAtomWithIdx(index[near[0]])
        host.SetNumRadicalElectrons(0)
        amine = self.Chem.Atom(7)
        amine.SetNumExplicitHs(2)
        amine.SetNoImplicit(True)
        graph.AddBond(index[near[0]], graph.AddAtom(amine), self.Chem.BondType.SINGLE)
        parent = graph.GetMol()
        self.Chem.SanitizeMol(parent)
        text = _engine_name(parent)
        if not re.fullmatch('[a-z]+hydrazide', text) or re.search(r'yl|oxy|amino|oxo', text):
            raise Declined
        prefixes = [("N'", self.prefix(n, i)) for n in self.neighbours[i] if n != near[0]]
        return cite(prefixes, True) + text[:-1] + "-N'-ium"

    def _rows(self, scope, root, atoms, suffixes):
        """Renderings of the same parent for another drawing of its charge."""
        rows = [self.render(c, root) for c in self.candidates(scope, root)
                if c.atoms == atoms and len(c.suffixes) == suffixes]
        for ring, other in self.alternatives:
            if ring <= atoms:
                rows += other._rows(scope, root, atoms, suffixes)
        return rows

    def _leave_single_centre(self, idx, centre):
        """Contracted oxyl names and ester carbanions of one centre keep their
        own routes."""
        number, around = self.z(idx), self.neighbours[idx]
        if number == 8 and around and not centre.ium and len(around) == 1:
            host = around[0]
            simple = self._neutral_prefix(self.side(host, idx), host, idx)
            if not centre.ide and self.z(host) != 8 and _is_simple(simple):
                raise Declined
        if number == 6 and centre.ide and centre.yl and any(
                self._acyl_carbon(n) and any(self.z(m) == 8 and self.order(n, m) == 1
                                             for m in self.neighbours[n]) for n in around):
            raise Declined

    def _nitriliumyl(self, scope, idx):
        from .centre_operations import _engine_name
        fragment, index = self._fragment(scope, idx, None)
        atom = fragment.GetAtomWithIdx(index[idx])
        atom.SetNumRadicalElectrons(0)
        atom.SetNumExplicitHs(1)
        text = _engine_name(fragment)
        if not text.endswith('nitrilium'):
            raise Declined
        return text + 'yl'

    def _decline_functional_class_dipoles(self):
        """N-oxides, nitrones, nitrile oxides and phosphane oxides drawn with
        separated charges take functional class or lambda names (P-74.2)."""
        for centre in self.centres.values():
            if not centre.ium:
                continue
            for n in self.neighbours[centre.idx]:
                other = self.centres.get(n)
                if other is not None and other.ide and len(self.neighbours[n]) == 1 \
                        and self.z(n) in (8, 16, 34, 52):
                    raise Declined
                if (other is not None and other.ide
                        and self.z(centre.idx) in (15, 16, 33, 34, 51, 52)
                        and self.z(n) in (7, 8, 16, 34)):
                    raise Declined

    def _multiplicative(self, group, cores):
        """P-15.3, P-71.4, P-72.5.1.1, P-73.5.1.1: two identical parents joined
        by a symmetrical central group."""
        assembly = self._ring_assembly(group, cores)
        if assembly:
            return assembly
        if len(cores) != 2 or any(self.z(i) != 6 for c in cores for i in c
                                  if len(c) > 1 and i not in self.ring_atoms) \
                and not group[0].suffixes:
            raise Declined
        ranks = list(self.Chem.CanonicalRankAtoms(self.mol, breakTies=False))
        left, right = sorted(cores, key=sorted)
        units = []
        for core, other in ((left, right), (right, left)):
            links = [(i, n) for i in core for n in self.neighbours[i] if n not in core
                     and other & self.side(n, i)]
            if len(links) != 1:
                raise Declined
            units.append(links[0])
        (a, near), (b, far) = units
        if ranks[a] != ranks[b] or ranks[near] != ranks[far]:
            raise Declined
        linker = self.side(near, a) & self.side(far, b)
        candidates = [c for c in group if c.owned == left]
        if near == b or near not in linker or far not in linker or left & linker:
            raise Declined
        text = self._linker_name(linker, near, far, self.order(a, near))
        rows = [self.render(c, None, (a, near)) for c in candidates]
        key, unit, where = min(rows)
        numbered = candidates[0].skeleton.numbered
        if "'" in unit or self.labels and '(' in unit:
            raise Declined
        if not numbered:
            linker_text = text if re.fullmatch('[a-z]+(?<!iumdiyl)', text) else f'({text})'
            return linker_text + ('di' + unit if unit == 'methyl' else f'bis({unit})')
        simple = re.fullmatch(r'[a-z]+(?:-\d+-[a-z]+)*', unit)
        if unit.endswith('ate') and re.fullmatch('[a-z]+', unit):
            multiplied = 'di' + unit
        else:
            multiplied = ('di(' if simple else 'bis(') + unit + ')'
        linker_text = text if re.fullmatch('[a-z]+(?<!iumdiyl)', text) else f'({text})'
        return f"{where},{where}'-{linker_text}{multiplied}"

    def _unlike_hydrides(self, group, cores):
        """Mononuclear parents that differ in what they carry: one is chosen by
        its prefixes (P-45.2.1, P-45.5), since no multiplied parent fits."""
        if any(len(core) != 1 for core in cores) or any(c.suffixes for c in group):
            return False
        ranks = list(self.Chem.CanonicalRankAtoms(self.mol, breakTies=False))
        return len({ranks[i] for core in cores for i in core}) == len(cores)

    def _ring_assembly(self, group, cores):
        """P-73.5.1.3: two identical rings joined by a single bond, each with
        one centre: [4,4'-bipyridine]-1,1'-diium with doubled prefixes."""
        if len(cores) != 2 or any(c.suffixes for c in group):
            return ''
        left, right = sorted(cores, key=sorted)
        joints = [(a, b) for a in left for b in self.neighbours[a] if b in right]
        if len(joints) != 1:
            return ''
        a, b = joints[0]
        ranks = list(self.Chem.CanonicalRankAtoms(self.mol, breakTies=False))
        if self.order(a, b) != 1 or ranks[a] != ranks[b]:
            raise Declined
        inside = [self.centres[i] for i in left if i in self.centres]
        rows = []
        for candidate in group:
            skeleton = candidate.skeleton
            if candidate.atoms != left:
                continue
            if (len(inside) != 1 or skeleton.indicated or skeleton.added or skeleton.hydro
                    or skeleton.contraction or not re.fullmatch('[a-z]+', skeleton.name)):
                raise Declined
            centre = inside[0]
            word = next((w for w in ('ium', 'ylium', 'ide', 'yl') if getattr(centre, w) == 1), '')
            if not word or centre.uide or centre.ium and centre.yl:
                raise Declined
            locants = skeleton.locants
            prefixes = []
            for i in sorted(left):
                for n in self.neighbours[i]:
                    if n not in left and (i, n) != (a, b):
                        prefixes.append((locants[i], self.prefix(n, i)))
            both = prefixes + [(where + "'", name) for where, name in prefixes]
            here, link = locants[centre.idx], locants[a]
            suffix = 'bis(ylium)' if word == 'ylium' else 'di' + word
            name = skeleton.name if suffix[0] in 'bd' else skeleton.name[:-1]
            text = (f"{cite(both, True)}[{link},{link}'-bi{name}]"
                    f"-{here},{here}'-{suffix}")
            rows.append(((_loc_key(link), _loc_key(here), _set_key(w for w, _ in prefixes)), text))
        if not rows:
            raise Declined
        text = min(rows)[1]
        return text if text[0] != '[' else text[1:].replace(']', '', 1)

    def _linker_name(self, linker, near, far, order):
        from .centre_operations import _engine_name
        Chem = self.Chem
        inside = [i for i in linker if i in self.centres]
        if len(linker) == 1 or near == far:
            if near != far or order != 1:
                raise Declined
            centre = self.centres.get(near)
            simple = {8: 'oxy', 16: 'sulfanediyl', 34: 'selanediyl'}.get(self.z(near))
            if not inside and simple and len(linker) == 1 and near not in self.ring_atoms:
                return simple
            if inside and (inside != [near] or centre is None or not centre.ium or centre.yl):
                raise Declined
            if not inside or self.z(near) not in (7, 15, 16, 34):
                raise Declined
            if near in self.ring_atoms:
                raise Declined
            prefixes = [('', self.prefix(n, near)) for n in self.neighbours[near] if n in linker]
            return cite(prefixes, False) + _HYDRIDE[self.z(near)][:-1] + 'iumdiyl'
        if inside:
            raise Declined
        fragment, index = self._fragment(linker, near, None)
        graph = Chem.RWMol(fragment)
        for i in (near, far):
            graph.GetAtomWithIdx(index[i]).SetNumRadicalElectrons(order)
        out = graph.GetMol()
        try:
            Chem.SanitizeMol(out)
        except (ValueError, RuntimeError):
            raise Declined from None
        text = _engine_name(out)
        if text == 'disulfane-1,2-diyl':
            return 'disulfanediyl'
        match = re.fullmatch(r'benzene-(\d,\d)-diyl', text)
        if match:
            return match.group(1) + '-phenylene'
        if not re.search(r'(?:-\d+,\d+-diyl(?:idene)?|dicarbonyl|[a-z]anedioyl)$', text) \
                or _REPLACEMENT.search(text):
            from .cationic_prefixes import composite_linker
            text = composite_linker(graph, Chem, index[near], index[far]) if order == 1 else ''
            if not text:
                raise Declined
        return text

    # -- parent candidates

    def candidates(self, scope, root=None):
        yield from self.ring_candidates(scope, root)
        yield from self.chain_candidates(scope, root)
        yield from self.hetero_candidates(scope, root)

    def with_suffixes(self, skeleton, atoms, scope, root):
        """The bare skeleton, and the skeleton with each suffix class."""
        yield Candidate(skeleton, atoms)
        if root is not None:
            return
        found = {}
        for site in atoms:
            if self.z(site) not in (6, 7) and not (site in self.centres):
                continue
            for n in self.neighbours[site]:
                if n in atoms or n not in scope:
                    continue
                suffix = self.suffix_group(site, n, atoms)
                if suffix is not None:
                    found.setdefault(suffix.kind, []).append(suffix)
        inside = [self.centres[i] for i in atoms if i in self.centres]
        for kind, group in found.items():
            sites = [s.site for s in group]
            if any(c.yl or c.ylium and not (c.lam and kind.endswith('ium')) for c in inside):
                continue
            if any(c.ide or c.uide for c in inside) and kind.endswith(('ium', 'yl', 'ylidene')):
                continue
            if kind == 'carboxylate' and skeleton.kind == 'chain' and self.z(min(atoms)) == 6:
                continue
            if len({s.centre for s in group}) != len(group):
                continue
            if any(s.nitrogen for s in group) and len(group) > 1 and any(
                    len(self.neighbours[s.centre]) > 1 for s in group) and (
                    skeleton.kind != 'chain' or len({s.site for s in group}) != len(group)):
                continue
            if skeleton.kind == 'chain' and any(self.z(a) != 6 for a in atoms) \
                    and any(s.nitrogen for s in group):
                continue
            if kind == 'iminium' and skeleton.mancude and not inside:
                from .iminium_hydrogen import with_suffix_hydrogen
                eligible, adjacent, paired = self._pi_atoms(atoms)
                bonds = {i: sum(n in atoms for n in self.neighbours[i]) for i in atoms}
                states = with_suffix_hydrogen(skeleton, frozenset(sites), eligible, adjacent, paired, bonds)
                if states:
                    yield from (Candidate(state, atoms, tuple(group)) for state in states)
                    continue
            if sites:
                yield Candidate(skeleton, atoms, tuple(group))

    def suffix_group(self, site, n, atoms):
        centre = self.centres.get(n)
        if (self.order(site, n) == 2 and self.z(n) == 7 and self.z(site) == 6
                and centre is not None and centre.ium and not centre.yl
                and n not in self.ring_atoms
                and all(self.z(m) == 6 and not self._acyl_carbon(m) for m in self.neighbours[n])
                and all(self.z(m) == 6 or {site, m} <= self.ring_atoms for m in self.neighbours[site] if m != n)):
            return Suffix('iminium', frozenset({n}), site, n, True, True)
        if self.order(site, n) != 1:
            return None
        number = self.z(n)
        carbon = self.z(site) == 6
        if centre is not None and n not in self.ring_atoms and not centre.lam:
            if number == 7 and carbon:
                if any(self.order(n, m) != 1 or self.z(m) not in (6, 8, 9, 17, 35, 53) or self._acyl_carbon(m)
                       for m in self.neighbours[n]):
                    return None
                ops = (centre.ium, centre.ylium, centre.ide, centre.yl)
                word, bis = {(1, 0, 0, 0): ('aminium', True), (0, 1, 0, 0): ('aminylium', True),
                             (0, 0, 1, 0): ('aminide', True), (0, 0, 2, 0): ('aminediide', True),
                             (0, 0, 0, 1): ('aminyl', True),
                             (0, 0, 0, 2): ('aminylidene', True),
                             (1, 0, 0, 1): ('aminiumyl', True),
                             (0, 0, 1, 1): ('aminidyl', True)}.get(ops, ('', False))
                return Suffix(word, frozenset({n}), site, n, bis, True) if word else None
            if number in (8, 16) and centre.ide == 1 and not centre.yl \
                    and len(self.neighbours[n]) == 1 and carbon and not self._acyl_carbon(site):
                return Suffix('olate' if number == 8 else 'thiolate', frozenset({n}), site, n, True)
            return None
        if centre is not None or n in self.ring_atoms:
            return None
        peroxolate = self._peroxolate(site, n)
        if peroxolate is not None:
            return peroxolate
        amide = self._carboxamide(site, n)
        if amide is not None:
            return amide
        acid = self.anionic_acid(n, site)
        if acid is None:
            return None
        word, group, oxygen = acid
        return Suffix(word, group, site, oxygen)

    def _peroxolate(self, site, n):
        others = [m for m in self.neighbours[n] if m != site]
        if self.z(site) != 6 or len(others) != 1 or self._acyl_carbon(site):
            return None
        end = others[0]
        word = _PEROXOLATES.get((self.z(n), self.z(end)))
        centre = self.centres.get(end)
        if word is None or centre is None or centre.ide != 1 or centre.yl or centre.lam \
                or len(self.neighbours[end]) != 1:
            return None
        return Suffix(word, frozenset({n, end}), site, end, True)

    def _chain_acid(self, idx):
        """A carboxylate carbon that can end a carbon chain."""
        linked = [n for n in self.neighbours[idx] if self.z(n) == 6]
        return self.anionic_acid(idx, linked[0]) if len(linked) == 1 else None

    def _acyl_carbon(self, idx):
        return idx not in self.ring_atoms and self.z(idx) == 6 and any(
            self.order(idx, m) > 1 and self.z(m) != 6
            and not (m in self.centres and self.centres[m].ium)
            for m in self.neighbours[idx])

    def _carboxamide(self, site, carbon):
        """carboxamidium, carboxamidylium, carboxamidyl and carboximidamidium on a ring."""
        if site not in self.ring_atoms or not self._acyl_carbon(carbon):
            return None
        others = [m for m in self.neighbours[carbon] if m != site]
        oxo = [m for m in others if self.order(carbon, m) == 2 and m not in self.centres and (
            self.z(m) == 8 or self.z(m) == 7 and self.hydrogens(m) == 1 and len(self.neighbours[m]) == 1)]
        nitrogen = [m for m in others if self.z(m) == 7 and m in self.centres
                    and m not in self.ring_atoms and self.order(carbon, m) == 1]
        if len(others) != 2 or len(oxo) != 1 or len(nitrogen) != 1:
            return None
        n, c = nitrogen[0], self.centres[nitrogen[0]]
        if any(m != carbon and (self.z(m) != 6 or self._acyl_carbon(m)) for m in self.neighbours[n]):
            return None
        word = {(1, 0, 0, 0): 'carboxamidium', (0, 1, 0, 0): 'carboxamidylium',
                (0, 0, 0, 1): 'carboxamidyl'}.get((c.ium, c.ylium, c.ide, c.yl))
        if self.z(oxo[0]) == 7:
            word = 'carboximidamidium' if word == 'carboxamidium' else None
        if word is None:
            return None
        return Suffix(word, frozenset({carbon, oxo[0], n}), site, n, True, True)

    def anionic_acid(self, idx, parent):
        """A carboxylate or sulfonate group at ``idx``: (suffix, atoms, O)."""
        number = self.z(idx)
        others = [m for m in self.neighbours[idx] if m != parent]
        if number not in (6, 16) or any(
                self.z(m) not in (7, 8) or len(self.neighbours[m]) != 1 for m in others):
            return None
        oxo = [m for m in others if self.order(idx, m) == 2 and m not in self.centres]
        if [self.z(m) for m in oxo] == [7] and number == 6 and self.hydrogens(oxo[0]) == 1:
            word = 'carboximidate'
        elif any(self.z(m) != 8 for m in others):
            return None
        else:
            word = 'carboxylate'
        anionic = [m for m in others if m in self.centres and self.centres[m].ide == 1
                   and not self.centres[m].yl]
        if len(anionic) != 1 or len(oxo) + 1 != len(others):
            return None
        if number == 6 and len(oxo) == 1:
            return word, frozenset({idx, *others}), anionic[0]
        if number == 16 and len(oxo) == 2:
            return 'sulfonate', frozenset({idx, *others}), anionic[0]
        return None

    # -- acyclic skeletons

    def chain_candidates(self, scope, root):
        atoms = [i for i in scope if self.z(i) == 6 and i not in self.ring_atoms]
        acids = {i: self._chain_acid(i) for i in atoms}
        excluded = {i for i in atoms if acids[i] or self._carboxy_or_cyano(i)}
        if root is not None:
            excluded.discard(root[0])
        yield from self._paths([i for i in atoms if i not in excluded], scope, root, 6)
        if root is not None or not any(acids.values()):
            return
        for path in self._complete_paths([i for i in atoms if i not in excluded or acids[i]], None):
            ends = [i for i in path if acids[i]]
            if len(path) < 2 or not ends or any(i not in (path[0], path[-1]) for i in ends):
                continue
            words = {acids[i][0] for i in ends}
            if len(words) != 1:
                continue
            word = 'imidate' if words == {'carboximidate'} else 'oate'
            suffixes = tuple(Suffix(word, acids[i][1] - {i}, i, acids[i][2]) for i in ends)
            for row in self._chain_skeletons(path, 6, None):
                yield Candidate(row, frozenset(path), suffixes)

    def _carboxy_or_cyano(self, idx):
        """Carbon cited by the carboxy or cyano prefix, never in a chain
        that is named without the corresponding suffix."""
        around = self.neighbours[idx]
        if any(i in self.centres and self.z(i) != 6 or i == idx and i in self.centres
               for i in (idx, *around)):
            return False
        if any(self.z(n) == 7 and self.order(idx, n) == 3 for n in around):
            return True
        return (any(self.z(n) == 8 and self.order(idx, n) == 2 for n in around)
                and any(self.z(n) == 8 and self.hydrogens(n) == 1 for n in around))

    def hetero_candidates(self, scope, root):
        for number in {self.z(i) for i in scope if i not in self.ring_atoms} - {6}:
            atoms = [i for i in scope if self.z(i) == number and i not in self.ring_atoms
                     and self._hydride_atom(i)]
            if root is None and number in (15, 33):
                for i in scope:
                    oxygens = self._phosphonate(i) if self.z(i) == number else None
                    if oxygens:
                        yield Candidate(Skeleton(
                            'mono', _HYDRIDE[number], {i: '1'}, numbered=False,
                            seniority=(1, _ATOM_RANK[number], -1),
                            acid={15: 'phosphonate', 33: 'arsonate'}[number]),
                            frozenset({i, *oxygens}))
            if root is None:
                atoms = [i for i in atoms if not self._class_named(i, set(atoms))]
            yield from self._paths(atoms, scope, root, number)

    def _phosphonate(self, idx):
        """Oxygen atoms of a doubly ionized phosphonic or arsonic acid."""
        around = self.neighbours[idx]
        oxygens = [n for n in around if self.z(n) == 8 and len(self.neighbours[n]) == 1]
        anionic = [n for n in oxygens if n in self.centres and self.centres[n].ide == 1
                   and not self.centres[n].yl]
        if (len(around) != 4 or len(oxygens) != 3 or len(anionic) != 2
                or sorted(self.order(idx, n) for n in oxygens) != [1, 1, 2]
                or any(self.z(n) != 6 for n in around if n not in oxygens)):
            return None
        return oxygens

    def _class_named(self, idx, same):
        """Amine-type nitrogen and alcoholate-type chalcogen centres take the
        suffix of their class rather than a mononuclear hydride name."""
        centre, around = self.centres.get(idx), self.neighbours[idx]
        if centre is None:
            return False
        number = self.z(idx)
        if number == 7 and not any(n in same for n in around) and (
                any(self.order(idx, n) == 3 for n in around)
                or not centre.ide and any(self._acyl_carbon(n) for n in around)
                # Iminium names; a C-hydroxy or C-oxy imine cation is instead a
                # substituted azanium (P-73.1.2.1).
                or any(self.order(idx, n) == 2 and self.z(n) == 6 and not any(
                    self.z(m) == 8 for m in self.neighbours[n]) for n in around)):
            return True     # nitrilium, amidium, amidyl, iminium
        if number == 8 and any(self.z(n) == 7 for n in around):
            return True     # aminoxyl
        if number in (8, 16, 34, 52) and centre.ide and not centre.lam:
            linked = [n for n in around if n in same]
            return not (number in (16, 34, 52) and linked and len(self.centres) > 1)
        return number == 7 and any(self.suffix_group(n, idx, {n}) is not None for n in around)

    def _hydride_atom(self, idx):
        """Terminal charged chalcogens and nitro atoms never form a parent."""
        atom = self.mol.GetAtomWithIdx(idx)
        centre = self.centres.get(idx)
        if centre is None and atom.GetFormalCharge():
            return False
        if centre is None and any(self.order(idx, n) > 1 and self.z(n) != self.z(idx)
                                  for n in self.neighbours[idx]):
            return False
        return True

    def _paths(self, atoms, scope, root, number):
        for path in self._complete_paths(atoms, root):
            for row in self._chain_skeletons(path, number, root):
                yield from self.with_suffixes(row, frozenset(path), scope, root)

    def _complete_paths(self, atoms, root):
        """Unbranched chains, both directions, that cannot be extended."""
        allowed = set(atoms)
        if not allowed or root is not None and root[0] not in allowed:
            return ()
        if len(allowed) > 40:
            raise Declined
        adjacent = {i: [n for n in self.neighbours[i] if n in allowed] for i in allowed}
        paths = set()
        for start in allowed:
            stack = [(start,)]
            while stack:
                path = stack.pop()
                if root is None or root[0] in path:
                    ends = [n for n in adjacent[path[-1]] if n not in path]
                    head = [n for n in adjacent[path[0]] if n not in path]
                    # Only complete paths: a shorter chain is never senior.
                    if not ends and not head:
                        paths.add(path)
                stack.extend(path + (n,) for n in adjacent[path[-1]] if n not in path)
                if len(paths) > 4000:
                    raise Declined
        return sorted(paths)

    def _chain_skeletons(self, path, number, root):
        size = len(path)
        lam = [self.centres[i].lam for i in path if i in self.centres and self.centres[i].lam]
        if size == 1:
            name = _HYDRIDE.get(number)
            if name is None:
                return
            stem = name[:-3] if number in _CONTRACTING else name[:-1]
            if number == 8 and self.centres.get(path[0]) is not None and root is None:
                centre = self.centres[path[0]]
                stem = 'ox' if centre.yl + centre.ylium == 1 and not centre.ium else stem
            if lam:
                name, stem = f'λ{lam[0]}-{name}', f'λ{lam[0]}-{name[:-1]}'
            yield Skeleton('chain' if number == 6 else 'mono', name, {path[0]: '1'},
                           contraction=stem, numbered=False,
                           seniority=(1, _ATOM_RANK[number], -1))
            return
        if lam or self.raised.keys() & set(path) or number not in (6, 7, 14, 15, 16, 32, 33, 34, 50, 52, 8):
            return
        orders = [self.order(a, b) for a, b in zip(path, path[1:])]
        enes = tuple(i + 1 for i, o in enumerate(orders) if o == 2)
        ynes = tuple(i + 1 for i, o in enumerate(orders) if o == 3)
        locants = {a: str(i + 1) for i, a in enumerate(path)}
        if number == 6:
            from .constants import ROOTS
            stem = ROOTS.get(size)
            if stem is None:
                return
            name = _unsaturated(stem, enes, ynes, size == 2)
            contraction = stem if not enes and not ynes else ''
        else:
            if ynes or number == 8 and size > 3:
                return
            stem = _HYDRIDE[number][:-3]
            if number == 7:
                if size == 2:
                    name = 'diazene' if enes else 'hydrazine'
                else:
                    name = (_COUNT.get(size) or '')[:-1] if size == 4 else _COUNT.get(size)
                    if not name or size > 6:
                        return
                    name += 'az'
                    name = _unsaturated(name, enes, (), False)
            else:
                count = _COUNT.get(size)
                if not count:
                    return
                name = _unsaturated(count + stem, enes, (), size == 2)
            contraction = ''
            ends = [self.centres.get(i) for i in path]
            if (number == 8 and size == 2 and root is None and len([c for c in ends if c]) == 1
                    and sum((c.yl + c.ylium) for c in ends if c) == 1
                    and not any(c.ium for c in ends if c)):
                # P-71.3.4, P-73.2.3.3: peroxyl and peroxylium.
                yield Skeleton('mono', name, locants, contraction='perox', numbered=False,
                               seniority=(1, _ATOM_RANK[number], -size))
                return
        yield Skeleton('chain', name, locants, unsaturated=tuple(map(str, enes + ynes)),
                       contraction=contraction,
                       seniority=(1, _ATOM_RANK[number], -size, -len(enes) - len(ynes), -len(enes)))

    # -- rings

    def ring_candidates(self, scope, root):
        for system in self.systems:
            if not system <= scope or root is not None and root[0] not in system:
                continue
            for skeleton in self.ring_skeletons(system, root):
                yield from self.with_suffixes(skeleton, system, scope, root)

    def ring_skeletons(self, core, root):
        """Every permitted numbering with its hydrogen state."""
        if any(self.order(a, b) > 2 for a in core for b in self.neighbours[a] if b in core):
            return      # didehydro and yne names are not covered
        rows = tuple(self._ring_numberings(core))
        for name, locants, mancude, enes, lam_ok in rows:
            lam = {i: self.centres[i].lam for i in core if i in self.centres and self.centres[i].lam}
            lam.update((i, bonds) for i, bonds in self.raised.items() if i in core)
            if any(i not in self.centres and i not in self.raised for i in core
                   if self._ring_valence(i, core) > _VALENCE.get(self.z(i), 0)):
                continue
            numbers = [self.z(i) for i in core]
            hetero = [n for n in numbers if n != 6]
            order = list(_A_TERMS)
            seniority = (0, 0 if hetero else 1, 0 if 7 in hetero else 1,
                         min((order.index(n) for n in hetero), default=99),
                         -self.ring_count(core), -len(core), -len(hetero),
                         tuple(sorted(order.index(n) for n in hetero)))
            if lam:
                if not lam_ok:
                    continue
                name = _lambda_name(name, {locants[i]: lam[i] for i in lam})
            base = dict(kind='ring', name=name, locants=locants, ring_system=core,
                        seniority=seniority)
            if mancude is None:
                contraction = name[:-3] if (not hetero and not enes and self.ring_count(core) == 1
                                            and name.startswith('cyclo')) else ''
                yield Skeleton(**base, unsaturated=tuple(map(str, enes)), contraction=contraction)
                continue
            if any(c not in self.raised and not self._raised_cation(c) for c in lam):
                continue
            base['mancude'] = True
            retained = self._retained_ylium(name, core)
            for state in self._hydrogen_states(base, core, locants, root):
                if retained and not (state.indicated or state.added or state.hydro):
                    state.contraction = retained
                yield state

    def _retained_ylium(self, name, core):
        """P-73.3.2: pyrylium, xanthylium and their chalcogen analogues."""
        match = re.fullmatch(r'(?:\d+λ4-)?((?:thio|seleno|telluro)?(?:pyr(?=an)|xanth(?=ene)))(?:an|ene)', name)
        return match.group(1) if match and any(
            i in self.centres and self.centres[i].lam == 4 for i in core) else ''

    def ring_count(self, core):
        return sum(1 for r in self.mol.GetRingInfo().AtomRings() if set(r) <= core)

    def _ring_valence(self, idx, core):
        return sum(self.order(idx, n) for n in self.neighbours[idx] if n in core)

    def _pi_atoms(self, core):
        """(ring atoms that can hold a double bond of the ring, their neighbours of this kind, those that do)."""
        # A pnictogen shared by two rings has no hydrogen or double bond to give.
        eligible = {i for i in core if self.z(i) in (6, 7, 14, 15, 33, 5, 32, 50, 51, 82, 83)
                    and not (self.z(i) in (7, 15, 33, 51, 83) and self._ring_valence(i, core) == 3
                             and sum(n in core for n in self.neighbours[i]) == 3)}
        eligible |= {i for i in core if i in self.raised and self.z(i) in (16, 34, 52, 17, 35, 53)
                     and self.raised[i] - sum(n in core for n in self.neighbours[i]) in (1, 2)}
        eligible |= {i for i in core if self._raised_cation(i) and self.z(i) not in (17, 35, 53)
                     and sum(n in core for n in self.neighbours[i]) < 4}
        adjacent = {i: [n for n in self.neighbours[i] if n in eligible] for i in eligible}
        paired = {i for i in eligible for n in adjacent[i] if self.order(i, n) == 2}
        return eligible, adjacent, paired

    def _hydrogen_states(self, base, core, locants, root):
        eligible, adjacent, paired = self._pi_atoms(core)
        free = eligible - paired
        maximum = _matching(adjacent)
        indicated = len(eligible) - 2 * maximum
        extra = len(free) - indicated
        demanding = {i for i in free if i in self.centres or root is not None and i == root[0]}

        def loc(i):
            return locants[i]
        if extra == 0:
            yield Skeleton(**base, indicated=_loc_list(map(loc, free)),
                           contraction='benzen' if base['name'] == 'benzene' else '')
            return
        if extra < 0 or extra % 2:
            return

        def complete(removed):
            """The atoms left after ``removed`` still pair up completely."""
            rest = {i: [n for n in adjacent[i] if n not in removed]
                    for i in eligible - removed}
            return 2 * _matching(rest) == len(rest)
        sites = {i for i in demanding if self._loses_hydrogen(i, root)}
        if indicated == 1:
            # P-14.7.1: indicated hydrogen has the lowest locant, also where
            # another saturated atom loses hydrogen: 2,3-dihydro-1H-inden-2-ide.
            # The other atoms are cited as hydro pairs.
            if len(sites) > 1:
                return
            for place in free:
                if complete({place}):
                    yield Skeleton(**base, indicated=(loc(place),),
                                   hydro=_loc_list(map(loc, free - {place})))
            return
        if indicated:
            return
        if len(sites) == 1:
            if any(i in self.centres for i in free - sites):
                # Added hydrogen serves one ending only, not -1-ium-4-ide.
                yield Skeleton(**base, hydro=_loc_list(map(loc, free)))
                return
            site = next(iter(sites))
            for partner in sorted(free - {site}):
                if complete({site, partner}):
                    yield Skeleton(**base, added=loc(partner), added_to=site,
                                   hydro=_loc_list(map(loc, free - {site, partner})))
            return
        if not sites or extra == 2 and len(sites) == 2:
            yield Skeleton(**base, hydro=_loc_list(map(loc, free)))

    def _raised_cation(self, idx):
        """A lambda heteroatom whose extra hydrogen is the one removed."""
        centre = self.centres.get(idx)
        return centre is not None and bool(centre.ylium and centre.lam)

    def _loses_hydrogen(self, idx, root):
        centre = self.centres.get(idx)
        if self._raised_cation(idx):
            return False
        return (root is not None and root[0] == idx
                or centre is not None and bool(centre.ylium or centre.ide or centre.yl))

    def _ring_numberings(self, core):
        """(name, atom->locant, mancude or None, enes, lambda allowed)."""
        Chem = self.Chem
        order = sorted(core)
        index = {a: i for i, a in enumerate(order)}
        valences = {a: self._ring_valence(a, core) for a in order}

        def model(element):
            graph = Chem.RWMol()
            for a in order:
                atom = Chem.Atom(element(a))
                spare = _VALENCE[element(a)] - valences[a]
                atom.SetNumExplicitHs(max(spare, 0))
                atom.SetNoImplicit(True)
                graph.AddAtom(atom)
            for bond in self.kek.GetBonds():
                a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
                if a in index and b in index:
                    graph.AddBond(index[a], index[b], bond.GetBondType())
            out = graph.GetMol()
            Chem.SanitizeMol(out)
            return out
        saturated = all(self.order(a, b) == 1 for a in order for b in self.neighbours[a] if b in core)
        overloaded = [a for a in order if valences[a] > _VALENCE.get(self.z(a), 0)]
        found = False
        if overloaded and not saturated:
            yield from self._lambda_ring_numberings(core, order, index)
            return
        if not overloaded:
            from .mapped_ring_parents import skeletons
            try:
                graph = model(self.z)
                rows = tuple(skeletons(graph, Chem, frozenset(range(len(order)))))
            except (ValueError, RuntimeError, KeyError):
                rows = ()
            for row in rows:
                name, seq, locs, flag, method = row[0], row[1], row[2], row[5], row[7]
                locants = {order[i]: str(l) for i, l in zip(seq, locs)}
                if len(row) > 8:
                    unsaturation = getattr(row[8], 'unsaturation', None)
                    if method != 'unsaturated-monocycle' or unsaturation is None \
                            or not name.startswith('cyclo') or not name.endswith('ane'):
                        continue
                    if unsaturation.triple_bond_locants:
                        continue
                    enes = self._ring_enes(locants)
                    found = True
                    yield _unsaturated(name[:-3], enes, (), False), locants, None, enes, False
                    continue
                if flag and not saturated:
                    continue
                if not flag and saturated:
                    continue
                found = True
                yield name, locants, None if flag else True, (), True
        if found:
            return
        if self.ring_count(core) == 1 and len(order) <= 10 and not overloaded:
            for name, locants in self._monocycle_numberings(core, saturated):
                yield name, locants, None if saturated else True, (), True
            return
        if self.ring_count(core) == 2 and not overloaded:
            rows = tuple(self._benzo_numberings(core))
            yield from rows
            if rows:
                return
        if not overloaded:
            rows = self._fused_numberings(core)
            for name, locants in rows:
                yield name, locants, True, (), True
            if rows:
                return
        if not saturated:
            return
        yield from self._replacement_numberings(core, order, model, overloaded)

    def _lambda_ring_numberings(self, core, order, index):
        """Numberings of the mancude ring drawn with standard bonding numbers;
        the lambda atoms are marked on the resulting name."""
        from .mapped_ring_parents import skeletons
        Chem = self.Chem
        for a in order:
            if self._ring_valence(a, core) > _VALENCE.get(self.z(a), 0) \
                    and not self._raised_cation(a) and a not in self.raised:
                return
        degree = {a: sum(n in core for n in self.neighbours[a]) for a in order}
        if max(degree.values()) > 3 or any(self.z(a) in (9, 17, 35, 53) for a in order):
            return
        spare = {a for a in order if _VALENCE.get(self.z(a), 0) > degree[a]}
        adjacent = {a: [n for n in self.neighbours[a] if n in spare] for a in spare}
        pairs = _maximum_pairs(adjacent)
        graph = Chem.RWMol()
        for a in order:
            atom = Chem.Atom(self.z(a))
            atom.SetNumExplicitHs(_VALENCE[self.z(a)] - degree[a]
                                  - sum(a in pair for pair in pairs))
            atom.SetNoImplicit(True)
            graph.AddAtom(atom)
        for bond in self.kek.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a in index and b in index:
                graph.AddBond(index[a], index[b], Chem.BondType.DOUBLE
                              if frozenset((a, b)) in pairs else Chem.BondType.SINGLE)
        try:
            mol = graph.GetMol()
            Chem.SanitizeMol(mol)
            rows = tuple(skeletons(mol, Chem, frozenset(range(len(order)))))
        except (ValueError, RuntimeError, KeyError):
            rows = ()
        found = False
        for row in rows:
            if row[5] or len(row) > 8:
                continue
            found = True
            yield row[0], {order[i]: str(l) for i, l in zip(row[1], row[2])}, True, (), True
        if not found and self.ring_count(core) == 1 and len(order) <= 10:
            for name, locants in self._monocycle_numberings(core, False):
                yield name, locants, True, (), True

    def _ring_enes(self, locants):
        """Double bond locants of a monocycle, its closing bond as 1(n)."""
        out = []
        for a in locants:
            for b in self.neighbours[a]:
                if b in locants and self.order(a, b) == 2:
                    low, high = sorted((int(locants[a]), int(locants[b])))
                    out.append(str(low) if high == low + 1 else f'{low}({high})')
        return _loc_list(set(out))

    def _monocycle_numberings(self, core, saturated):
        start = min(core)
        cycle = [start]
        while True:
            step = [n for n in self.neighbours[cycle[-1]] if n in core and n not in cycle]
            if not step:
                break
            cycle.append(step[0])
        size, best, rows = len(cycle), None, []
        ranks = list(_A_TERMS)
        for shift in range(size):
            for sequence in (cycle[shift:] + cycle[:shift],
                             (cycle[shift:] + cycle[:shift])[:1]
                             + (cycle[shift:] + cycle[:shift])[:0:-1]):
                numbers = tuple(self.z(i) for i in sequence)
                if any(n != 6 and n not in _A_TERMS for n in numbers):
                    return
                placed = [(ranks.index(n), i + 1) for i, n in enumerate(numbers) if n != 6]
                if not placed or numbers[0] == 6:
                    continue
                key = (ranks.index(numbers[0]), tuple(i for _, i in placed), tuple(sorted(placed)))
                if best is None or key < best:
                    best, rows = key, []
                if key == best:
                    rows.append((numbers, sequence))
        for numbers, sequence in rows:
            name = _hantzsch_widman(numbers, saturated)
            if name:
                yield name, {a: str(i + 1) for i, a in enumerate(sequence)}

    def _fused_numberings(self, core):
        from .rare_ring_fusion import fused_numberings
        if all(self.z(i) in (6, 7, 8, 16) for i in core) or any(
                self.z(i) not in (6, *_A_TERMS) for i in core):
            return ()
        rings = [r for r in self.mol.GetRingInfo().AtomRings() if set(r) <= core]

        def ring_name(numbers):
            from .ring_state_parent import _hw_name
            return _hw_name(tuple(numbers), False) if set(numbers) <= {6, 7, 8, 16, 34, 52} \
                else _hantzsch_widman(numbers, False)
        return fused_numberings({i: self.z(i) for i in core}, self.neighbours, rings, ring_name)

    def _benzo_numberings(self, core):
        """P-25.2.2.4: a benzene ring fused to one heteromonocycle."""
        rings = [set(r) for r in self.mol.GetRingInfo().AtomRings() if set(r) <= core]
        shared = rings[0] & rings[1]
        if len(shared) != 2 or any(self.z(i) != 6 for i in shared):
            return
        best, out = None, []
        ranks = list(_A_TERMS)
        for benzo, hetero in (rings, rings[::-1]):
            if len(benzo) != 6 or any(self.z(i) != 6 for i in benzo) or not 5 <= len(hetero) <= 10:
                continue
            for first in shared:
                other = next(iter(shared - {first}))
                path = [next(n for n in self.neighbours[first] if n in hetero - shared)]
                while len(path) < len(hetero) - 2:
                    path.append(next(n for n in self.neighbours[path[-1]]
                                     if n in hetero - shared and n not in path))
                far = [next(n for n in self.neighbours[other] if n in benzo - shared)]
                while len(far) < 4:
                    far.append(next(n for n in self.neighbours[far[-1]]
                                    if n in benzo - shared and n not in far))
                size = len(path)
                locants = {a: str(i + 1) for i, a in enumerate(path + far)}
                locants[other], locants[first] = f'{size}a', f'{size + 4}a'
                placed = [(ranks.index(self.z(a)), i + 1) for i, a in enumerate(path) if self.z(a) != 6]
                key = (tuple(i for _, i in placed), tuple(sorted(placed)))
                if not placed:
                    continue
                if best is None or key < best:
                    best, out = key, []
                if key == best:
                    # The ring name follows the element order, not its own locants.
                    numbers = [self.z(a) for a in path] + [6, 6]
                    ring = _hantzsch_widman(numbers, False)
                    stem = re.sub(r'^[\d,]+-', '', ring)
                    where = ','.join(str(i) for _, i in sorted(placed))
                    joint = 'benz' if stem[0] in 'aeiou' else 'benzo'
                    name = _RETAINED_BENZO.get((where, stem)) or f'{where}-{joint}{stem}'
                    out.append((name, locants))
        for name, locants in out:
            yield name, locants, True, (), True

    def _replacement_numberings(self, core, order, model, overloaded):
        """Saturated bicyclic and spiro hydrocarbons with 'a' prefixes."""
        from .mapped_ring_parents import skeletons
        hetero = [a for a in order if self.z(a) != 6]
        if not hetero or any(self.z(a) not in _A_TERMS for a in hetero):
            return
        for a in overloaded:
            centre = self.centres.get(a)
            if centre is None or self._ring_valence(a, core) != 4:
                return
            if not (centre.uide and self.z(a) == 5 or centre.ium and self.z(a) == 7
                    or centre.lam == 5 and (centre.ylium or centre.uide)):
                return
        try:
            rows = tuple(skeletons(model(lambda a: 6), self.Chem, frozenset(range(len(order)))))
        except (ValueError, RuntimeError, KeyError):
            return
        ranks, best, out = list(_A_TERMS), None, []
        for row in rows:
            if row[7] not in ('spiro', 'von-Baeyer') or not row[5]:
                continue
            locants = {order[i]: str(l) for i, l in zip(row[1], row[2])}
            placed = sorted((ranks.index(self.z(a)), int(locants[a])) for a in hetero)
            key = (tuple(sorted(i for _, i in placed)), tuple(placed))
            if best is None or key < best:
                best, out = key, []
            if key == best:
                out.append((row[0], locants))
        for name, locants in out:
            terms = []
            for number, term in _A_TERMS.items():
                where = _loc_list(locants[a] for a in hetero if self.z(a) == number)
                if where:
                    terms.append(','.join(where) + '-' + _COUNT.get(len(where), '') + term)
            yield '-'.join(terms) + name, locants, None, (), True

    # -- seniority

    def seniority(self, candidate, principal):
        """P-71.7, P-72.7 and P-73.7, then the ordinary parent order."""
        inside = [self.centres[i] for i in candidate.atoms if i in self.centres]
        carried = [self.centres[s.centre] for s in candidate.suffixes]
        everything = inside + carried
        wanted = [c for c in everything if c.kind == principal]
        if not wanted:
            return None
        if principal == 'radical':
            if candidate.suffixes and any(c.kind != principal for c in carried):
                return None
            grade = (-len(wanted), -sum(1 for c in wanted if c.yl == 1))
        elif principal == 'anion':
            ate = tuple(_ATE[s.kind] for s in candidate.suffixes if s.kind in _ATE)
            if candidate.skeleton.acid:
                ate = (_ATE['phosphonate'],) * len(wanted)
            grade = (-sum(c.ide + c.uide for c in wanted),
                     len(ate), -sum(c.uide for c in wanted), ate)
        else:
            grade = (-sum(c.ium + c.ylium for c in wanted),
                     -sum(c.ylium for c in wanted))
        ranks = tuple(sorted(_ATOM_RANK[self.z(c.idx)] for c in wanted))
        # P-71.7(d): among oxygen centres the acid-derived one is senior.
        acyl = -sum(1 for c in wanted if self.z(c.idx) == 8 and any(
            self._acyl_carbon(n) for n in self.neighbours[c.idx]))
        return grade + (ranks, acyl, -len(everything), candidate.skeleton.seniority)

    # -- rendering

    def render(self, candidate, root, link=None):
        """((sort key), text) for one numbered parent. ``link`` marks the bond
        to the central group of a multiplicative name, which is left out."""
        skeleton, atoms = candidate.skeleton, candidate.atoms
        locants = skeleton.locants
        owned = set(atoms)
        ops = {'ium': [], 'ylium': [], 'ide': [], 'uide': [], 'yl': []}
        orders = {}
        for i in atoms:
            centre = self.centres.get(i)
            if centre is None or skeleton.acid:
                continue
            for word in ('ium', 'ylium', 'ide', 'uide'):
                ops[word] += [locants[i]] * getattr(centre, word)
            if centre.yl:
                if root is not None:
                    continue
                orders[i] = centre.yl
        if root is not None:
            orders[root[0]] = root[1]
        for i in orders:
            ops['yl'].append(locants[i])
        suffix_locants, nitrogen = [], {}
        for suffix in candidate.suffixes:
            owned |= suffix.atoms
            suffix_locants.append(locants[suffix.site])
            if suffix.nitrogen:
                # P-62.2.4.1.2: N^1 and N^4 when several nitrogen atoms can carry prefixes.
                nitrogen[suffix.centre] = 'N' if len(candidate.suffixes) == 1 else f'N^{locants[suffix.site]}'
        prefixes = []
        blocked = root[2] if root is not None else None
        for i in sorted(owned):
            where = nitrogen.get(i) or locants.get(i)
            if where is None:
                continue
            centre = self.centres.get(i)
            if centre is not None and centre.yl and root is not None:
                prefixes += [(where, 'ylo')] * centre.yl
            for n in self.neighbours[i]:
                if n in owned or n == blocked and i == root[0] or (i, n) == link:
                    continue
                prefixes.append((where, self.prefix(n, i)))
        text = self._assemble(skeleton, ops, orders, candidate.suffixes, suffix_locants,
                              prefixes, atoms, root, link is not None)
        configuration = []
        if self.labels:
            # The double bond of an iminium suffix belongs to its carbon atom (P-62.3.1.1, P-93.5.1.4.2.1).
            imines = {frozenset((s.site, s.centre)) for s in candidate.suffixes if s.kind == 'iminium'}
            if any(unit & owned - set(atoms) for unit in self.labels if unit not in imines):
                raise Declined      # configured nitrogen or acid suffixes
            configuration = self._descriptors(atoms, locants, blocked)
            if configuration:
                if skeleton.kind == 'mono' or not skeleton.numbered or (
                        candidate.suffixes and skeleton.kind == 'chain' and text.endswith('ethaniminium')
                        and len(atoms) == 2 and len(configuration) == 1):
                    if len(configuration) > 1:
                        raise Declined
                    text = f'({configuration[0][1]})-{text}'
                else:
                    text = '(' + ','.join(w + d for w, d in configuration) + ')-' + text
        centres = [l for k in ops for l in ops[k]]
        key = (skeleton.hydrogen_rank, _set_key(skeleton.indicated), _set_key(centres), _set_key(ops['yl']),
               _set_key(ops['ide'] + ops['uide']), _set_key(ops['ide']), _set_key(ops['ylium']),
               _set_key(ops['ium']), _set_key(suffix_locants),
               _set_key((skeleton.added,) if skeleton.added else ()),
               _set_key(skeleton.hydro + skeleton.beside + skeleton.unsaturated), _set_key(skeleton.beside),
               -len(prefixes), _set_key(w for w, _ in prefixes),
               tuple(_loc_key(w) for w, _ in sorted(
                   prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), _loc_key(p[0])))),
               # P-14.4: lowest locants for R, r and Z.
               _set_key(w for w, d in configuration if d in 'RrZ'),
               # P-45.5: letters are compared before anything else.
               (re.sub('[^a-z]', '', text), text))
        if root is not None:
            # P-29.3.2: a substituent chain is first the longest one.
            key = (skeleton.seniority, _set_key(ops['yl'])) + key
        if link is not None:
            return key[:-5] + (_loc_key(locants[link[0]]),) + key[-5:], text, locants[link[0]]
        return key, text

    def _assemble(self, skeleton, ops, orders, suffixes, suffix_locants, prefixes, atoms, root,
                  linked):
        total = sum(len(v) for v in ops.values())
        free = self._substitutable(skeleton, atoms, suffixes, root, prefixes)
        # P-14.3.4.5: no locants when every hydrogen is replaced alike and
        # the operations do not distinguish the two atoms either.
        uniform = (len({name for _, name in prefixes}) == 1 and free == 0
                   and skeleton.kind == 'chain' and len(skeleton.locants) == 2
                   and (total == 1 or sum(1 for v in ops.values() if v) == 1
                        and len(set(sum(ops.values(), []))) == 2))
        # P-14.3.4.6: the other atom of a two-atom hydride has no hydrogen to replace.
        alone = (len(prefixes) == 1 and not suffixes and not ops['yl'] and skeleton.name == 'hydrazine'
                 and not any(self.hydrogens(i) for i in atoms if skeleton.locants[i] != prefixes[0][0]))
        # P-14.3.4.4: both atoms of the chain carry the only operation.
        both = (not prefixes and free == 0 and not suffixes
                              and skeleton.kind == 'chain' and len(skeleton.locants) == 2
                              and [len(set(v)) for v in ops.values() if v] == [2]
                              and total == 2 and skeleton.unsaturated == ('1',))
        # A single centre inside a completely substituted chain.
        full = (total == 1 and not ops['ium'] and free == 0 and skeleton.kind == 'chain' and not suffixes
                and not skeleton.unsaturated and root is None
                and len({name for _, name in prefixes}) == 1 and len(prefixes) > 2)
        single = total == 1 and not suffixes
        numbered = skeleton.numbered
        # -- the operations
        name, stem = skeleton.name, skeleton.name[:-1] if skeleton.name.endswith('e') else skeleton.name
        yl_groups = {}
        for i, order in orders.items():
            yl_groups.setdefault(order, []).append(skeleton.locants[i])
        first = next((v[0] for v in ops.values() if v), '')
        if skeleton.acid:
            return cite(prefixes, False) + skeleton.acid
        contracted = (single and skeleton.contraction and not skeleton.added
                      and (first == '1' or not numbered or skeleton.kind == 'ring'))
        if contracted and not (ops['yl'] or ops['ylium']):
            contracted = False
        if contracted:
            order = next(iter(yl_groups), 1)
            text = skeleton.contraction + (_YL[order] if ops['yl'] else 'ylium')
            if text == 'benzenyl':
                text = 'phenyl'
            elif text in ('oxyl', 'peroxyl') and not prefixes and free:
                # P-71.2.1.2: retained hydroxyl and hydroperoxyl.
                text = 'hydr' + text if text == 'oxyl' else 'hydro' + text
        else:
            text = self._operations(skeleton, name, stem, ops, yl_groups, single, uniform, prefixes, both)
        # -- characteristic-group suffixes
        if suffixes:
            text = self._suffix_text(skeleton, text, suffixes, suffix_locants, total, prefixes,
                                     linked)
        if text == 'tert-butoxide':
            return text
        if text == 'acetate':
            numbered = False
        elif any(s.nitrogen for s in suffixes):
            numbered = True         # the locants N need a companion C-1
        # -- prefixes
        cited = cite(prefixes, numbered and not (uniform or full or alone))
        indicated = ''
        if skeleton.indicated and skeleton.kind == 'ring':
            indicated = 'H,'.join(skeleton.indicated) + 'H-'
        hydro = ''
        if skeleton.hydro:
            hydro = ','.join(skeleton.hydro) + '-' + _COUNT[len(skeleton.hydro)] + 'hydro'
        # P-25.2.2.4: the locant of the heteroatom is a part of the name.
        text = re.sub(r'^(?:benzo(?=furan|thiophen|selenophen)|(?P<iso>isobenzo)(?=furan|thiophen|selenophen))',
                      lambda m: '2-benzo' if m['iso'] else '1-benzo', text)
        text = re.sub(r'^([12]-benzo)xin(?![a-z])', r'\1pyran', text)      # Table 2.8
        body = indicated + text
        if hydro:
            body = hydro + ('-' if body[0].isdigit() or body.startswith(('s-', 'as-')) else '') + body
        if not cited:
            return body
        if body == 'oxyl' and cited[0] in '([{' and len(prefixes) == 1:
            # P-71.3.4 and P-63.2.2.2: the contracted methoxyl ... phenoxyl are substitutable.
            from .formatting import alkyl_to_alkoxy
            oxy = alkyl_to_alkoxy(cited[1:-1]) + 'l'
            if oxy.endswith(('methoxyl', 'ethoxyl', 'propoxyl', 'butoxyl', 'phenoxyl')):
                return oxy
        joint = '-' if (body[0].isdigit() or body.startswith('λ')
                        or cited[-1].isdigit()) else ''
        return _RETAINED.get(cited + joint + body, cited + joint + body)

    def _operations(self, skeleton, name, stem, ops, yl_groups, single, uniform, prefixes, both):
        numbered = skeleton.numbered
        size = len(skeleton.locants)
        omit = not numbered or both or (single and size == 2 and (not prefixes or uniform)
                                and skeleton.kind == 'chain') \
            or (single and not prefixes and skeleton.kind == 'ring' and skeleton.contraction)
        parts = []
        for word in ('ium', 'ylium', 'ide', 'uide'):
            if ops[word]:
                parts.append((word, ops[word]))
        for order in (1, 2, 3):
            if order in yl_groups:
                parts.append((_YL[order], _loc_list(yl_groups[order])))
        if skeleton.added and {w for _, where in parts for w in where} != {
                skeleton.locants[skeleton.added_to]}:
            raise Declined      # which locant takes the added hydrogen is not covered
        text = name
        for position, (word, where) in enumerate(parts):
            where = _loc_list(where)
            count = len(where)
            last = position == len(parts) - 1
            if word in ('ide', 'uide') and not last:
                word = word[:-1]
            if count == 1:
                unit = word
            elif word == 'ylium':
                unit = f'{_BIS[count]}(ylium)'
            else:
                unit = _COUNT[count] + word
            if text.endswith('e') and elides_terminal_e(unit):
                text = text[:-1]
            if omit:
                text += unit
                continue
            added = ''
            if skeleton.added and skeleton.locants[skeleton.added_to] in where:
                added = f'({skeleton.added}H)'
                if parts and any(skeleton.locants[skeleton.added_to] in w for _, w in parts[position + 1:]):
                    added = ''
            text += f'-{",".join(where)}{added}-{unit}'
        return text

    def _suffix_text(self, skeleton, text, suffixes, where, total, prefixes, linked):
        kind = suffixes[0].kind
        if skeleton.kind == 'mono':
            raise Declined
        size, count = len(skeleton.locants), len(suffixes)
        if count > 1:
            unit = f'{_BIS[count]}({kind})' if suffixes[0].bis else _COUNT[count] + kind
        else:
            unit = kind if kind not in _PEROXOLATES.values() or kind == 'peroxolate' else f'({kind})'
        if (text == 'benzene' and count == 1 and kind.startswith('amin')
                and kind not in ('aminide', 'aminediide')):
            return 'anilin' + kind[4:]
        if text == 'benzene' and count == 1 and kind in ('carboxylate', 'olate'):
            return {'carboxylate': 'benzoate', 'olate': 'phenoxide'}[kind]
        # A lone suffix keeps no locant when nothing else on a parent of one
        # or two atoms, or on a homogeneous ring, needs one (P-14.3.4).
        plain = not linked and not total and count == 1 and not any(where[:1] != 'N' for where, _ in prefixes)
        if kind in ('oate', 'imidate') and not total:
            if text == 'ethane' and count == 1 and kind == 'oate':
                return 'acetate'
            return (text if count > 1 else text.removesuffix('e')) + unit
        if (kind == 'olate' and not total and count == 1 and skeleton.kind == 'chain'
                and where == ['1'] and (size == 1 or plain and size <= 4) and text == skeleton.contraction + 'ane'):
            return skeleton.contraction + 'oxide'
        if (kind == 'olate' and text == 'propane' and where == ['2']
                and prefixes == [('2', 'methyl')]):
            return 'tert-butoxide'
        if text.endswith('e') and elides_terminal_e(unit):
            text = text[:-1]
        if size == 1 and not total and count == 1 or plain and (size < 3 and skeleton.kind == 'chain'
                      or skeleton.kind == 'ring' and skeleton.contraction):
            return text + unit
        beside = f"({'H,'.join(skeleton.beside)}H)" if skeleton.beside else ''
        return f'{text}-{",".join(_loc_list(where))}{beside}-{unit}'

    def _substitutable(self, skeleton, atoms, suffixes, root, prefixes):
        return sum(self.hydrogens(i) for i in atoms) + sum(
            self.hydrogens(s.centre) for s in suffixes if s.nitrogen)

    # -- prefixes

    def prefix(self, start, parent):
        """Name of the substituent at ``start`` on ``parent``."""
        scope = self.side(start, parent)
        order = self.order(start, parent)
        inside = {i for i in scope if i in self.centres}
        if inside and self._functional_arm(start, parent) and all(
                c.ium and not (c.ylium or c.yl or c.ide or c.uide) for c in map(self.centres.get, inside)):
            from .cationic_prefixes import cationic_arm
            text = cationic_arm(self, scope, start, parent)
            if text:
                return text
            if self.labels and self._configured(scope) and any(
                    self._acyl_carbon(i) for i in (start, *self.neighbours[start]) if i != parent):
                raise Declined      # P-65.1.7.4.1, P-66.1.1.4.3: acyl and acylamino, not oxoalkyl and azanyl
        if self.labels and self._configured(scope):
            return self._configured_prefix(scope, start, parent, order, inside)
        if not inside:
            return self._neutral_prefix(scope, start, parent)
        self.depth += 1
        try:
            if self.depth > 8:
                raise Declined
            return self._ionic_prefix(scope, start, parent, order, inside)
        finally:
            self.depth -= 1

    def _functional_arm(self, start, parent):
        """Whether the branch starts with an acyl carbon atom, a sulfonyl group or a neutral nitrogen atom."""
        if start in self.centres or start in self.ring_atoms:
            return False
        return self._acyl_carbon(start) or self.z(start) == 7 or self.z(start) == 16 and any(
            self.order(start, n) == 2 for n in self.neighbours[start])

    def _configured_prefix(self, scope, start, parent, order, inside):
        """A branch with stereogenic units, all of them cited."""
        root = (start, order, parent)
        rows = []
        if inside:
            if self.centres.get(start) is not None and self.z(start) == 7:
                raise Declined
            if (self.centres.get(start) is None and self.z(start) in (8, 16)
                    and start not in self.ring_atoms):
                return self._ionic_prefix(scope, start, parent, order, inside)   # P-63.2.2: oxy
            for candidate in self.candidates(scope, root):
                rows.append(self.render(candidate, root))
        elif self.z(start) == 6 and start not in self.ring_atoms and not self._acyl_carbon(start):
            rows = [self.render(c, root) for c in self.chain_candidates(scope, root)]
        if rows:
            text = min(rows)[1]
            return text if start in self.centres or start in self.ring_atoms else _amino_word(text)
        if inside:
            raise Declined
        acyl = self._configured_acyl(scope, start, parent, order)
        if acyl:
            return _preferred_prefix(acyl)
        from .component_mapping import _general_branch_stereo_is_cited, mapped_branch
        text, atoms = mapped_branch(self.mol, self.Chem, start, parent)
        if (not text or atoms != scope or _REPLACEMENT.search(text)
                or not _general_branch_stereo_is_cited(self.mol, self.Chem, atoms, text)):
            text = '' if inside else self._configured_fragment_prefix(scope, start, parent, order)
            if not text:
                raise Declined
        return _preferred_prefix(text)

    def _configured_fragment_prefix(self, scope, start, parent, order):
        """The configured branch on a carbon atom in place of its charged parent, or ''."""
        from .component_mapping import _general_branch_stereo_is_cited, mapped_branch
        from .ring_frames import branch_prefix
        Chem = self.Chem
        graph = Chem.RWMol(self.mol)
        Chem.Kekulize(graph, clearAromaticFlags=True)
        cap = Chem.Atom(6)
        cap.SetNumExplicitHs(4 - order)
        cap.SetNoImplicit(True)
        graph.ReplaceAtom(parent, cap)
        for i in sorted(set(range(self.mol.GetNumAtoms())) - scope - {parent}, reverse=True):
            graph.RemoveAtom(i)
        index = {old: new for new, old in enumerate(sorted(scope | {parent}))}
        branch = graph.GetMol()
        try:
            Chem.SanitizeMol(branch)
            labels = _configuration(branch, Chem)
        except (Declined, ValueError, RuntimeError):
            return ''
        # The carbon atom must not change the descriptors of the ion.
        if labels != {frozenset(index[i] for i in unit): label for unit, label in self.labels.items()
                      if unit <= scope}:
            return ''
        for writer in (mapped_branch, branch_prefix):
            text, atoms = writer(branch, Chem, index[start], index[parent])
            if (text and atoms == frozenset(index[i] for i in scope) and not _REPLACEMENT.search(text)
                    and _general_branch_stereo_is_cited(branch, Chem, atoms, text)):
                return text
        return ''

    def _configured_acyl(self, scope, start, parent, order):
        """P-65.1.7: a configured acyl group, by the name of its acid."""
        from .centre_operations import _ACID_TO_ACYL, _engine_name
        if order != 1 or start in self.ring_atoms or not self._acyl_carbon(start) or any(
                self.z(n) in (7, 8) and self.order(start, n) == 1 for n in self.neighbours[start]
                if n != parent):
            return ''
        if any(i != start and self._acyl_carbon(i) and any(
                self.z(n) in (8, 16) and self.order(i, n) == 1 and len(self.neighbours[n]) == 1
                for n in self.neighbours[i]) for i in scope):
            return ''                       # the name of a diacid does not tell which end is the acyl group
        Chem = self.Chem
        graph = Chem.RWMol(self.mol)
        cap = Chem.Atom(8)
        cap.SetNumExplicitHs(1)
        cap.SetNoImplicit(True)
        graph.ReplaceAtom(parent, cap)
        index = {}
        for i in sorted(set(range(self.mol.GetNumAtoms())) - scope - {parent}, reverse=True):
            graph.RemoveAtom(i)
        for new, old in enumerate(sorted(scope | {parent})):
            index[new] = old
        acid = graph.GetMol()
        try:
            Chem.SanitizeMol(acid)
            labels = _configuration(acid, Chem)
        except (Declined, ValueError, RuntimeError):
            return ''
        # The hydroxy group must not change the descriptors of the ion.
        if {frozenset(index[i] for i in unit): label for unit, label in labels.items()} != {
                unit: label for unit, label in self.labels.items() if unit <= scope}:
            return ''
        name = _engine_name(acid)
        for ending, acyl in _ACID_TO_ACYL:
            if name.endswith(ending):
                stem = name[:-len(ending)]
                return '' if stem.endswith(('di', 'tri', 'tetra')) else stem + acyl
        return ''

    def _neutral_prefix(self, scope, start, parent):
        from .component_mapping import mapped_branch
        from .centre_operations import _engine_name
        order = self.order(start, parent)
        acyl = self._acyl_carbon(start) and any(
            m != parent and self.order(start, m) > 1 and self.z(m) != 6
            for m in self.neighbours[start])
        if self.z(start) == 6 and start not in self.ring_atoms and not acyl:
            root = (start, order, parent)
            rows = [self.render(c, root) for c in self.chain_candidates(scope, root)]
            if rows:
                text = min(rows)[1]
                return {'2-methylpropan-2-yl': 'tert-butyl'}.get(text, text)
        if acyl and order == 1 and not any(
                self.z(n) in (7, 8) and self.order(start, n) == 1 for n in self.neighbours[start]
                if n != parent):
            text = _engine_name(self._fragment(scope, start, None)[0])
            if text.endswith('yl') and not _REPLACEMENT.search(text):
                return _preferred_prefix(text)
        if self.z(start) in (16, 34) and order == 1 and start not in self.ring_atoms:
            far = [n for n in self.neighbours[start] if n != parent]
            if len(far) == 1 and self.z(far[0]) == 6 and not self._acyl_carbon(far[0]):
                return (_enclose_if_needed(self.prefix(far[0], start), True)
                        + _HYDRIDE[self.z(start)][:-1] + 'yl')
        for i in scope:
            double = [n for n in self.neighbours[i] if self.order(i, n) == 2]
            if self.z(i) in (14, 32, 50) and double or self.z(i) in (15, 33) and double and any(
                    self.z(n) in (7, 16, 34, 52) for n in self.neighbours[i]):
                raise Declined      # these acyl prefixes are not covered
        fragment, index = self._fragment(scope, start, parent)
        text, atoms = mapped_branch(fragment, self.Chem, index[start], index[parent])
        if not text or atoms != frozenset(index[i] for i in scope):
            if self.order(start, parent) != 1 or self.z(start) not in (5, 6, 14, 15, 16, 32, 50):
                raise Declined
            radical = self._fragment(scope, start, None)[0]
            text = _engine_name(radical)
            if not text.endswith('yl'):
                raise Declined
        if _REPLACEMENT.search(text):
            raise Declined
        return _preferred_prefix(text)

    def _fragment(self, scope, start, parent):
        """The substituent alone, on a carbon standing for its parent, or
        with a free valence when no parent is given."""
        Chem = self.Chem
        graph, index = Chem.RWMol(), {}
        if parent is not None:
            order = self.order(start, parent)
            cap = Chem.Atom(6)
            cap.SetNumExplicitHs(4 - order)
            cap.SetNoImplicit(True)
            index[parent] = graph.AddAtom(cap)
        for i in sorted(scope):
            source = self.mol.GetAtomWithIdx(i)
            atom = Chem.Atom(source.GetAtomicNum())
            atom.SetFormalCharge(source.GetFormalCharge())
            atom.SetNumExplicitHs(source.GetTotalNumHs())
            atom.SetNoImplicit(True)
            if parent is None and i == start:
                atom.SetNumRadicalElectrons(1)
            index[i] = graph.AddAtom(atom)
        for bond in self.kek.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a in index and b in index:
                graph.AddBond(index[a], index[b], bond.GetBondType())
        out = graph.GetMol()
        try:
            Chem.SanitizeMol(out)
        except (ValueError, RuntimeError):
            raise Declined from None
        return out, index

    def _ionic_prefix(self, scope, start, parent, order, inside):
        number, centre = self.z(start), self.centres.get(start)
        if centre is not None and len(scope) == 1 and order == 1 and number in (8, 16, 34, 52):
            if centre.ide == 1 and not centre.yl:
                return {8: 'oxido', 16: 'sulfido', 34: 'selenido', 52: 'tellurido'}[number]
            if centre.yl == 1 and not centre.ide and not centre.ium and number != 52:
                return 'ylo' + _HYDRIDE[number][:-1] + 'yl'
        acid = self.anionic_acid(start, parent) if start not in self.ring_atoms else None
        if acid is not None and acid[0] == 'carboximidate':
            raise Declined
        if acid is not None:
            return {'carboxylate': 'carboxylato', 'sulfonate': 'sulfonato'}[acid[0]]
        if centre is None and start not in self.ring_atoms:
            if number in (8, 16) and order == 1 and len(self.neighbours[start]) == 2:
                far = next(n for n in self.neighbours[start] if n != parent)
                if self.z(far) != 6:
                    raise Declined
                inner = self.prefix(far, start)
                if number == 16:
                    return _enclose_if_needed(inner, True) + 'sulfanyl'
                if re.search(r'(?:meth|eth|prop|but|phen)yl$', inner) and not inner.endswith('methanyl'):
                    return inner[:-2] + 'oxy'
                return _enclose_if_needed(inner, True) + 'oxy'
            if self._acyl_carbon(start):
                return self._radical_acyl_prefix(scope, start, parent, inside)
            if number not in (5, 6, 14, 15, 32, 33, 50):
                raise Declined
        if centre is not None and centre.yl:
            if number not in (6, 14, 32, 50):
                raise Declined
        if (centre is not None and number == 7 and start not in self.ring_atoms
                and centre.ium and not centre.yl and inside == {start} and order < 3):
            if any(self._acyl_carbon(n) for n in self.neighbours[start] if n != parent):
                raise Declined
            key = frozenset(scope), start, order       # every numbering of the parent asks for it again
            if key not in self.ammonium:
                self.ammonium[key] = self._ammonium_prefix(scope, start, order)
            text = self.ammonium[key]
            if text:
                return text
        if any(self.centres[i].ide and self.z(i) == 8 and centre is not None and centre.ium
               and number in (16, 34, 52) for i in self.neighbours[start] if i in self.centres):
            raise Declined
        root = (start, order, parent)
        rows = []
        for candidate in self.candidates(scope, root):
            rows.append(self.render(candidate, root))
            for ring, other in self.alternatives:
                if ring <= candidate.atoms:
                    rows += other._rows(scope, root, candidate.atoms, 0)
        if not rows:
            raise Declined
        return min(rows)[1]

    def _ammonium_prefix(self, scope, start, order):
        """aminiumyl and iminiumyl prefixes from the amine or imine cation
        (P-73.6, P-74.1.2), also when every ligand is methyl."""
        from .centre_operations import _engine_name
        parent_side = [n for n in self.neighbours[start] if n in scope]
        if order == 1 and not parent_side:
            return 'azaniumyl'
        if any(self.z(n) != 6 for n in parent_side):
            return None
        fragment, index = self._fragment(scope, start, None)
        atom = fragment.GetAtomWithIdx(index[start])
        atom.SetNumRadicalElectrons(0)
        atom.SetNumExplicitHs(self.hydrogens(start) + order)
        text = _engine_name(fragment)
        if not re.search(r'(?:aminium|iminium|nitrilium|azanium|anilinium)$', text):
            return None
        return text + _YL[order]

    def _radical_acyl_prefix(self, scope, start, parent, inside):
        """Acyl groups whose only other centres are radical (ylo prefixes)."""
        others = [m for m in self.neighbours[start] if m != parent]
        chain = [m for m in others if self.order(start, m) == 1]
        if (len(others) != 2 or len(chain) != 1 or self.z(chain[0]) != 6
                or any(self.z(m) != 8 for m in others if self.order(start, m) == 2)
                or any(self.z(a) == 53 for a in scope)):
            raise Declined
        # One radical centre is marked by an iodine atom, whose prefix takes
        # the same locant as ylo; no other prefix may be cited beside it.
        if len(inside) != 1:
            raise Declined
        radical = next(iter(inside))
        centre = self.centres[radical]
        if centre.yl != 1 or centre.ide or centre.ium or centre.ylium:
            raise Declined
        host, keep, label = radical, set(scope), 'ylo'
        if self.z(radical) == 8 and len(self.neighbours[radical]) == 1:
            host, label = self.neighbours[radical][0], '(ylooxidanyl)'
            keep.discard(radical)
            if self.order(host, radical) != 1:
                raise Declined
        elif self.z(radical) != 6:
            raise Declined
        Chem = self.Chem
        from .centre_operations import _engine_name
        fragment, index = self._fragment(keep, start, None)
        graph = Chem.RWMol(fragment)
        atom = graph.GetAtomWithIdx(index[host])
        atom.SetNumRadicalElectrons(0)
        iodine = graph.AddAtom(Chem.Atom(53))
        graph.AddBond(index[host], iodine, Chem.BondType.SINGLE)
        probe = graph.GetMol()
        try:
            Chem.SanitizeMol(probe)
        except (ValueError, RuntimeError):
            raise Declined from None
        text = _engine_name(probe)
        if not re.fullmatch(r'\(?\d+-iodo[a-z]+\)?', text or ''):
            raise Declined
        return text.strip('()').replace('iodo', label)


# ---------------------------------------------------------------- text


def _unsaturated(root, enes, ynes, implicit):
    if not enes and not ynes:
        return root + 'ane'
    out = root
    parts = []
    for where, word in ((enes, 'en'), (ynes, 'yn')):
        if where:
            parts.append((('' if implicit else '-' + ','.join(map(str, where)) + '-')
                          + _COUNT.get(len(where), '') + word, len(where)))
    if parts[0][1] > 1:
        out += 'a'
    return out + ''.join(p for p, _ in parts) + 'e'


# P-25.2.1, Table 2.8: retained names of the phosphorus and arsenic bicycles.
_RETAINED_BENZO = {
    ('1', 'phosphole'): 'phosphindole', ('2', 'phosphole'): 'isophosphindole',
    ('1', 'arsole'): 'arsindole', ('2', 'arsole'): 'isoarsindole',
    ('1', 'phosphinine'): 'phosphinoline', ('2', 'phosphinine'): 'isophosphinoline',
    ('1', 'arsinine'): 'arsinoline', ('2', 'arsinine'): 'isoarsinoline',
}


def _hantzsch_widman(numbers, saturated):
    """P-22.2.2 names for rings with elements beyond O, S, Se, Te, N."""
    hetero = [n for n in numbers if n != 6]
    size, last = len(numbers), max(hetero, key=list(_A_TERMS).index)
    if 7 in hetero and size in (3, 4, 5):
        stem = {3: ('irene', 'iridine'), 4: ('ete', 'etidine'), 5: ('ole', 'olidine')}[size]
    elif size == 6:
        stem = {8: ('ine', 'ane'), 16: ('ine', 'ane'), 34: ('ine', 'ane'), 52: ('ine', 'ane'),
                83: ('ine', 'ane'), 7: ('ine', 'inane'), 14: ('ine', 'inane'), 32: ('ine', 'inane'),
                50: ('ine', 'inane'), 82: ('ine', 'inane')}.get(last, ('inine', 'inane'))
    else:
        stem = {3: ('irene', 'irane'), 4: ('ete', 'etane'), 5: ('ole', 'olane'),
                7: ('epine', 'epane'), 8: ('ocine', 'ocane'), 9: ('onine', 'onane'),
                10: ('ecine', 'ecane')}[size]
    words, where = [], []
    for number, term in _A_TERMS.items():
        places = [i + 1 for i, n in enumerate(numbers) if n == number]
        if places:
            words.append(_COUNT.get(len(places), '') + term)
            where += places
    text = ''
    for word, following in zip(words, words[1:] + [stem[int(saturated)]]):
        text += word[:-1] if following[0] in 'aeiou' else word
    text += stem[int(saturated)]
    # A ring of one element alone needs no locants (hexasilinane).
    return (','.join(map(str, where)) + '-' if 1 < len(where) < size or len(words) > 1 else '') + text


def _matching(adjacent):
    """Size of a maximum matching; rings here are small."""
    nodes = sorted(adjacent)
    if len(nodes) > 24:
        raise Declined
    cache = {}

    def best(remaining):
        if len(remaining) < 2:
            return 0
        if remaining in cache:
            return cache[remaining]
        # Match the vertex with fewest choices first.
        node = min(remaining, key=lambda i: (sum(n in remaining for n in adjacent[i]), i))
        rest = remaining - {node}
        choices = [n for n in adjacent[node] if n in remaining]
        if not choices:
            value = best(rest)
        else:
            value = max(1 + best(rest - {n}) for n in choices)
            if value < len(remaining) // 2:
                value = max(value, best(rest))
        cache[remaining] = value
        return value
    return best(frozenset(nodes))


def _maximum_pairs(adjacent):
    """The bonds of one maximum matching, as frozensets."""
    rest = {i: list(near) for i, near in adjacent.items()}
    size, pairs = _matching(rest), set()
    while size:
        for a, b in ((a, b) for a in sorted(rest) for b in rest[a]):
            smaller = {i: [n for n in near if n not in (a, b)]
                       for i, near in rest.items() if i not in (a, b)}
            if _matching(smaller) == size - 1:
                pairs.add(frozenset((a, b)))
                rest, size = smaller, size - 1
                break
        else:
            raise Declined
    return pairs


# Skeletal replacement inside a short acyclic branch is not a preferred prefix.
_REPLACEMENT = re.compile(r'(?:oxa|aza|thia|selena|sila|phospha)'
                          r'(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec)')


def _lambda_name(name, bonding):
    """Attach bonding numbers to the heteroatom locants of a ring name."""
    head = re.match(r'(?:\d+(?:,\d+)*-[a-z]+-?)+', name)
    pending = dict(bonding)

    def mark(match):
        if match.group(0) in pending:
            return f'{match.group(0)}λ{pending.pop(match.group(0))}'
        return match.group(0)
    if head:
        name = re.sub(r'\d+', mark, head.group(0)) + name[head.end():]
    if pending:
        if head:
            raise Declined
        text = ','.join(f'{l}λ{pending[l]}' for l in _loc_list(pending))
        name = text + '-' + name
    return name


_PREFERRED = {'thioxo': 'sulfanylidene', 'selenoxo': 'selanylidene', 'tms': 'trimethylsilyl'}


def _preferred_prefix(text):
    if text.startswith('(') and text.endswith(')') and _balanced(text[1:-1]):
        text = text[1:-1]
    text = _PREFERRED.get(text, text)
    if 'tms' in text or 'thioxo' in text:
        raise Declined
    # A substituted benzene ring cites the locant of its sulfonyl suffix.
    return re.sub(r'(?<=[a-z)])benzenesulf(on|in)yl$', r'benzene-1-sulf\1yl', text)


def _amino_word(text):
    """P-62.2.3, P-62.3.1.2: amino and imino, not azanyl and azanylidene, in preferred prefixes."""
    return re.sub(r'(?<!di)(?<![a-z\d]-)azanyl(idene)?$', lambda m: 'imino' if m[1] else 'amino', text)


def _balanced(text):
    depth = 0
    for char in text:
        depth += (char in '([{') - (char in ')]}')
        if depth < 0:
            return False
    return depth == 0


_STEMS = (r'(?:meth|eth|prop|but|pent|hex|hept|oct|non|dec|undec|dodec|tridec|tetradec|pentadec|'
          r'hexadec|heptadec|octadec|nonadec|(?:(?:hen|do|tri|tetra|penta|hexa|hepta|octa|nona)?(?:cos|triacont|tetracont))|icos|henicos)')
_SIMPLE = re.compile(
    r'ylo|oxo|oxido|sulfido|selenido|tellurido|hydroxy|amino|imino|cyano|isocyano|nitro|azido|'
    r'fluoro|chloro|bromo|iodo|carboxy|sulfo|carboxylato|sulfonato|phenyl|benzyl|acetyl|benzoyl|'
    r'formyl|carbamoyl|carbamimidoyl|acetamido|formamido|benzamido|phosphono|borono|tert-butyl|tert-butoxy|(?:meth|eth|prop|but|phen|pentyl|hexyl)oxy|'
    + _STEMS + r'(?:yl|ylidene|ylidyne|enyl|ynyl|anoyl|anamido)|cyclo' + _STEMS + r'(?:yl|ylidene)|'
    r'(?:az|phosph|ars|stib|sil|bor|sulf|sel|germ|methan)an(?:id|uid|ium)yl|methanidyl|'
    r'oxidaniumyl|(?:phosph|sil|bor|sulf|sel|tell)anyl|(?:sil|germ|stann)yl(?:idene)?|'
    r'(?:sulf|sel|sil)anylidene|hydrazinyl|'
    r'(?:phosph|ars|stib)oro(?:di)?(?:fluor|chlor|brom|iod|cyan|azid|amid)[a-z]*oyl')


_RETAINED = {'phenylmethyl': 'benzyl', 'phenylmethylium': 'benzylium',
             'phenylmethylidene': 'benzylidene'}
_HYDRIDE_PREFIX = re.compile(r'(?:az|phosph|ars|stib|sulf|sel|tell|oxid|bor)an')


def _is_simple(name):
    return bool(_SIMPLE.fullmatch(name))


def _enclose(text):
    # The square brackets of a ring assembly are not nesting marks (P-16.5.2).
    outer = re.sub(r'\[[\d,\u2032\']+-[^\[\]]*\](?=-)', '', text)
    marks = max((2 if c == '[' else 3 if c == '{' else 1 for c in outer if c in '([{'), default=0)
    left, right = {0: '()', 1: '[]', 2: '{}', 3: '()'}[marks if marks < 3 else 3]
    return left + text + right


def _enclose_if_needed(text, compound_only=False):
    return text if _is_simple(text) else _enclose(text)


def cite(prefixes, numbered):
    """Alphabetized prefixes; without locants every later one is enclosed."""
    grouped = {}
    for where, name in prefixes:
        grouped.setdefault(name, []).append(where)
    out = ''
    for name in sorted(grouped, key=prefix_alphabetization_key):
        where, count = _loc_list(grouped[name]), len(grouped[name])
        simple = _is_simple(name)
        if count > 1:
            if simple and _HYDRIDE_PREFIX.match(name):
                simple = False      # disulfanyl and diazanyl are other groups
            multiplier = (_COUNT if simple or _simple_locant_yl_prefix(name) else _BIS).get(count)
            if multiplier is None:
                raise Declined
        else:
            multiplier = ''
        if numbered:
            text = ','.join(where) + '-' + multiplier + (name if simple else _enclose(name))
            out += ('-' if out else '') + text
        else:
            bare = simple and not out
            out += multiplier + (name if bare else _enclose(name))
    return out


# ---------------------------------------------------------------- entry


def neutral_carbon_prefix(mol, Chem, root, host):
    """Prefix of a neutral branch rooted at an acyclic carbon atom, or ''."""
    from .molecule_cache import mol_cache_dict
    cache = mol_cache_dict(mol, 'centre_parents_namer')
    try:
        if 'namer' not in cache:
            cache['namer'] = None
            namer = Namer(mol, Chem)
            cache['namer'] = None if namer.centres else namer
        namer = cache['namer']
        return namer.prefix(root, host) if namer is not None else ''
    except (Declined, KeyError, IndexError):
        return ''


def aminiumyl_prefix(mol, Chem, root, host):
    """P-73.6: the aminiumyl form for a branch with one acyclic
    ammonium centre and no other charge, or ''."""
    from .molecule_cache import mol_cache_dict
    cache = mol_cache_dict(mol, 'aminiumyl_centres')
    if 'atoms' not in cache:
        cache['atoms'] = frozenset(
            a.GetIdx() for a in mol.GetAtoms()
            if a.GetAtomicNum() == 7 and a.GetFormalCharge() == 1 and not a.IsInRing()
            and a.GetTotalValence() == 4 and a.GetDegree() > 1
            and all(b.GetBondTypeAsDouble() == 1 for b in a.GetBonds())
            and all(n.GetAtomicNum() == 6 for n in a.GetNeighbors()))
    if not cache['atoms'] or mol.GetBondBetweenAtoms(root, host).IsInRing():
        return ''
    if (root, host) in cache:
        return cache[root, host]
    from .branch_rules import collect_subtree
    cache[root, host] = ''
    scope = set(collect_subtree(mol, root, host))
    charged = {i for i in scope if mol.GetAtomWithIdx(i).GetFormalCharge()}
    if (len(charged) != 1 or not charged <= cache['atoms'] or host in scope
            or mol.GetBondBetweenAtoms(root, host).GetBondTypeAsDouble() != 1
            or _configured_scope(mol, scope)):
        return ''
    # The parent is stood in for by a methyl group, whatever its own class is.
    branch = Chem.RWMol()
    place = {i: branch.AddAtom(Chem.Atom(mol.GetAtomWithIdx(i))) for i in sorted(scope)}
    stand = branch.AddAtom(Chem.Atom(6))
    for i in scope:
        for bond in mol.GetAtomWithIdx(i).GetBonds():
            j = bond.GetOtherAtomIdx(i)
            if j in scope and i < j:
                branch.AddBond(place[i], place[j], bond.GetBondType())
    branch.AddBond(place[root], stand, Chem.BondType.SINGLE)
    try:
        graph = branch.GetMol()
        Chem.SanitizeMol(graph)
        text = Namer(graph, Chem).prefix(place[root], stand)
    except (Declined, KeyError, IndexError, ValueError, RuntimeError):
        return ''
    cache[root, host] = text if 'aminiumyl' in text else ''
    return cache[root, host]


def _configured_scope(mol, scope):
    return any(int(mol.GetAtomWithIdx(i).GetChiralTag()) for i in scope) or any(
        int(b.GetStereo()) for i in scope for b in mol.GetAtomWithIdx(i).GetBonds())


def mononuclear_onium(mol):
    """P-73.1.1.1: azanium, phosphanium, chloranium and the like, or ''."""
    if mol.GetNumAtoms() != 1:
        return ''
    atom = mol.GetAtomWithIdx(0)
    number = atom.GetAtomicNum()
    if (number == 6 or number not in _HYDRIDE or atom.GetFormalCharge() != 1 or atom.GetIsotope()
            or atom.GetNumRadicalElectrons() or atom.GetTotalNumHs() != _VALENCE[number] + 1):
        return ''
    return _HYDRIDE[number][:-1] + 'ium'


def centre_parent_name(mol, Chem):
    """Cumulative-suffix name of an ion, zwitterion or radical, or ''."""
    if mol.GetNumAtoms() > MAX_ATOMS:
        return ''
    try:
        namer = Namer(mol, Chem)
        if not namer.centres:
            return ''
        return namer.name()
    except (Declined, KeyError, IndexError):
        return ''
