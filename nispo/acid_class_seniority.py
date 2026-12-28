"""P-42 choice of the senior acid, and the name built on it.

A molecule can carry several acids that take no carbon suffix: carbonic acid
(class 7b), substituted noncarbon acids such as phosphonic acid (7c), and the
acids that appear only as esters, such as phosphoric, sulfuric and nitric acid
(7d, 7e). This module reads each of them from the graph, ranks them with the
criteria of P-42.2 to P-42.5, and names the molecule on the senior one. The
others become prefixes through the ordinary branch writer.

A site without organyl groups on its oxygen atoms is an acid (P-41 class 7); one
that has such groups is an ester (class 9), also when it keeps an acidic hydrogen
(P-67.1.3.2), so the first always precedes the second. A hydrogen carbonate is
still ranked with the acids. The decision is declined whenever some other acid,
a charge, or an unread group could change that comparison.
"""

import re
from dataclasses import dataclass
from itertools import combinations

from .analogue_configuration import mark_origins, with_original_descriptors
from .branch_rules import collect_subtree
from .component_mapping import mapped_general_branch
from .configuration_census import cites_configuration, configured
from .constants import MULT
from .formatting import (COMPLEX_MULT, _is_composite_substituent_name, enclose_name_unit,
                         format_prefixes, multiply_component, prefix_alphabetization_key)
from .monobasic_oxoacid_seniority import monobasic_oxoacid_key
from .naming_methods import MethodDecision

RULE = 'P-42.2/P-42.3/P-42.4/P-42.5/P-65.6.3.2/P-67.1.3.2'

# (element, oxo count, direct substituents, acid oxygens): acid stem, and the
# formal state used by criterion (f).
_SUBSTITUTED = {
    (15, 1, 1, 2): ('phosphon', 5), (15, 1, 2, 1): ('phosphin', 5),
    (15, 0, 1, 2): ('phosphon', 3), (15, 0, 2, 1): ('phosphin', 3),
    (33, 1, 1, 2): ('arson', 5), (33, 1, 2, 1): ('arsin', 5),
    (33, 0, 1, 2): ('arson', 3), (33, 0, 2, 1): ('arsin', 3),
    (51, 1, 1, 2): ('stibon', 5), (51, 1, 2, 1): ('stibin', 5),
    (51, 0, 1, 2): ('stibon', 3), (51, 0, 2, 1): ('stibin', 3),
    (5, 0, 1, 2): ('boron', 3), (5, 0, 2, 1): ('borin', 3),
}
_ESTER_ONLY = {
    (15, 1, 3): ('phosphate', 5), (15, 0, 3): ('phosphite', 3),
    (33, 1, 3): ('arsorate', 5), (33, 0, 3): ('arsorite', 3),
    (14, 0, 4): ('silicate', 4), (5, 0, 3): ('borate', 3),
    (16, 2, 2): ('sulfate', 6), (16, 1, 2): ('sulfite', 4),
    (34, 2, 2): ('selenate', 6), (34, 1, 2): ('selenite', 4),
    (52, 2, 2): ('tellurate', 6), (52, 1, 2): ('tellurite', 4),
}
_HALATES = {
    17: ('hypochlorite', 'chlorite', 'chlorate', 'perchlorate'),
    35: ('hypobromite', 'bromite', 'bromate', 'perbromate'),
    53: ('hypoiodite', 'iodite', 'iodate', 'periodate'),
}
_SUBSTITUTED_ORDER = (7, 15, 33, 51, 5)
_ESTER_ORDER = (15, 33, 14, 5, 16, 34, 52)
_CENTRES = frozenset({5, 7, 14, 15, 16, 17, 33, 34, 35, 51, 52, 53})
# A lone site of one of these kinds has no writer of its own elsewhere.
_LONE_KINDS = frozenset({
    'carbonate', 'sulfite', 'arsorate', 'arsorite', 'selenate', 'selenite', 'diphosphate',
    'triphosphate', 'diphosphonate', 'azonate', 'azinate',
})
_SULFONIC_PREFIX = re.compile(r'sulfo(?!oxy|nyl|no|nam)|hydroxysulfonyl')
_HYDROGEN = {0: (), 1: ('hydrogen',), 2: ('dihydrogen',), 3: ('trihydrogen',),
             4: ('tetrahydrogen',)}


@dataclass(frozen=True, slots=True)
class AcidSite:
    centres: tuple[int, ...]
    atoms: frozenset[int]              # centres, oxo, OH and bridging oxygens
    ester: str                         # '... phosphonate' form
    acid: str                          # '... phosphonic acid', or '' without one
    key: tuple                         # P-42 rank; lower is senior
    hydroxyls: int
    organyls: tuple[tuple[int, int], ...]     # (ester oxygen, carbon root)
    substituents: tuple[tuple[int, int], ...]  # (centre, carbon root)

    @property
    def rank(self):
        acid = self.hydroxyls and (not self.organyls or self.ester == 'carbonate')
        return (0 if acid else 1, *self.key, 0 if self.hydroxyls else 1)


def _order(mol, a, b):
    return mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble()


def _acyl_like(mol, carbon, link):
    return any(b.GetBondTypeAsDouble() >= 2 and b.GetOtherAtomIdx(carbon) != link
               and b.GetOtherAtom(mol.GetAtomWithIdx(carbon)).GetAtomicNum() != 6
               and not b.GetIsAromatic()
               for b in mol.GetAtomWithIdx(carbon).GetBonds())


def _ligands(mol, atom):
    """Split a centre's neighbours into oxo, OH, ester, bridge and carbon."""
    centre = atom.GetIdx()
    oxo, hydroxyl, ester, bridge, carbon = [], [], [], [], []
    for neighbor in atom.GetNeighbors():
        idx, order = neighbor.GetIdx(), _order(mol, centre, neighbor.GetIdx())
        number, charge = neighbor.GetAtomicNum(), neighbor.GetFormalCharge()
        if number == 6 and order == 1:
            carbon.append(idx)
        elif number != 8 or neighbor.IsInRing():
            return None
        elif neighbor.GetDegree() == 1:
            if order == 2 and not charge or order == 1 and charge == -1:
                oxo.append(idx)
            elif order == 1 and not charge and neighbor.GetTotalNumHs() == 1:
                hydroxyl.append(idx)
            else:
                return None
        else:
            if order != 1 or charge or neighbor.GetDegree() != 2:
                return None
            other = next(n for n in neighbor.GetNeighbors() if n.GetIdx() != centre)
            if other.GetAtomicNum() == 6:
                if _acyl_like(mol, other.GetIdx(), idx):
                    return None  # an anhydride, not an ester
                ester.append((idx, other.GetIdx()))
            else:
                bridge.append((idx, other.GetIdx()))
    return oxo, hydroxyl, ester, bridge, carbon


def _is_plain_centre(atom):
    return not (atom.IsInRing() or atom.GetIsotope() or atom.GetNumRadicalElectrons())


def _carbon_site(mol, atom):
    """Carbonic and cyanic acid (P-42.2)."""
    centre = atom.GetIdx()
    if not _is_plain_centre(atom) or atom.GetFormalCharge():
        return None
    if atom.GetDegree() == 2:
        nitrogen = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 7
                    and n.GetDegree() == 1 and _order(mol, centre, n.GetIdx()) == 3]
        oxygen = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 8
                  and n.GetDegree() == 2]
        if len(nitrogen) != 1 or len(oxygen) != 1:
            return None
        root = next(n for n in oxygen[0].GetNeighbors() if n.GetIdx() != centre)
        if root.GetAtomicNum() != 6 or _acyl_like(mol, root.GetIdx(), oxygen[0].GetIdx()):
            return None
        return AcidSite((centre,), frozenset({centre, nitrogen[0].GetIdx(), oxygen[0].GetIdx()}),
                        'cyanate', '', (1, 1), 0, ((oxygen[0].GetIdx(), root.GetIdx()),), ())
    found = _ligands(mol, atom)
    if found is None:
        return None
    oxo, hydroxyl, ester, bridge, carbon = found
    if carbon or bridge or len(oxo) != 1 or len(hydroxyl) + len(ester) != 2 or not ester:
        return None
    return AcidSite((centre,), frozenset({centre, *oxo, *hydroxyl, *(o for o, _ in ester)}),
                    'carbonate', '', (1, 0), len(hydroxyl), tuple(ester), ())


def _nitrogen_kind(oxo, sites, carbon, atom):
    """(ester form, acid form, key) for the oxoacids of nitrogen."""
    charge, shape = atom.GetFormalCharge(), (len(oxo), sites, len(carbon))
    if charge == 1 and shape == (2, 1, 0) or charge == 0 and shape == (1, 1, 0):
        key = monobasic_oxoacid_key(7, len(oxo))
        return ('nitrate' if charge else 'nitrite'), '', (4, *key)
    if charge == 1 and shape in {(1, 2, 1), (1, 1, 2)}:
        stem = 'azon' if len(carbon) == 1 else 'azin'
        return stem + 'ate', stem + 'ic acid', (2, 0, -1, -sites, -5)
    return None


def _halogen_site(mol, atom):
    centre = atom.GetIdx()
    found = _ligands(mol, atom)
    if found is None:
        return None
    oxo, hydroxyl, ester, bridge, carbon = found
    if (hydroxyl or bridge or carbon or len(ester) != 1 or len(oxo) > 3
            or atom.GetFormalCharge() != sum(
                mol.GetAtomWithIdx(i).GetFormalCharge() == -1 for i in oxo)):
        return None
    key = monobasic_oxoacid_key(atom.GetAtomicNum(), len(oxo))
    return AcidSite((centre,), frozenset({centre, *oxo, ester[0][0]}),
                    _HALATES[atom.GetAtomicNum()][len(oxo)], '', (4, *key), 0, tuple(ester), ())


def _condensed_site(mol, first):
    """Linear di- and triphosphoric acids, and diphosphonic acid (P-67.2)."""
    path, seen, parts = [first.GetIdx()], {first.GetIdx()}, {}
    pending = [first.GetIdx()]
    edges, bridges = {}, set()
    while pending:
        centre = pending.pop()
        atom = mol.GetAtomWithIdx(centre)
        if atom.GetAtomicNum() != 15 or not _is_plain_centre(atom) or atom.GetFormalCharge():
            return None
        found = _ligands(mol, atom)
        if found is None or len(found[0]) != 1 or not found[3]:
            return None
        parts[centre] = found
        edges[centre] = [other for _, other in found[3]]
        for oxygen, other in found[3]:
            bridges.add(oxygen)
            if other not in seen:
                seen.add(other)
                pending.append(other)
    count = len(parts)
    if count not in {2, 3} or sorted(len(e) for e in edges.values()) != sorted(
            [1, 1] + [2] * (count - 2)):
        return None
    esters = [row for found in parts.values() for row in found[2]]
    carbons = [(centre, c) for centre, found in parts.items() for c in found[4]]
    hydroxyls = [o for found in parts.values() for o in found[1]]
    hydrogens = {c: mol.GetAtomWithIdx(c).GetTotalNumHs() for c in parts}
    # Two substituents of either sort would need the centre locants.
    if len(esters) + len(carbons) != 1:
        return None
    atoms = frozenset({*parts, *bridges, *hydroxyls, *(o for o, _ in esters),
                       *(o for found in parts.values() for o in found[0])})
    path = tuple(sorted(parts))
    if not carbons and not any(hydrogens.values()):
        centre = next(c for c, found in parts.items() if found[2])
        if len(edges[centre]) != 1:
            return None
        return AcidSite(path, atoms, MULT[count] + 'phosphate', '',
                        (3, 0, -count, -5), len(hydroxyls), tuple(esters), ())
    if count == 2 and carbons and not esters and all(
            len(parts[c][4]) + hydrogens[c] == 1 for c in parts):
        return AcidSite(path, atoms, 'diphosphonate', 'diphosphonic acid',
                        (2, 1, -count, -len(hydroxyls), -5), len(hydroxyls), (), tuple(carbons))
    return None


def _site(mol, atom):
    number, centre = atom.GetAtomicNum(), atom.GetIdx()
    if number == 6:
        return _carbon_site(mol, atom)
    if number not in _CENTRES or not _is_plain_centre(atom):
        return None
    if number in _HALATES:
        return _halogen_site(mol, atom)
    found = _ligands(mol, atom)
    if found is None:
        return None
    oxo, hydroxyl, ester, bridge, carbon = found
    if bridge:
        return _condensed_site(mol, atom)
    sites = len(hydroxyl) + len(ester)
    if not sites:
        return None
    if number == 7:
        kind = _nitrogen_kind(oxo, sites, carbon, atom)
        if kind is None:
            return None
        ester_form, acid_form, key = kind
    else:
        if atom.GetFormalCharge() or any(mol.GetAtomWithIdx(i).GetFormalCharge() for i in oxo):
            return None
        substituents = len(carbon) + atom.GetTotalNumHs()
        plain = _ESTER_ONLY.get((number, len(oxo), sites)) if not substituents else None
        organyl = _SUBSTITUTED.get((number, len(oxo), substituents, sites))
        if plain is not None:
            ester_form, state = plain
            acid_form, key = '', (3, _ESTER_ORDER.index(number), -1, -state)
        elif organyl is not None:
            stem, state = organyl
            higher = state == 5 or number == 5
            ester_form = stem + ('ate' if higher else 'ite')
            acid_form = stem + ('ic acid' if higher else 'ous acid')
            key = (2, _SUBSTITUTED_ORDER.index(number), -1, -sites, -state)
        else:
            return None
    if not ester and not carbon:
        return None
    return AcidSite((centre,), frozenset({centre, *oxo, *hydroxyl, *(o for o, _ in ester)}),
                    ester_form, acid_form, key, len(hydroxyl), tuple(ester),
                    tuple((centre, c) for c in carbon))


def _nitro_charges(mol):
    """Atoms of C-nitro groups, whose charges cancel within a prefix."""
    atoms = set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 7 and atom.GetFormalCharge() == 1 and atom.GetDegree() == 3:
            oxygens = [n for n in atom.GetNeighbors()
                       if n.GetAtomicNum() == 8 and n.GetDegree() == 1]
            if (len(oxygens) == 2 and not any(o.GetTotalNumHs() for o in oxygens)
                    and any(n.GetAtomicNum() == 6 for n in atom.GetNeighbors())):
                atoms.update({atom.GetIdx(), *(o.GetIdx() for o in oxygens)})
    return atoms


def _unread_group(mol, owned):
    """(another acid is present, another ester or anhydride is present)."""
    acid = ester = False
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if idx in owned or atom.GetAtomicNum() not in {8, 16, 34, 52} or atom.GetIsAromatic():
            continue
        polar = [n for n in atom.GetNeighbors()
                 if n.GetAtomicNum() != 6 or _acyl_like(mol, n.GetIdx(), idx)]
        if not polar or any(_order(mol, idx, n.GetIdx()) != 1 for n in atom.GetNeighbors()):
            continue
        if atom.GetTotalNumHs():
            acid = True
        elif atom.GetDegree() == 2:
            ester = True
    return acid, ester


def _multivalent_prefix(mol, Chem, cuts):
    """Name the unit that joins identical acids, as in propane-1,2-diyl.

    ``cuts`` holds (first atom of the acid, carbon it is attached to). The unit
    takes the parent and lowest locants that a suffix group on the same carbon
    atoms would take, so it is read from the polysulfonic acid built there.
    """
    from .centre_operations import _engine_name

    carbons = {carbon for _, carbon in cuts}
    copy, removed = Chem.RWMol(mol), set()
    mark_origins(copy)
    for link, carbon in cuts:
        branch = collect_subtree(mol, link, carbon)
        if carbons & set(branch):
            return ''
        removed.update(branch)
        sulfur = copy.AddAtom(Chem.Atom(16))
        copy.AddBond(carbon, sulfur, Chem.BondType.SINGLE)
        for order in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            copy.AddBond(sulfur, copy.AddAtom(Chem.Atom(8)), order)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    unit = copy.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        return ''
    unit = with_original_descriptors(mol, unit, Chem)
    if unit is None:
        return ''
    return multivalent_text(_engine_name(unit), len(cuts))


def multivalent_text(name, count):
    """The group with ``count`` free valences read from the name of a polysulfonic acid, or ''."""
    ending = MULT.get(count, '') + 'sulfonic acid'
    locant = r"\d+(?:\^\d+)?[a-z]?['\u2032]*"
    # P-31.1.4.3.4: added hydrogen follows the locants of the free valences, purine-1,9(6H)-diyl.
    added = rf"\({locant}H(?:,{locant}H)*\)"
    match = re.search(rf"(?:-({locant}(?:,{locant})*)({added})?-|-?)" + ending + '$', name)
    if match is None or _SULFONIC_PREFIX.search(name[:match.start()]):
        return ''
    stem, locants = name[:match.start()], match.group(1) or ''
    if stem.endswith('methane') and count == 2:
        from .acyl_chain_prefixes import one_carbon_spelling
        return one_carbon_spelling(stem[:-len('methane')] + 'methylene')
    if not locants or len(locants.split(',')) != count:
        return ''
    if stem.endswith('benzene') and count == 2:
        head = stem[:-len('benzene')]
        return head + ('-' if head else '') + locants + '-phenylene'
    return f'{stem}-{locants}{match.group(2) or ""}-{MULT[count]}yl'


def _multiplied_name(mol, Chem, sites):
    """One senior acid present several times on the same carbon unit."""
    first = sites[0]
    if (any((s.acid, s.ester, s.hydroxyls) != (first.acid, first.ester, first.hydroxyls)
            or len(s.organyls) + len(s.substituents) != 1 for s in sites)):
        return ''
    cuts = [(s.organyls or s.substituents)[0] for s in sites]
    # P-44.1.1: the joining unit carries as many of the acids as one parent
    # can; any that are left stay in its prefixes.
    unit = ''
    for count in range(len(sites), 1, -1):
        units = {_multivalent_prefix(mol, Chem, chosen) for chosen in combinations(cuts, count)}
        units.discard('')
        if len(units) == 1:
            unit = units.pop()
        if unit or units or len(sites) > 6:
            break
    if not unit:
        return ''
    if first.substituents:
        head = unit if unit == 'methylene' or re.fullmatch(r'[a-z]+-[\d,]+-[a-z]+', unit) else (
            enclose_name_unit(unit))
        return f'{head}{COMPLEX_MULT[count]}({first.acid})' if count in COMPLEX_MULT else ''
    words = ' '.join([*_HYDROGEN[first.hydroxyls], first.ester])
    if ' ' in words or first.ester.startswith(('di', 'tri')):
        if count not in COMPLEX_MULT:
            return ''
        return f'{unit} {COMPLEX_MULT[count]}({words})'
    return f'{unit} {MULT[count]}{words}'


def _single_name(mol, Chem, site):
    rows = []
    for link, root in (*site.organyls, *site.substituents):
        atoms = frozenset(collect_subtree(mol, root, link))
        text, owned = mapped_general_branch(mol, Chem, root, link)
        if not text or ' ' in text or frozenset(owned) != atoms or atoms & site.atoms:
            return ''
        rows.append((text, atoms))
    covered = set(site.atoms).union(*(atoms for _, atoms in rows))
    if len(covered) != mol.GetNumHeavyAtoms() or (
            sum(len(atoms) for _, atoms in rows) + len(site.atoms) != len(covered)):
        return ''
    words = {}
    for text, _ in rows[:len(site.organyls)]:
        words[text] = words.get(text, 0) + 1
    organyls = [text if count == 1 else multiply_component(
        text, count, nature='compound' if _is_composite_substituent_name(text) else None)
        for text, count in sorted(words.items(),
                                  key=lambda row: prefix_alphabetization_key(row[0]))]
    if not all(organyls):
        return ''
    prefix = format_prefixes([('', text) for text, _ in rows[len(site.organyls):]],
                             omit_locants=True, hierarchical_enclosures=True,
                             separate_unlocanted=True)
    if not organyls:
        return prefix + site.acid if site.acid else ''
    return ' '.join([*organyls, *_HYDROGEN[site.hydroxyls], prefix + site.ester])


def acid_class_decision(mol, Chem):
    """Name ``mol`` on its senior P-42 acid, or decline with ``None``."""
    if (mol.GetNumHeavyAtoms() > 128 or mol.GetStereoGroups()
            or any(a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery()
                   for a in mol.GetAtoms())):
        return None
    sites, owned = [], set()
    for atom in mol.GetAtoms():
        if atom.GetIdx() in owned or atom.GetAtomicNum() != 6 and atom.GetAtomicNum() not in _CENTRES:
            continue
        site = _site(mol, atom)
        if site is not None:
            sites.append(site)
            owned.update(site.atoms)
    if not sites or len(Chem.GetMolFrags(mol)) != 1:
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - owned - _nitro_charges(mol):
        return None
    rank = min(site.rank for site in sites)
    senior = [site for site in sites if site.rank == rank]
    other_acid, other_ester = _unread_group(mol, owned)
    if other_acid or other_ester and rank[0]:
        return None
    # P-41/P-67.1.3.2: an ester of nitric or nitrous acid is senior to amides,
    # nitriles, ketones, alcohols and amines.
    if len(sites) == 1 and senior[0].ester not in {'nitrate', 'nitrite'} and (not senior[0].hydroxyls or not (senior[0].ester in _LONE_KINDS or other_ester and (
            not senior[0].substituents or senior[0].acid.startswith('bor')))):
        return None  # a lone acid with an established writer
    if len(senior) == len(sites) > 1 and senior[0].acid:
        return None  # multiplied substituted acids already have a full writer
    name = (_single_name(mol, Chem, senior[0]) if len(senior) == 1
            else _multiplied_name(mol, Chem, senior))
    if not name or len(senior) > 1 and configured(mol) and not cites_configuration(mol, Chem, name):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class' if ' acid' not in name else 'substitutive',
                          frozenset(c for site in senior for c in site.centres), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))
