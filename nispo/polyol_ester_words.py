"""Esters of one polyol with unlike acids, with configuration or on any ring system.

P-65.6.3.3.3.2: the organyl group with two or more of the ester groups is cited
as a multivalent group, and every acid as an anion with its own locant:
propane-1,2,3-triyl 1,2-diacetate 3-propanoate. P-65.6.3.3.4.2: ester groups on
other parents are acyloxy prefixes, and the senior acid (P-41, P-44, P-45.2) is
the one that is cited as an anion.

The multivalent group takes the parent and numbering of the polysulfonic acid
with the same free valences, because that suffix is senior to every group that
can stand beside an ester.
"""
from __future__ import annotations

import re
from itertools import combinations

from .constants import MULT, ROOTS
from .formatting import COMPLEX_MULT, enclose_name_unit, prefix_alphabetization_key
from .naming_methods import MethodDecision

RULE = 'P-65.6.3.3.3.2/P-65.6.3.3.4.2'
_LOCANT = r"\d+[a-z]?(?:\^\d+)?['′]*"


def partial_ester_atoms(mol):
    """Atoms of the neutral partial esters of phosphoric, sulfuric and like acids (P-67.1.3.2, P-67.2.5.2).

    A condensed acid counts as a whole when one of its centres bears an organyl group."""
    from .modified_acid_names import order

    centres = {a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() in {5, 14, 15, 16, 33, 34} and not a.IsInRing()
               and (a.GetAtomicNum() not in {16, 34} or any(n.GetAtomicNum() == 8 and order(mol, a.GetIdx(), n.GetIdx()) == 2 for n in a.GetNeighbors()))}
    atoms = set()
    while centres:
        pending, residue, organyl, acidic, known = [centres.pop()], set(), False, False, True
        while pending:
            centre = mol.GetAtomWithIdx(pending.pop())
            residue.add(centre.GetIdx())
            for link in centre.GetNeighbors():
                if link.GetAtomicNum() == 6:
                    continue
                residue.add(link.GetIdx())
                known &= link.GetAtomicNum() in {7, 8, 16} and not link.GetFormalCharge()
                if order(mol, centre.GetIdx(), link.GetIdx()) == 2 or link.GetAtomicNum() == 7:
                    continue
                beyond = [n for n in link.GetNeighbors() if n.GetIdx() != centre.GetIdx()]
                acidic |= not beyond
                for other in beyond:
                    if other.GetIdx() in centres:
                        centres.remove(other.GetIdx())
                        pending.append(other.GetIdx())
                    elif other.GetIdx() not in residue:
                        oxime = other.GetAtomicNum() == 7 and any(
                            n.GetAtomicNum() == 6 and order(mol, other.GetIdx(), n.GetIdx()) == 2 for n in other.GetNeighbors())
                        organyl |= oxime or other.GetAtomicNum() == 6
                        known &= oxime or other.GetAtomicNum() == 6 and not any(
                            order(mol, other.GetIdx(), n.GetIdx()) == 2 and n.GetAtomicNum() != 6
                            for n in other.GetNeighbors())          # not an anhydride
        if organyl and acidic and known:
            atoms |= residue
    return atoms


def junior_esters(mol):
    """Atoms of ester groups that P-41 and P-42 rank after the carboxylic esters.

    These are carbonates, carbamates and the neutral esters of the acids of
    sulfur, selenium, phosphorus and arsenic."""
    from .modified_acid_names import order
    from .polyester_names import _thioesters

    atoms = _thioesters(mol) | partial_ester_atoms(mol)
    for atom in mol.GetAtoms():
        around = list(atom.GetNeighbors())
        if atom.IsInRing() or atom.GetAtomicNum() not in {6, 15, 16, 33, 34}:
            continue
        polar = [n for n in around if n.GetAtomicNum() in {7, 8, 16}]
        single = [n for n in polar if order(mol, atom.GetIdx(), n.GetIdx()) == 1]
        if len(polar) == len(single) or any(n.GetTotalNumHs() and n.GetAtomicNum() != 7 or n.GetFormalCharge()
                                            for n in single):
            continue
        if any(m.GetIdx() != atom.GetIdx() and m.GetAtomicNum() not in {6, 7} or order(mol, n.GetIdx(), m.GetIdx()) != 1
               for n in single if n.GetAtomicNum() != 7 for m in n.GetNeighbors()):
            continue
        if any(m.GetIdx() != atom.GetIdx() and order(mol, m.GetIdx(), k.GetIdx()) == 2 and k.GetAtomicNum() != 6
               for n in single if n.GetAtomicNum() != 7 for m in n.GetNeighbors() for k in m.GetNeighbors()):
            continue                # an anhydride
        if atom.GetAtomicNum() == 6 and any(n.IsInRing() for n in single):
            continue                # a carboxylic acid of the ring nitrogen atom (P-65.1.2.2.2)
        if atom.GetAtomicNum() != 6 or len(polar) == 3 and any(n.GetAtomicNum() != 7 for n in single):
            atoms |= {atom.GetIdx(), *(n.GetIdx() for n in polar)}
    return atoms


def acylated_oximes(mol):
    """Atoms of the acyloxy groups on acyclic nitrogen, pseudoketones by P-65.6.3.4.1."""
    from .modified_acid_names import order

    atoms = set()
    for link in mol.GetAtoms():
        ends = link.GetNeighbors()
        if link.GetAtomicNum() != 8 or len(ends) != 2 or link.IsInRing():
            continue
        for nitrogen, acyl in (ends, ends[::-1]):
            if nitrogen.GetAtomicNum() != 7 or nitrogen.IsInRing() or acyl.GetAtomicNum() != 6 or acyl.IsInRing():
                continue
            oxo = [n.GetIdx() for n in acyl.GetNeighbors() if n.GetAtomicNum() == 8 and n.GetDegree() == 1
                   and order(mol, acyl.GetIdx(), n.GetIdx()) == 2]
            if oxo:
                atoms |= {link.GetIdx(), acyl.GetIdx(), *oxo}
    return atoms


def _carbamate_sites(mol, Chem):
    from .class_followups import _matches
    from .polyester_names import EsterSite

    return [EsterSite(row[1], row[3], row[4]) for row in _matches(
        mol, '[NX3;!R;+0][CX3;!R](=[OX1])[OX2;!R][#6;!$([#6]=[O,S,N])]')]


# Sulfonates (class 7a) before phosphates and sulfates (class 7d); (group, words of the anion).
_NONCARBON = (('[SX4;!R](=[OX1])(=[OX1])([#6])', ''), ('[PX4;!R](=[OX1])([OX2H1])([OX2H1])', 'dihydrogen phosphate'),
              ('[SX4;!R](=[OX1])(=[OX1])([OX2H1])', 'hydrogen sulfate'))


def _noncarbon_sites(mol, Chem):
    """The esters of the one noncarbon acid of the molecule (P-65.6.3.3.3, P-67.1.3.2)."""
    from .class_followups import _matches
    from .polyester_names import EsterSite

    found = [[EsterSite(row[2], row[1], row[0]) for row in dict((r[:3], r) for r in _matches(
        mol, f'[#6;!$([#6]=[O,S,N])][OX2;!R]{group}'))] for group, _words in _NONCARBON]
    found = [rows for rows in found if rows]
    if len(found) != 1 or mol.GetAtomWithIdx(found[0][0].acyl).GetAtomicNum() == 15 and _matches(mol, 'P[OX2]P'):
        return []                   # P-42.2: diphosphoric acid is senior to phosphoric acid
    return found[0]


# An unsubstituted chain behind its descriptors, which are simple units (P-16.3.4).
_CONFIGURED_CHAIN = re.compile(r'\((?:\d+[EZ],?)+\)-(?:%s)a?-[\d,]+-(?:di|tri|tetra|penta|hexa)?(?:en|yn)oate$'
                               % '|'.join(sorted(ROOTS.values(), key=len, reverse=True)))


def _multiplied(anion, count):
    from .polyester_names import _multiplied_anion

    if count > 1 and anion.endswith('sulfonate') and anion.isalpha():
        return MULT.get(count, '') + anion
    if count > 1 and _CONFIGURED_CHAIN.match(anion):
        return MULT.get(count, '') + enclose_name_unit(anion)       # di[(2E)-but-2-enoate], P-93.4.2.4
    return MULT.get(count, '') + anion if anion == 'carbamate' else _multiplied_anion(anion, count)


def _sites(mol, Chem, atoms=110):
    """The carboxylic ester groups when these are the senior class, or None."""
    from .acid_class_seniority import _nitro_charges
    from .modified_acid_names import _competes
    from .polyester_names import ester_sites

    if (mol.GetNumHeavyAtoms() > atoms or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery() or a.GetAtomicNum() == 1
            for a in mol.GetAtoms())):
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol):
        return None
    sites = ester_sites(mol)
    if sites == []:
        # Classes 7b and 7d are junior to every carboxylic ester (P-42).
        sites = _carbamate_sites(mol, Chem) or _noncarbon_sites(mol, Chem)
    if not sites or not 2 <= len(sites) <= 10 or any(mol.GetAtomWithIdx(s.root).GetAtomicNum() != 6 for s in sites):
        return None
    owned = {i for s in sites for i in (s.acyl, s.oxygen)} | {
        n.GetIdx() for s in sites for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 8}
    owned |= {n.GetIdx() for s in sites for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 7}
    owned |= {n.GetIdx() for s in sites if mol.GetAtomWithIdx(s.acyl).GetAtomicNum() != 6
              for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 8}
    return None if _competes(mol, (), owned | junior_esters(mol), 1) else sites


def _acid_key(mol, site):
    """P-44 and P-45.2.1 for an acid of one acid group: ring, longer chain, unsaturation, more substituents."""
    from .branch_rules import collect_subtree
    from .polyester_names import _ring_key

    host = next((n.GetIdx() for n in mol.GetAtomWithIdx(site.acyl).GetNeighbors() if n.GetAtomicNum() == 6),
                site.acyl)
    atoms = set(collect_subtree(mol, site.acyl, site.oxygen))
    first = _ring_key(mol, host)
    if mol.GetAtomWithIdx(host).IsInRing():
        ring = _ring_system(mol, host)
        arms = sum(n.GetIdx() not in ring for i in ring for n in mol.GetAtomWithIdx(i).GetNeighbors())
        return (*first, 0, -arms)
    # P-44.4.1.1 before P-45.2.1: more multiple bonds in the chain.
    double = sum(b.GetBondTypeAsDouble() in {2, 3} and b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum()
                 == 6 and not b.IsInRing() for b in mol.GetBonds()
                 if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms)
    return (*first, -double, 0)


def _acid_smiles(mol, Chem, site):
    from .branch_rules import collect_subtree
    return Chem.MolFragmentToSmiles(mol, sorted(collect_subtree(mol, site.acyl, site.oxygen)))


def _ring_system(mol, idx):
    system, pending = set(), [idx]
    rings = mol.GetRingInfo().AtomRings()
    while pending:
        i = pending.pop()
        if i not in system:
            system.add(i)
            pending.extend(j for ring in rings if i in ring for j in ring)
    return system


def _chain_groups(mol, roots):
    """Sets of the acyclic ``roots`` that lie on one carbon chain."""
    found = set()

    def grow(path, seen):
        here = frozenset(seen & roots)
        if here:
            found.add(here)
        for n in mol.GetAtomWithIdx(path).GetNeighbors():
            if n.GetAtomicNum() == 6 and not n.IsInRing() and n.GetIdx() not in seen:
                grow(n.GetIdx(), seen | {n.GetIdx()})
    for root in roots:
        grow(root, {root})
    # A chain may pass through its starting point, so join the ways out of each atom.
    for root in roots:
        ways = [s for s in found if root in s]
        found |= {a | b for a in ways for b in ways if a & b == {root} and _on_path(mol, a | b)}
    return found


def _on_path(mol, atoms):
    from rdkit import Chem
    atoms = sorted(atoms)
    return any(set(atoms) <= set(Chem.GetShortestPath(mol, a, b)) for a in atoms for b in atoms if a < b)


def _skeleton_text(mol, atoms):
    """A ring system without its multiple bonds as canonical text."""
    from rdkit import Chem

    copy, place = Chem.RWMol(), {}
    for i in sorted(atoms):
        place[i] = copy.AddAtom(Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum()))
        copy.GetAtomWithIdx(place[i]).SetNoImplicit(True)
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in place and b in place:
            copy.AddBond(place[a], place[b], Chem.BondType.SINGLE)
    return Chem.MolToSmiles(copy)


def _parent_groups(mol, sites):
    """The ester groups of one alcoholic component, collected by the parent that bears them."""
    rings, chain = {}, []
    for site in sites:
        if mol.GetAtomWithIdx(site.root).IsInRing():
            rings.setdefault(frozenset(_ring_system(mol, site.root)), []).append(site)
        else:
            chain.append(site)
    groups = [tuple(row) for row in rings.values()]
    for atoms, more in combinations(rings, 2):
        # P-28.2.1: two equal ring systems joined by a single bond are one parent.
        if any(b.GetBondTypeAsDouble() == 1 and not b.IsInRing() and len({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & atoms) == 1
               and len({b.GetBeginAtomIdx(), b.GetEndAtomIdx()} & more) == 1 for b in mol.GetBonds()) and (
                _skeleton_text(mol, atoms) == _skeleton_text(mol, more)):
            groups.append((*rings[atoms], *rings[more]))
    for atoms in _chain_groups(mol, frozenset(s.root for s in chain)) if len(chain) <= 6 else ():
        groups.append(tuple(s for s in chain if s.root in atoms))
    return groups + _phane_groups(mol, sites) + _linked_groups(mol, chain)


def _linked_groups(mol, sites):
    """P-51.4.1.1: the ester groups of several carbon chains that are parts of one 'a' chain."""
    from rdkit import Chem
    from .linked_chain_polyols import linked_chain_group

    group = linked_chain_group(mol, Chem, sites)
    return [group] if len(group) > 1 else []


def _phane_groups(mol, sites):
    """P-52.2.5.1 (2): the ester groups on the linear phanes that bear most of them, when several rings bear these."""
    if mol.GetRingInfo().NumRings() < 4:
        return []
    from .phane_frames import linear_phanes
    from .ring_parents import ring_components

    def held(atoms):
        return tuple(s for s in sites if s.root in atoms and s.oxygen not in atoms)
    phanes = linear_phanes(mol, [atoms for atoms, _units in ring_components(mol)], lambda atoms: len(held(atoms)))
    groups = {held(frozenset(phane.skeleton.atoms)) for phane in phanes}
    return [group for group in groups if len({frozenset(_ring_system(mol, s.root)) for s in group}) > 1]


def _organyl_acid(mol, Chem, group):
    """The sulfonic acid with SO3H in place of each ester group of ``group``, or None."""
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .branch_rules import collect_subtree

    copy, removed, roots = Chem.RWMol(mol), set(), {s.root for s in group}
    mark_origins(copy)
    for site in group:
        branch = set(collect_subtree(mol, site.oxygen, site.root))
        if roots & branch:
            return None
        removed |= branch
        # Sulfur takes the place of oxygen among the neighbours, which keeps the configuration.
        copy.ReplaceAtom(site.oxygen, Chem.Atom(16))
        for kind in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            copy.AddBond(site.oxygen, copy.AddAtom(Chem.Atom(8)), kind)
        removed.discard(site.oxygen)
    for i in sorted(removed, reverse=True):
        copy.RemoveAtom(i)
    unit = copy.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True) or len(Chem.GetMolFrags(unit)) != 1:
        return None
    unit = with_original_descriptors(mol, unit, Chem)
    if unit is not None:
        Chem.AssignStereochemistry(unit, cleanIt=True, force=True)
    return unit


def _lost_centres(mol, Chem, unit):
    """{atom: descriptor} of the centres that exist only by the unlike acids, or None."""
    from .analogue_configuration import _ORIGIN, _labels, mark_origins

    marked = Chem.Mol(mol)
    mark_origins(marked)
    before, after = _labels(marked, Chem), _labels(unit, Chem)
    if before is None or after is None:
        return None
    kept = {a.GetIntProp(_ORIGIN) for a in unit.GetAtoms() if a.HasProp(_ORIGIN)}
    lost = {atoms: label for atoms, label in before.items() if atoms <= kept and after.get(atoms) != label}
    if any(len(atoms) != 1 or atoms in after for atoms in lost):
        return None
    return {next(iter(atoms)): label for atoms, label in lost.items()}


def with_lost_centres(mol, Chem, unit, name, prefix, hosts, locants):
    """``prefix`` with the descriptors of the centres that only the unlike arms make, or '' (P-91.3, P-93.1.1)."""
    from .multiplicative_configuration import split_front
    from .polyester_names import _locant_key

    lost = _lost_centres(mol, Chem, unit)
    if not lost:
        return prefix if lost is not None else ''
    rows, rest = split_front(prefix)
    if prefix.startswith('(') and not rows:
        return ''
    places = _site_locants(unit, Chem, name, hosts, locants, tuple(lost))
    if not places:
        return ''
    rows = sorted([*rows, *((places[i], label) for i, label in lost.items())], key=lambda row: _locant_key(row[0]))
    return f"({','.join(loc + label for loc, label in rows)})-{rest}"


def _multivalent_text(name, count):
    """(prefix, locants) of the multivalent group with the free valences of a polysulfonic acid."""
    # P-14.3.4.2 (a) omits the locants of methanedisulfonic acid.
    name = re.sub(r'methane(?=(?:di|tri|tetra)sulfonic acid$)', lambda m: f"methane-{','.join('1' * count)}-", name)
    match = re.search(rf'-({_LOCANT}(?:,{_LOCANT})*)(\([^()]+H\))?-{MULT.get(count, "?")}sulfonic acid$', name)
    if match is None or re.search(r'sulfo(?!oxy|nyl|no)|hydroxysulfonyl', name[:match.start()]):
        return '', ()
    stem, locants = name[:match.start()], match[1].split(',')
    if len(locants) != count or ' ' in stem:
        return '', ()
    if stem.endswith('methane') and count == 2:
        from .acyl_chain_prefixes import one_carbon_spelling
        return one_carbon_spelling(stem.removesuffix('methane') + 'methylene'), locants     # P-29.6.1
    if stem.endswith('benzene') and count == 2:
        head = stem.removesuffix('benzene')
        return f"{head}{'-' if head else ''}{match[1]}-phenylene", locants
    # P-31.1.4.3.4: added hydrogen follows the locants, isoquinoline-4a,8a(2H,3H)-diyl.
    return f"{stem}-{match[1]}{match[2] or ''}-{MULT[count]}yl", locants


def _site_locants(unit, Chem, name, hosts, locants, others=()):
    """{original atom: locant} for the atoms that bear the suffix groups and for ``others``, or {}."""
    from . import ring_frames
    from .analogue_configuration import _ORIGIN
    from .api import _engine
    from .centre_operations import _engine_name
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_parent_name

    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in unit.GetAtoms() if a.HasProp(_ORIGIN)}
    wanted = sorted(locants)

    def checked(table):
        row = {i: str(table.get(index[i], '')) for i in (*hosts, *others)}
        return row if all(row.values()) and sorted(row[h] for h in hosts) == wanted else {}
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(unit))
    match = unit.GetSubstructMatch(plain, useChirality=True) or unit.GetSubstructMatch(plain)
    if unit.GetRingInfo().NumRings() and len(match) == unit.GetNumAtoms():
        token = ring_frames.LOCATED.set({})
        try:
            text = ring_parent_name(plain, Chem, None, last_resort=True)
            if text and normalize_enclosing_marks(text) == normalize_enclosing_marks(name):
                table = ring_frames.LOCATED.get().get(text, {})
                row = checked({match[i]: loc for i, loc in table.items()})
                if row:
                    return row
        finally:
            ring_frames.LOCATED.reset(token)
    if len(match) == unit.GetNumAtoms():
        result, mapping = _engine().name_mapped_result(Chem.Mol(plain))
        if result.name == name:
            row = checked({match[i]: loc for i, loc in mapping})
            if row:
                return row
    if 'oxa' in name:
        from .linked_chain_polyols import chain_locants
        row = checked(chain_locants(unit, Chem, name, [index[h] for h in hosts]))
        if row:
            return row
    # The locant of a carbon-13 label in the name of the labelled acid.
    table = {}
    for host in {*hosts, *others}:
        labelled = Chem.Mol(unit)
        labelled.GetAtomWithIdx(index[host]).SetIsotope(13)
        text = _engine_name(labelled)
        found = re.findall(r'\((\d+[a-z]?)-13C\)', text)
        if len(found) != 1 or re.sub(r'[^a-z]', '', re.sub(r'\(\d+[a-z]?-13C\)', '', text)) != re.sub(
                r'[^a-z]', '', name):
            return {}
        table[index[host]] = found[0]
    return checked(table)


def acid_anion(smiles):
    from .modified_acid_prefixes import _named
    from .polyester_names import _anion as anion_of

    return anion_of(_named(smiles))


def _anion(mol, Chem, site):
    """The name of the anion of the acid of ``site``, with every configuration, or ''."""
    from .analogue_configuration import mark_origins, with_original_descriptors
    from .branch_rules import collect_subtree

    around = [n for n in mol.GetAtomWithIdx(site.acyl).GetNeighbors() if n.GetIdx() != site.oxygen]
    if mol.GetAtomWithIdx(site.acyl).GetAtomicNum() != 6 and all(n.GetAtomicNum() == 8 for n in around):
        return {15: 'dihydrogen phosphate', 16: 'hydrogen sulfate'}[mol.GetAtomWithIdx(site.acyl).GetAtomicNum()]
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    gone = set(collect_subtree(mol, site.root, site.oxygen))
    if site.acyl in gone:
        return ''
    copy.GetAtomWithIdx(site.oxygen).SetNoImplicit(False)
    for i in sorted(gone, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return ''
    acid = with_original_descriptors(mol, acid, Chem)
    return acid_anion(Chem.MolToSmiles(acid)) if acid is not None else ''


def _equivalent_sites(unit, Chem, hosts):
    from .analogue_configuration import _ORIGIN
    ranks = list(Chem.CanonicalRankAtoms(unit, breakTies=False))
    return len({ranks[a.GetIdx()] for a in unit.GetAtoms()
                if a.HasProp(_ORIGIN) and a.GetIntProp(_ORIGIN) in hosts}) == 1


def _polyvalent_ester(mol, Chem, group):
    """P-65.6.3.3.3: the multivalent organyl group, then the anions in alphanumerical order."""
    from .analogue_configuration import _ORIGIN
    from .centre_operations import _engine_name
    from .linked_chain_polyols import chain_acid_name, linked_chain
    from .multiplicative_configuration import split_front
    from .polyester_names import _locant_key, located_anion
    from .prefix_presentation import normalize_enclosing_marks

    unit = _organyl_acid(mol, Chem, group)
    if unit is None:
        return ''
    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in unit.GetAtoms() if a.HasProp(_ORIGIN)}
    path = linked_chain(mol, Chem, {s.root for s in group})
    if path and all(i in index for i in path):
        name, table = chain_acid_name(unit, Chem, tuple(index[i] for i in path))
    else:
        name, table = _engine_name(unit), {}
    prefix, locants = _multivalent_text(name, len(group))
    if not prefix:
        return ''
    anions = {}
    for site in group:
        anions.setdefault(_anion(mol, Chem, site), []).append(site)
    if '' in anions:
        return ''
    ends = {a: _multiplied(a, len(rows)) for a, rows in anions.items()}
    if not all(ends.values()):
        return ''
    if len(anions) == 1:
        anion, = anions
        return normalize_enclosing_marks(f'{prefix} {_multiplied(anion, len(group))}')
    cited = sorted(anions, key=prefix_alphabetization_key)
    hosts = [s.root for s in group]
    lost = _lost_centres(mol, Chem, unit)
    if lost is None:
        return ''
    if not lost and len(set(locants)) == 1 or not lost and len(group) == 2 and _equivalent_sites(unit, Chem, set(hosts)):
        return normalize_enclosing_marks(' '.join([prefix, *(ends[a] for a in cited)]))     # no locant is required
    row = {i: table[index[i]] for i in (*hosts, *lost)} if table else _site_locants(
        unit, Chem, name, hosts, locants, tuple(lost))
    if not row:
        return ''
    # Among equal numberings the anion cited first takes the lowest locants (P-14.4).
    skeleton = Chem.RWMol(unit)             # without the oxygen atoms of -SO3H, which only repeat every match
    for i in sorted((a.GetIdx() for a in unit.GetAtoms() if a.GetAtomicNum() == 8 and not a.HasProp(_ORIGIN)),
                    reverse=True):
        skeleton.RemoveAtom(i)
    skeleton = skeleton.GetMol()
    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in skeleton.GetAtoms() if a.HasProp(_ORIGIN)}
    choices = []
    for match in skeleton.GetSubstructMatches(Chem.Mol(skeleton), uniquify=False, useChirality=True, maxMatches=256):
        back = {index[h]: row[h] for h in hosts}
        moved = {h: back.get(match[index[h]]) for h in hosts}
        if all(moved.values()) and all(match[index[i]] == index[i] for i in lost):
            choices.append([sorted((moved[s.root] for s in anions[a]), key=_locant_key) for a in cited])
    if not choices:
        return ''
    if lost:
        own, rest = split_front(prefix)
        if prefix.startswith('(') and not own:
            return ''
        centres = sorted([*own, *((row[i], label) for i, label in lost.items())], key=lambda place: _locant_key(place[0]))
        prefix = f"({','.join(place + label for place, label in centres)})-{rest}"
    if len(set(locants)) == 1:
        return normalize_enclosing_marks(' '.join([prefix, *(ends[a] for a in cited)]))
    best = min(choices, key=lambda rows: [[_locant_key(x) for x in r] for r in rows])
    return normalize_enclosing_marks(' '.join(
        [prefix, *(f"{','.join(loc)}-{located_anion(ends[a])}" for loc, a in zip(best, cited, strict=True))]))


def first_polyvalent_ester(mol, Chem, groups):
    """P-14.5: of the names on equally senior polyols the first in alphanumerical order, or ''."""
    names = [_polyvalent_ester(mol, Chem, group) for group in groups[:5]]
    return min(names, key=lambda text: (prefix_alphabetization_key(text), text)) if len(names) < 5 and all(names) else ''


def _chosen_group(mol, sites):
    """The ester groups that the functional class name expresses, or () where equal parents compete."""
    winners = _senior_groups(mol, sites)
    return winners[0] if len(winners) == 1 else ()


def _senior_groups(mol, sites, keys=None):
    """The groups of ester groups on the equally senior parents (P-65.6.3.3.4.2).

    ``keys`` ranks the acids by their complete names where the graph key does not separate them."""
    from .polyester_names import _components, _ring_key

    owner, _parts = _components(mol, sites)
    acids = [owner[s.acyl] for s in sites]
    if len(set(acids)) != len(acids):
        return ()                   # polybasic acids have their own writers (P-65.6.3.3.2)
    keys = keys or {s: _acid_key(mol, s) for s in sites}
    senior = {s for s in sites if keys[s] == min(keys.values())}
    around = {}
    for site in sites:
        around.setdefault(owner[site.oxygen], []).append(site)
    groups = [g for rows in around.values() for g in _parent_groups(mol, rows) if senior & set(g)]

    def rank(group):
        return -len(group), sorted(_ring_key(mol, s.root) for s in group), -len(senior & set(group))
    best = min(map(rank, groups))
    return list({frozenset(g): g for g in groups if rank(g) == best}.values())


def polyol_ester_words_decision(mol, Chem):
    """Unlike acids on one parent of a polyol: the preferred functional class name."""
    sites = _sites(mol, Chem, 160)
    if sites is None:
        return None
    group = _chosen_group(mol, sites)
    if len(group) < 2:
        return None
    acyl = mol.GetAtomWithIdx(group[0].acyl)
    if acyl.GetAtomicNum() == 6 and all(n.GetAtomicNum() != 7 for n in acyl.GetNeighbors()) and len(
            {_acid_smiles(mol, Chem, s) for s in group}) < 2 and not any(
                set(group) == set(row) for row in _phane_groups(mol, sites) + _linked_groups(mol, sites)):
        return None                 # equal carboxylic acids are multiplied by other writers
    name = _polyvalent_ester(mol, Chem, group)
    if not name:
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(s.acyl for s in group), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def equal_arm_ester_name(mol, Chem, name):
    """Like sulfonates or sulfates on equal arms, 'cyclohexane-1,4-diylbis(methylene) bis(hydrogen sulfate)', or ''."""
    from .multiplicative_units import joining_unit
    from .noncarbon_acids import _cites_configuration
    from .prefix_presentation import normalize_enclosing_marks

    if not re.search(r'(?:sulfonate| hydrogen sulfate)$', name) or not re.search(r'sulfooxy|sulfonyl\)oxy', name):
        return ''
    sites = _sites(mol, Chem) or ()
    if len(sites) < 2 or any(mol.GetAtomWithIdx(s.acyl).GetAtomicNum() != 16 for s in sites) or len(
            {_acid_smiles(mol, Chem, s) for s in sites}) != 1:
        return ''
    anion, text = _anion(mol, Chem, sites[0]), joining_unit(mol, Chem, [(s.oxygen, s.root) for s in sites])
    if not anion or not text:
        return ''
    many = f'{COMPLEX_MULT[len(sites)]}({anion})' if ' ' in anion else _multiplied(anion, len(sites))
    name = normalize_enclosing_marks(f'{text} {many}') if many else ''
    return name if name and _cites_configuration(mol, Chem, name) else ''


def senior_polyester_name(mol, Chem, name):
    """The ester name of a polyester that a general route named without its class, or ''."""
    from .senior_inorganic_esters import _arm

    if re.search(r'anhydride\)?$', name):          # P-41: anhydrides are senior to esters
        return ''
    if name.endswith('ate') and ' ' in name or name.endswith(('ate)', 'ate]', 'ate}')):
        # A phosphate of a chain, where another one may stand on a ring (P-44.1.2.2, P-65.6.3.3.4.2).
        if not (name.endswith(' dihydrogen phosphate') and 'phosphonooxy' in name):
            return ''
    sites = _sites(mol, Chem)
    groups = _senior_groups(mol, sites) if sites else []
    if not 0 < len(groups) < 5:
        return ''
    if len(groups[0]) > 1:
        return first_polyvalent_ester(mol, Chem, groups)
    # P-14.5: of like esters on two parents of one rank, the organyl group that comes first alphabetically.
    names = []
    for site, in groups:
        organyl, anion = _arm(mol, Chem, site.root, site.oxygen), _anion(mol, Chem, site)
        if not organyl or not anion:
            return ''
        names.append((prefix_alphabetization_key(organyl), organyl, anion))
    return ' '.join(min(names)[1:]) if names else ''
