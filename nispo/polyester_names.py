"""P-65.6.3.3: carboxylic polyesters named on their senior acid component.

Every ester bond C(=O)-O is cut, which leaves acid components, 'alcoholic'
components, and components that are both. The acid component with the most
acid groups is senior, then the senior parent (P-44). Identical senior acids
on one polyol are multiplied (diethyl butane-1,4-diyl dihexanedioate); acids
of one acid group each on one polyol are all cited (butane-1,2,3-triyl
1,3-dihexanoate 2-pentanoate). The remaining ester groups become acyloxy and
oxycarbonyl prefixes of the organyl names.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

from .acid_class_seniority import _nitro_charges
from .analogue_configuration import _ORIGIN, mark_origins, with_original_descriptors
from .branch_rules import collect_subtree
from .configuration_census import cites_configuration, configured
from .constants import MULT, ROOTS
from .formatting import (
    COMPLEX_MULT,
    _is_composite_substituent_name,
    multiply_component,
    prefix_alphabetization_key,
)
from .modified_acid_names import _competes, arm_text, order
from .naming_methods import MethodDecision

RULE = 'P-65.6.3.3'
_SIMPLE_ANION = frozenset({'formate', 'acetate', 'benzoate', 'oxalate'} | {
    root + ending for root in ROOTS.values() for ending in ('anoate', 'anedioate')})
_NUMERAL_STEM_ANION = re.compile(r'(?!(?:meth|eth|prop|but)an)[a-z]+an(?:oate|edioate)$')


@dataclass(frozen=True, slots=True)
class EsterSite:
    acyl: int
    oxygen: int
    root: int


def ester_sites(mol):
    sites = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 8 or atom.GetDegree() != 2 or atom.IsInRing() or atom.GetFormalCharge():
            continue
        acyls = [n for n in atom.GetNeighbors() if _carboxyl(mol, n, atom.GetIdx())]
        if len(acyls) != 1:
            continue
        root = next(n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != acyls[0].GetIdx())
        if mol.GetAtomWithIdx(root).GetAtomicNum() not in {6, 14, 32, 50, 82}:
            return None
        sites.append(EsterSite(acyls[0].GetIdx(), atom.GetIdx(), root))
    return sites


def _carboxyl(mol, atom, oxygen):
    if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() not in {2, 3}:
        return False
    rest = [n for n in atom.GetNeighbors() if n.GetIdx() != oxygen]
    oxo = [n for n in rest if n.GetAtomicNum() == 8 and n.GetDegree() == 1
           and order(mol, atom.GetIdx(), n.GetIdx()) == 2]
    return len(oxo) == 1 and all(n.GetAtomicNum() == 6 or n.GetIdx() == oxo[0].GetIdx() for n in rest)


def _thioesters(mol):
    """Atoms of C(=S)-O-C and C(=O)-S-C groups, junior to every ordinary ester (P-41, P-65.6.3.5.1)."""
    atoms = set()
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6 or atom.IsInRing() or atom.GetDegree() != 3:
            continue
        polar = sorted(((order(mol, atom.GetIdx(), n.GetIdx()), n) for n in atom.GetNeighbors()
                        if n.GetAtomicNum() in {8, 16, 34, 52}), key=lambda row: row[0])
        if ([double for double, _n in polar] == [1, 2] and polar[1][1].GetDegree() == 1
                and {n.GetAtomicNum() for _d, n in polar} != {8} and polar[0][1].GetDegree() == 2
                and all(n.GetAtomicNum() == 6 for n in polar[0][1].GetNeighbors())
                and any(n.GetAtomicNum() == 6 for n in atom.GetNeighbors())):
            atoms |= {atom.GetIdx(), *(n.GetIdx() for _d, n in polar)}
    return atoms


def _components(mol, sites):
    cut = {frozenset((s.acyl, s.oxygen)) for s in sites}
    owner, parts = {}, []
    for start in range(mol.GetNumAtoms()):
        if start in owner:
            continue
        part, pending = set(), [start]
        while pending:
            i = pending.pop()
            if i in part:
                continue
            part.add(i)
            owner[i] = len(parts)
            pending.extend(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                           if frozenset((i, n.GetIdx())) not in cut)
        parts.append(frozenset(part))
    return owner, parts


def _acid_molecule(mol, Chem, sites, scope):
    """The senior component as free acid, its other ester groups kept."""
    copy, removed = Chem.RWMol(mol), set()
    mark_origins(copy)
    for site in sites:
        removed |= set(collect_subtree(mol, site.root, site.oxygen))
    if removed & scope:
        return None, {}
    tags = {s.acyl: copy.GetAtomWithIdx(s.acyl) for s in sites}
    for idx, atom in tags.items():
        atom.SetIntProp('_acyl', idx)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    out = copy.GetMol()
    if Chem.SanitizeMol(out, catchErrors=True):
        return None, {}
    out = with_original_descriptors(mol, out, Chem)
    if out is None:
        return None, {}
    return out, {a.GetIntProp('_acyl'): a.GetIdx() for a in out.GetAtoms() if a.HasProp('_acyl')}


def _acid_name(copy, Chem):
    from .modified_acid_prefixes import _named
    clean = Chem.Mol(copy)
    for atom in clean.GetAtoms():
        atom.ClearProp('_acyl')
    return _named(Chem.MolToSmiles(clean))


def _ring_key(mol, idx):
    """Seniority of a ring or chain bearing the group at ``idx`` (P-44.2)."""
    atom = mol.GetAtomWithIdx(idx)
    if not atom.IsInRing():
        seen, best = {idx}, [(idx, 1)]
        longest = 1
        while best:
            i, length = best.pop()
            longest = max(longest, length)
            for n in mol.GetAtomWithIdx(i).GetNeighbors():
                if n.GetIdx() not in seen and n.GetAtomicNum() == 6 and not n.IsInRing() and not any(
                        order(mol, n.GetIdx(), m.GetIdx()) == 2 and m.GetAtomicNum() == 8
                        for m in n.GetNeighbors()):
                    seen.add(n.GetIdx())
                    best.append((n.GetIdx(), length + 1))
        return (1, 0, 0, 0, -longest)
    system, pending, info = set(), [idx], mol.GetRingInfo()
    while pending:
        i = pending.pop()
        if i in system:
            continue
        system.add(i)
        for ring in info.AtomRings():
            if i in ring:
                pending.extend(set(ring) - system)
    elements = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in system]
    rings = sum(set(ring) <= system for ring in info.AtomRings())
    return (0, not any(z != 6 for z in elements), 7 not in elements, -rings, -len(system))


def _anion(acid):
    return acid[:-len('ic acid')] + 'ate' if acid.endswith('ic acid') and ' ' not in acid[:-5] else ''


def _multiplied_anion(anion, count):
    if count == 1:
        # An enclosed anion keeps its own prefixes apart from the locant.
        return anion if re.fullmatch(r'[a-z]+(?:-[\d,]+-[a-z]+)*', anion) and (
            anion in _SIMPLE_ANION or anion.endswith('carboxylate')) else f'({anion})'
    if anion in _SIMPLE_ANION:
        if _NUMERAL_STEM_ANION.match(anion):
            return f'{MULT[count]}({anion})'    # P-16.3.4 (c), (d): tri(decanoate) is no tridecanoate
        return MULT[count] + anion
    if re.fullmatch(r'\((?:\d+[EZ],?)+\)-[a-z]+(?:-[\d,]+-[a-z]+)+', anion):
        return f'{MULT[count]}({anion})'  # P-16.3.4: an unsubstituted acid is no compound unit
    return f'{COMPLEX_MULT[count]}({anion})' if count in COMPLEX_MULT else ''


def located_anion(word):
    """``word`` after a locant of the polyol: marks part that locant from those of the anion (P-16.5.1.2)."""
    return f'({word})' if re.fullmatch(r'[a-z]+(?:-[\d,]+-[a-z]+)+', word) else word


def _organyl_words(texts):
    counts = {}
    for text in texts:
        counts[text] = counts.get(text, 0) + 1
    words = []
    for text, count in sorted(counts.items(), key=lambda row: prefix_alphabetization_key(row[0])):
        word = text if count == 1 else multiply_component(
            text, count, nature='compound' if _is_composite_substituent_name(text) or '(' in text else None)
        if not word:
            return None
        words.append(word)
    return words


def _unit_with_locants(mol, Chem, cuts, *, every=False):
    """(multivalent unit name, {carbon atom: locant} rows) for one polyol part.

    ``every`` adds the other atoms of the parent to the rows."""
    from .acid_class_seniority import _multivalent_prefix
    unit = _multivalent_prefix(mol, Chem, cuts)
    if not unit:
        return '', []
    copy, removed = Chem.RWMol(mol), set()
    mark_origins(copy)
    for link, _carbon in cuts:
        removed |= set(collect_subtree(mol, link, _carbon))
    sulfurs = []
    for link, carbon in cuts:
        atom = Chem.Atom(16)
        sulfur = copy.AddAtom(atom)
        copy.GetAtomWithIdx(sulfur).SetIntProp('_link', link)
        copy.GetAtomWithIdx(carbon).SetIntProp('_host', carbon)
        copy.AddBond(carbon, sulfur, Chem.BondType.SINGLE)
        for bond in (Chem.BondType.DOUBLE, Chem.BondType.DOUBLE, Chem.BondType.SINGLE):
            copy.AddBond(sulfur, copy.AddAtom(Chem.Atom(8)), bond)
        sulfurs.append(link)
    for idx in sorted(removed, reverse=True):
        copy.RemoveAtom(idx)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True):
        return unit, []
    acid = with_original_descriptors(mol, acid, Chem)
    if acid is None:
        return unit, []
    hosts = {a.GetIdx(): a.GetIntProp('_host') for a in acid.GetAtoms() if a.HasProp('_host')}
    kept = {a.GetIdx(): a.GetIntProp(_ORIGIN) for a in acid.GetAtoms() if a.HasProp(_ORIGIN)}
    for atom in acid.GetAtoms():
        atom.ClearProp('_host')
        atom.ClearProp('_link')
    from .api import _engine
    _result, mapping = _engine().name_mapped_result(Chem.Mol(acid.ToBinary()))
    if not set(hosts) <= {i for i, _loc in mapping}:
        from .labelled_locants import ring_locants
        from .ring_frame_locants import frame_locants
        mapping = tuple((frame_locants(acid, Chem, unit, len(cuts), hosts) or ring_locants(acid, hosts)).items())
    located = {hosts[i]: loc for i, loc in mapping if i in hosts}
    if len(located) != len(set(hosts.values())):
        return unit, []
    if every:
        hosts = {i: kept[i] for i, _loc in mapping if i in kept}
        located = {hosts[i]: loc for i, loc in mapping if i in hosts}
    maps = []
    query = Chem.Mol(acid)
    for match in acid.GetSubstructMatches(query, uniquify=False, maxMatches=256, useChirality=True):
        row = {hosts[i]: located.get(hosts.get(match[i], -1)) for i in hosts}
        if all(row.values()) and row not in maps:
            maps.append(row)
    return unit, maps


def polyester_decision(mol, Chem):
    if (mol.GetNumHeavyAtoms() > 110 or mol.GetStereoGroups()
            or any(a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery() for a in mol.GetAtoms())):
        return None
    sites = ester_sites(mol)
    if not sites or not 2 <= len(sites) <= 8:
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol):
        return None
    owned = {i for s in sites for i in (s.acyl, s.oxygen)} | {
        n.GetIdx() for s in sites for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 8}
    metals = sorted({s.root for s in sites if mol.GetAtomWithIdx(s.root).GetAtomicNum() != 6})
    if metals:
        # One centre of a polyester may be an organometal: dibutylstannanediyl.
        if len(metals) != 1 or any(n.GetAtomicNum() != 6 and all(n.GetIdx() != s.oxygen for s in sites)
                                   for n in mol.GetAtomWithIdx(metals[0]).GetNeighbors()):
            return None
        owned |= {metals[0]}
    owned |= _thioesters(mol)
    if _competes(mol, (), owned, 1):
        return None
    owner, parts = _components(mol, sites)
    acids = {}
    for site in sites:
        acids.setdefault(owner[site.acyl], []).append(site)
    if len(acids) == 1:
        return None  # one acid component: P-65.6.3.3.2 has its own writer
    ranked = {}
    for part, group in acids.items():
        hosts = [next((n.GetIdx() for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors()
                       if n.GetAtomicNum() == 6), s.acyl) for s in group]
        ranked[part] = (-len(group), min(_ring_key(mol, h) for h in hosts))
    best = min(ranked.values())
    senior = [part for part, key in ranked.items() if key == best]
    name = (_phane_ester(mol, Chem, sites)
            or _multiplied(mol, Chem, sites, owner, parts, acids, senior)
            or _mixed_polyol(mol, Chem, sites, owner, parts, acids, senior, ranked)
            or _single(mol, Chem, owner, parts, acids, senior))
    if not name or configured(mol) and not cites_configuration(mol, Chem, name):
        return None
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class',
                          frozenset(s.acyl for part in senior for s in acids[part]), heavy, RULE,
                          component_roles=(('source-functional-graph', heavy, ()),))


def _organyls(mol, Chem, sites):
    texts = []
    for site in sites:
        text = arm_text(mol, Chem, site.root, site.oxygen)
        if not text or ' ' in text:
            return None
        texts.append(text)
    return texts


def _symmetric(copy, places, Chem):
    ranks = list(Chem.CanonicalRankAtoms(copy, breakTies=False))
    return len({ranks[i] for i in places.values()}) == 1


def _single(mol, Chem, owner, parts, acids, senior):
    """The senior acid once, its organyl groups carrying the other esters."""
    if len(senior) > 1:
        # The senior organyl component is cited when the acids are equal.
        def key(part):
            return sorted(_ring_key(mol, s.root) for s in acids[part])
        choices = sorted(senior, key=key)
        if len(acids[choices[0]]) > 1:
            return ''
        senior = [choices[0]]
        if key(choices[0]) == key(choices[1]) and not _equivalent(mol, Chem, [
                acids[p][0].acyl for p in choices if key(p) == key(choices[0])]):
            return ''
    part = senior[0]
    sites = acids[part]
    copy, places = _acid_molecule(mol, Chem, sites, parts[part])
    if copy is None or len(places) != len(sites):
        return ''
    anion = _anion(_acid_name(copy, Chem))
    if not anion or len(sites) > 1 and not re.search(MULT.get(len(sites), '?') + '(?:oate|carboxylate)$', anion):
        return ''
    texts = _organyls(mol, Chem, sites)
    if texts is None or len(set(texts)) > 1 and not _symmetric(copy, places, Chem):
        return ''
    words = _organyl_words(texts)
    return ' '.join([*words, anion]) if words else ''


def _phane_ester(mol, Chem, sites):
    """P-52.2.5.3, P-65.6.3.3.2: a chain of rings and ester links that is itself the phane acid.

    Only the terminal organyl groups are cut. The inner ester links stay in
    the phane as 'oxa' and 'oxo' units: phenyl 3,6-dioxo-...phane-carboxylate.
    """
    if mol.GetRingInfo().NumRings() < 4:
        return ''
    outer = [s for s in sites if not {o.oxygen for o in sites if o != s} & set(
        collect_subtree(mol, s.root, s.oxygen))]
    if not outer or len(outer) == len(sites):
        return ''                   # without an outer ester the acid would be this molecule again
    copy, places = _acid_molecule(mol, Chem, outer, set())
    if copy is None or len(places) != len(outer) or copy.GetRingInfo().NumRings() < 4 or len(
            Chem.GetMolFrags(copy)) != 1:
        return ''
    anion = _anion(_acid_name(copy, Chem))
    if not re.search(r'phan(?:e|-[\d^,′]+-[a-z]+)-[\d^,′]+-' + ('' if len(outer) == 1 else MULT.get(len(outer), '?'))
                     + 'carboxylate$', anion):
        return ''
    texts = _organyls(mol, Chem, outer)
    if texts is None or len(set(texts)) > 1 and not _symmetric(copy, places, Chem):
        return ''
    words = _organyl_words(texts)
    return ' '.join([*words, anion]) if words else ''


def _equivalent(mol, Chem, atoms):
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    return len({ranks[i] for i in atoms}) == 1


def _outer_acids(mol, Chem, owner, parts, acids, senior):
    """The inner ester bonds of the outermost senior acids, when symmetry makes these equal."""
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    inner = {}
    for part in senior:
        # Outer acids are ends of the polyester chain: one bond leads to the other acids.
        onward = [s for s in acids[part] if any(owner[i] in acids and owner[i] != part
                                                for i in collect_subtree(mol, s.root, s.oxygen))]
        if len(onward) == 1:
            inner[part] = onward[0]
    if not 2 <= len(inner) <= 4 or len({ranks[s.acyl] for s in inner.values()}) != 1:
        return []
    return list(inner.values())


def _multiplied(mol, Chem, sites, owner, parts, acids, senior):
    """Identical senior acids joined to one polyol (P-65.6.3.3.4.1)."""
    if len(senior) < 2:
        return ''
    hubs = {}
    for part in senior:
        for site in acids[part]:
            hubs.setdefault(owner[site.oxygen], []).append(site)
    hub = [group for group in hubs.values() if len(group) == len(senior)
           and len({owner[s.acyl] for s in group}) == len(senior)]
    if len(hub) != 1:
        hub = [_outer_acids(mol, Chem, owner, parts, acids, senior)]
        if not hub[0]:
            return ''
    from .acid_class_seniority import _multivalent_prefix
    from .multiplicative_units import joining_unit
    names, organyls = set(), []
    for site in hub[0]:
        part = owner[site.acyl]
        copy, places = _acid_molecule(mol, Chem, acids[part], parts[part])
        if copy is None:
            return ''
        names.add(_anion(_acid_name(copy, Chem)))
        others = [s for s in acids[part] if s != site]
        if len(others) > 1 or others and not _symmetric(copy, places, Chem):
            return ''
        texts = _organyls(mol, Chem, others)
        if texts is None:
            return ''
        organyls += texts
    if len(names) != 1 or '' in names:
        return ''
    count = len(hub[0])
    cuts = [(s.oxygen, s.root) for s in hub[0]]
    unit = _multivalent_prefix(mol, Chem, cuts) or joining_unit(mol, Chem, cuts)
    if not unit:
        return ''
    # The polyol unit is alphabetized among the organyl groups on its own.
    words = _organyl_words(organyls) if organyls else []
    if words is None:
        return ''
    # P-65.6.3.3.4.1 cites the terminal organyl groups before the unit.
    anion = names.pop()
    words = [*words, unit]
    return ' '.join([*words, _multiplied_anion(anion, count)])


def _mixed_polyol(mol, Chem, sites, owner, parts, acids, senior, ranked):
    """Different monobasic acids on one polyol (P-65.6.3.3.3.2)."""
    if any(len(group) != 1 for group in acids.values()):
        return ''
    hub = owner[acids[senior[0]][0].oxygen]
    if hub in acids:
        return ''
    from itertools import combinations
    from .multiplicative_units import joining_unit
    around = [s for s in sites if owner[s.oxygen] == hub]
    names = {}
    for site in around:
        copy, _places = _acid_molecule(mol, Chem, [site], parts[owner[site.acyl]])
        names[site] = _anion(_acid_name(copy, Chem)) if copy is not None else ''
    required = [s for s in around if owner[s.acyl] in senior]
    for size in range(len(around), 1, -1):
        found = []
        for chosen in combinations(around, size):
            if not all(s in chosen for s in required[:1]):
                continue
            unit, maps = _unit_with_locants(mol, Chem, [(s.oxygen, s.root) for s in chosen])
            if not unit and len({names[s] for s in chosen}) == 1:
                unit = joining_unit(mol, Chem, [(s.oxygen, s.root) for s in chosen])
                maps = [{}]
            if unit and maps:
                found.append((chosen, unit, maps))
        # The unit joins as many of the senior acids as it can.
        most = max((sum(s in required for s in row[0]) for row in found), default=0)
        found = [row for row in found if sum(s in required for s in row[0]) == most]
        if len(found) > 1:
            return ''
        if found:
            break
    else:
        return ''
    chosen, unit, maps = found[0]
    anions = {}
    for site in chosen:
        if not names[site]:
            return ''
        anions.setdefault(names[site], []).append(site)
    if len(anions) == 1:
        anion = next(iter(anions))
        return f'{unit} {_multiplied_anion(anion, len(chosen))}'
    if len(chosen) == 2 and len(maps) > 1 and unit.startswith('ethane-1,2-'):
        return ''  # equivalent positions: the locants would say nothing
    cited = sorted(anions, key=prefix_alphabetization_key)

    def locants(row):
        return [sorted((row[s.root] for s in anions[a]), key=_locant_key) for a in cited]
    best = min((locants(row) for row in maps), key=lambda rows: [[_locant_key(x) for x in r] for r in rows])
    ends = [located_anion(_multiplied_anion(a, len(anions[a]))) for a in cited]
    if not all(ends):
        return ''
    return unit + ' ' + ' '.join(','.join(loc) + '-' + end for loc, end in zip(best, ends, strict=True))


def _locant_key(text):
    match = re.match(r'(\d*)(.*)', str(text))
    return (int(match[1] or 0), match[2])
