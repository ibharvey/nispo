"""Rings holding elements beyond C, N, O and S as neutral parents (P-22.2, P-25, P-31).

The ring numberings and hydrogen states are those of ``centre_parents``. This
module chooses the ring as the parent of the whole molecule and cites its
suffixes: 1H-germole, 2H-1,3,2-oxathiaborepine, 1,3,2λ5-dioxabismetan-4-one.
"""
from __future__ import annotations

from .bluebook_ionic_acid_methods import _out, _plain
from .centre_parents import (
    _COUNT, Declined, Namer, _loc_key, _loc_list, _set_key, cite,
)
from .formatting import prefix_alphabetization_key
from .heteroatom_hydrides import (
    AMIDE, AMINE, ESTER, IMINE, KETONE, NONE, _ORDER, Group, _all_groups, _order,
)
from .heteroatom_prefixes import branch_prefix

RULE = 'P-22.2/P-25.2.2.4/P-31.1.4/P-44'
_COMMON = frozenset({1, 6, 7, 8, 16})
_ALLOWED = frozenset({1, 5, 6, 7, 8, 9, 13, 14, 15, 16, 17, 31, 32, 33, 34, 35, 49, 50, 51, 52, 53,
                      81, 82, 83})


def may_apply(mol):
    """A ring atom of a rarer element or of a nonstandard bonding number."""
    return any(a.IsInRing() and (
        a.GetAtomicNum() not in _COMMON
        or a.GetAtomicNum() == 16 and a.GetTotalValence() > 2) for a in mol.GetAtoms())


def may_be_senior(mol):
    """A nitrogen ring beside an acyclic hydride of a less senior element."""
    return any(a.IsInRing() and a.GetAtomicNum() == 7 for a in mol.GetAtoms()) and any(
        a.GetAtomicNum() in (5, 14, 15, 32, 33, 50, 51, 82, 83) and not a.IsInRing()
        for a in mol.GetAtoms())


class _RingNamer(Namer):
    def _check_groups(self):
        return None

    def _charge_isomers(self, exchanged):
        return []

    oxo = frozenset()

    def _loses_hydrogen(self, idx, root):
        return idx in self.oxo or super()._loses_hydrogen(idx, root)


def _heterones(mol):
    """=O, =S, =Se and =Te on ring atoms: suffixes one, thione, ..."""
    out = []
    for atom in mol.GetAtoms():
        if not atom.IsInRing():
            continue
        for n in atom.GetNeighbors():
            z = n.GetAtomicNum()
            if z in (8, 16, 34, 52) and not n.IsInRing() and n.GetDegree() == 1 and _order(
                    mol, atom.GetIdx(), n.GetIdx()) == 2:
                word = {8: 'one', 16: 'thione', 34: 'selone', 52: 'tellone'}[z]
                out.append(Group((KETONE, (8, 16, 34, 52).index(z)), word, atom.GetIdx(),
                                 frozenset({n.GetIdx()})))
    return out


def ring_parent_decision(mol, Chem):
    if not _plain(mol, Chem, _ALLOWED) or mol.GetNumHeavyAtoms() > 60:
        return None
    try:
        found = _decide(mol, Chem)
    except (Declined, KeyError, IndexError):
        return None
    if found is not None and any(mol.GetRingInfo().NumAtomRings(i) > 1 for i in range(mol.GetNumAtoms())):
        # P-31.1.4.2.4, P-31.1.4.3.4: a fused parent needs its hydrogen states ranked as a whole.
        from dataclasses import replace

        from .ring_parents import ring_parent_name

        name = ring_parent_name(mol, Chem, None, last_resort=True)
        found = replace(found, name=name) if name else found
    return found


def _decide(mol, Chem):
    namer = _RingNamer(mol, Chem)
    if namer.centres:
        return None
    ones = _heterones(mol)
    held = {i for g in ones for i in g.atoms}
    groups = [g for g in _all_groups(mol) if not g.atoms & held] + ones
    # Other double bonds from carbon to a chalcogen: esters and ketones.
    cited = {i for g in groups for i in g.atoms}
    for atom in mol.GetAtoms():
        for n in atom.GetNeighbors():
            if (n.GetAtomicNum() in (8, 16, 34, 52) and _order(mol, atom.GetIdx(), n.GetIdx()) == 2
                    and n.GetIdx() not in cited and atom.GetAtomicNum() != 7):
                return None
    top = min((g.rank for g in groups), default=(NONE, 0))
    if top[0] in (ESTER, IMINE, AMIDE, AMINE):
        return None
    senior = [g for g in groups if g.rank == top]
    systems = [s for s in namer.systems]
    choices = []
    for system in systems:
        own = [g for g in senior if g.site in system]
        if senior and not own:
            continue
        rank = min(_ORDER.index(mol.GetAtomWithIdx(i).GetAtomicNum())
                   if mol.GetAtomWithIdx(i).GetAtomicNum() in _ORDER else 9 for i in system)
        choices.append((-len(own), rank, system, own))
    if not choices:
        return None
    count = min(c[0] for c in choices)
    if -count < len(senior) and any(not any(g.site in s for s in systems) for g in senior):
        return None                 # another parent competes
    acyclic = []
    if not senior:
        acyclic = [_ORDER.index(a.GetAtomicNum()) for a in mol.GetAtoms()
                   if not a.IsInRing() and a.GetAtomicNum() in _ORDER
                   and a.GetAtomicNum() not in (6, 7, 8, 16, 34, 52)]
        nitrogen = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.IsInRing()
                    and any(n.GetAtomicNum() == 7 for n in a.GetNeighbors())]
        best = min(c[1] for c in choices)
        if nitrogen and best > 0 or min(acyclic, default=99) < best:
            return None
    rows = []
    for number, rank, system, own in choices:
        if number != count:
            continue
        namer.oxo = frozenset(g.site for g in own if g.rank[0] == KETONE)
        for skeleton in namer.ring_skeletons(system, None):
            row = _render(mol, Chem, skeleton, system, own)
            if row is not None:
                rows.append((skeleton.seniority, system, row))
    if not rows:
        return None
    best = min(r[0] for r in rows)
    rows = [r for r in rows if r[0] == best]
    if len({r[1] for r in rows}) > 1:
        return None                 # two equal rings need a multiplicative name
    system = rows[0][1]
    if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in system):
        return None                 # heteroatom_multiplicative.single_parent_decision
    if not any(mol.GetAtomWithIdx(i).GetAtomicNum() not in _COMMON
               or mol.GetAtomWithIdx(i).GetAtomicNum() == 16
               and mol.GetAtomWithIdx(i).GetTotalValence() > 2 for i in system) and not (
                   (senior or acyclic) and may_apply(mol) or
                   not senior and may_be_senior(mol)
                   and any(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in system)):
        return None
    return _out(mol, min(r[2] for r in rows)[1], [min(system)], RULE)


def _render(mol, Chem, skeleton, system, own):
    locants = skeleton.locants
    covered = set(system)
    for g in own:
        covered |= g.atoms
    names = {n: 'N' for g in own for n in g.nitrogens}
    if names and len(own) > 1:
        return None
    prefixes = []
    for i in sorted(covered):
        where = locants.get(i) or names.get(i)
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.GetIdx() in covered or n.GetAtomicNum() == 1:
                continue
            if any(n.GetIdx() in g.atoms for g in own):
                continue
            row = branch_prefix(mol, Chem, n.GetIdx(), i)
            if row is None or where is None:
                raise Declined
            prefixes.append((where, row[0]))
    # P-25.2.2.4: the fusion locant of 1-benzofuran and its analogues.
    name = ('1-' if skeleton.name.startswith(('benzofuran', 'benzothiophene', 'benzoselenophene',
                                              'benzotellurophene')) else '') + skeleton.name.replace(
                                                  'isobenzofuran', '2-benzofuran')
    sites = [locants[g.site] for g in own]
    if own:
        word = own[0].word
        if not word or any(g.word != word for g in own):
            raise Declined
        if len(own) > 1:
            multiplier = _COUNT[len(own)]
            word = (multiplier[:-1] if multiplier.endswith('a') and word[0] in 'ao' else multiplier) + word
        added = f'({skeleton.added}H)' if skeleton.added else ''
        if word[0] in 'aeiou':
            name = name.removesuffix('e')
        bare = len(own) == 1 and not any(w != 'N' for w, _ in prefixes) and not skeleton.indicated \
            and not skeleton.hydro and not skeleton.unsaturated and name.isalpha() and all(
                mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in system)
        name += word if bare else f'-{",".join(_loc_list(sites))}{added}-{word}'
    elif skeleton.added:
        raise Declined
    if skeleton.indicated:
        name = ','.join(f'{l}H' for l in skeleton.indicated) + '-' + name
    if skeleton.hydro:
        count = len(skeleton.hydro)
        full = count + len(skeleton.indicated) >= len(locants)
        words = {**_COUNT, 11: 'undeca', 12: 'dodeca', 13: 'trideca', 14: 'tetradeca'}
        hydro = words[count] + 'hydro'
        name = (hydro if full else ','.join(skeleton.hydro) + '-' + hydro) + (
            '-' if name[0].isdigit() else '') + name
    text = cite(prefixes, True)
    if text and name[0].isdigit():
        text += '-'
    ordered = sorted(prefixes, key=lambda p: (prefix_alphabetization_key(p[1]), _loc_key(p[0])))
    key = (_set_key(skeleton.indicated), _set_key(sites),
           _set_key(skeleton.hydro + skeleton.unsaturated + ((skeleton.added,) if skeleton.added else ())),
           _set_key(w for w, _ in prefixes), tuple(_loc_key(w) for w, _ in ordered), text + name)
    return key, text + name


def ring_prefix(mol, Chem, root, host):
    """phosphinan-4-yl, 1,3,2-dioxaborolan-2-yl: a branch attached at such a ring."""
    from .molecule_cache import mol_cache_dict
    system = next((r for r in _systems(mol) if root in r), frozenset())
    if not any(mol.GetAtomWithIdx(i).GetAtomicNum() not in _COMMON for i in system):
        return ''
    if any(a.GetFormalCharge() or a.GetNumRadicalElectrons() or a.GetIsotope()
           or int(a.GetChiralTag()) for a in mol.GetAtoms()) or any(
               int(b.GetStereo()) for b in mol.GetBonds()):
        return ''
    cache = mol_cache_dict(mol, 'heteroelement_ring_namer')
    try:
        if 'namer' not in cache:
            cache['namer'] = None
            cache['namer'] = _RingNamer(mol, Chem)
        namer = cache['namer']
        if namer is None or namer.centres:
            return ''
        place = (root, namer.order(root, host), host)
        rows = [namer.render(c, place) for c in namer.ring_candidates(namer.side(root, host), place)]
        return min(rows)[1] if rows else ''
    except (Declined, KeyError, IndexError):
        return ''


def _systems(mol):
    systems = []
    for ring in map(set, mol.GetRingInfo().AtomRings()):
        for other in [s for s in systems if s & ring]:
            systems.remove(other)
            ring |= other
        systems.append(ring)
    return systems
