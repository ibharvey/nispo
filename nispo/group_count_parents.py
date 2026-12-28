"""The parent with the maximum number of principal characteristic groups (P-44.1.1).

A general route may put the suffix on a chain although a ring bears more of the
hydroxy, oxo or amino groups, or on a ring although a chain bears more. The ring
name comes from the ring parents; the chain is named with a halogen in the place
of each ring arm, which is exchanged for the prefix of that arm.
"""
from __future__ import annotations

import re

_COUNT = {'': 1, 'di': 2, 'tri': 3, 'tetra': 4, 'penta': 5, 'hexa': 6}
_SUFFIX = re.compile(r"(?:-(?P<locants>[0-9a-z,′'^]+)-)?(?P<count>di|tri|tetra|penta|hexa)?(?P<kind>ol|one|amine)$")
_KIND = {'ol': 'alcohol', 'one': 'ketone', 'amine': 'amine'}


def _cited(name):
    """(suffix, number of the suffix groups) of a substitutive name, or None."""
    match = _SUFFIX.search(name)
    return None if match is None or ' ' in name else (match['kind'], _COUNT[match['count'] or ''])


def _ring_arms(mol, roots):
    """Bonds [(chain atom, ring atom)] from the acyclic carbon atoms around ``roots``."""
    seen, pending, cuts = set(), list(roots), []
    while pending:
        i = pending.pop()
        if i in seen:
            continue
        seen.add(i)
        for n in mol.GetAtomWithIdx(i).GetNeighbors():
            if n.IsInRing():
                cuts.append((i, n.GetIdx()))
            elif n.GetAtomicNum() == 6:
                pending.append(n.GetIdx())
    return cuts


def _supported(mol, Chem):
    from .acid_class_seniority import _nitro_charges

    return not (mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
                or not mol.GetRingInfo().NumRings()
                or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())
                or {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol))


def group_count_name(mol, Chem, name):
    """The name on the parent that bears more principal groups than the parent of ``name``, or ''."""
    from .component_mapping import mapped_general_branch
    from .extended_inventory import selection_inventory
    from .mapped_principal_general import mapped_principal_decision
    from .polyol_ester_words import _chain_groups
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_parent_name
    from .senior_class_repairs import _exchanged_name

    cited = _cited(name)
    if cited is None or not _supported(mol, Chem):
        return ''
    inventory = selection_inventory(mol)
    groups = inventory.principal
    if not inventory.supported or len(groups) <= cited[1] or {g.kind for g in groups} != {_KIND[cited[0]]}:
        return ''
    chain = frozenset(g.center for g in groups if not mol.GetAtomWithIdx(g.center).IsInRing())
    if len(groups) - len(chain) > cited[1]:
        new = ring_parent_name(mol, Chem, None, last_resort=True)
        found = _cited(new)
        if found is not None and found[0] == cited[0] and found[1] > cited[1]:
            return normalize_enclosing_marks(new)
    if len(chain) <= cited[1] or len(chain) > 6:
        return ''
    best = max(_chain_groups(mol, chain), key=len, default=())
    if len(best) <= cited[1]:
        return ''
    cuts = _ring_arms(mol, best)
    new = normalize_enclosing_marks(_exchanged_name(mol, Chem, cuts, [])) if cuts else ''
    found = _cited(new)
    if found is None or found[0] != cited[0] or found[1] <= cited[1]:
        # An arm bound by a double bond is a prefix of the shorter chain.
        method = mapped_principal_decision(mol, Chem, carbon_branch_resolver=mapped_general_branch)
        new = normalize_enclosing_marks(method.name) if method is not None else ''
        found = _cited(new)
    return new if found is not None and found[0] == cited[0] and found[1] > cited[1] else ''


_ADDED_HYDROGEN = re.compile(r"-(?P<locant>[0-9]+)\((?P<hydrogen>[0-9]+)H\)-one$")
_MONOCYCLE = re.compile(
    r"(?:(?:di|tetra|hexa|octa)hydro)?-?(?:[0-9]+(?:,[0-9]+)*[H-]+)*(?:furan|thiophen|pyrrol|pyrrolidin|pyrazol|imidazol|"
    r"(?:is)?oxazol|(?:iso)?thiazol|pyridin|pyridazin|pyrimidin|pyrazin|piperidin|piperazin|pyran|oxolan|oxan|thiolan|"
    r"thian|oxetan|azetidin|oxiran|benzene|phenol|cyclo(?:prop|but|pent|hex|hept|oct|non|dec)an?)")


def _polycyclic(mol):
    from .ring_parents import ring_components

    return [atoms for atoms, blocks in ring_components(mol)
            if sum(b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms and b.IsInRing()
                   for b in mol.GetBonds()) > len(atoms)]


def configured_ring_name(mol, Chem, name):
    """A configured ring compound named as its constitution is, or ''.

    P-44.2.1 (d): of rings with as many principal groups the one with more
    rings is senior. P-14.4 (c) and (d): the suffix has the low locant before
    the added hydrogen, furan-2(5H)-one.
    """
    from .modified_acid_names import split_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_parent_name

    if _cited(name) is None or not _supported(mol, Chem) or not any(
            a.GetChiralTag() for a in mol.GetAtoms()) and not any(b.GetStereo() for b in mol.GetBonds()):
        return ''
    added = _ADDED_HYDROGEN.search(name)
    late = added is not None and int(added['locant']) > int(added['hydrogen'])
    split = split_prefixes(re.sub(r"^\((?:[0-9a-z'′]*[RSrsEZ],?)+\)-", '', name))
    junior = split is not None and _MONOCYCLE.match(split[1]) is not None and any(
        any(n.GetIdx() not in atoms and n.GetAtomicNum() in {7, 8} for i in atoms for n in mol.GetAtomWithIdx(i).GetNeighbors())
        for atoms in _polycyclic(mol))
    if not late and not junior:
        return ''
    new = normalize_enclosing_marks(ring_parent_name(mol, Chem, None, last_resort=True))
    if _cited(new) is None or 'cyclo[' in new or _cited(new) < _cited(name) or _cited(new)[0] != _cited(name)[0]:
        return ''
    if junior:
        found = split_prefixes(re.sub(r"^\((?:[0-9a-z'′]*[RSrsEZ],?)+\)-", '', new))
        return new if found is not None and _MONOCYCLE.match(found[1]) is None else ''
    found = _ADDED_HYDROGEN.search(new)
    return new if found is not None and int(found['locant']) < int(added['locant']) else ''


_RING_ESTER = '[#6;!$([#6]=[O,S,N])][OX2;!R][CX3;!R](=[OX1])[#6,#7;R]'
_ASSEMBLY = re.compile(r"\[[0-9a-z^:,′'⁰-⁹¹²³]+-(?:bi|ter|quater)")


def _joined_rings(mol):
    """Whether a single bond joins two ring systems of equal size."""
    from .ring_parents import ring_components

    owner = {i: atoms for atoms, _blocks in ring_components(mol) for i in atoms}
    return any(not b.IsInRing() and len(owner.get(b.GetBeginAtomIdx(), ())) == len(owner.get(b.GetEndAtomIdx(), (0,)))
               for b in mol.GetBonds())


def assembly_ester_name(mol, Chem, name):
    """The ester or equal esters of an acid on a ring assembly, which ``name`` puts on one of its rings, or ''.

    P-28.2.1 and P-44.2.1 (d): the assembly has more rings than its component;
    P-44.1.1: it bears the acid groups of both; P-65.6.3.3.1: the ester takes
    the name of the acid.
    """
    from .class_followups import _ester_words, _matches, _name, _side
    from .formatting import multiply_component
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    if (not name.endswith(('carboxylate', 'benzoate')) or _ASSEMBLY.search(name.rpartition(' ')[2]) or not _supported(mol, Chem)
            or not _joined_rings(mol)):
        return ''
    rows = _matches(mol, _RING_ESTER)
    if not 1 <= len(rows) <= 4 or len(_matches(mol, '[CX3;!R](=[OX1])[OX2,OX1-]')) != len(rows):
        return ''
    organyls = {_arm(mol, Chem, root, link) for root, link, *_rest in rows}
    if len(organyls) != 1:
        return ''
    organyl = organyls.pop()
    copy, removed = Chem.RWMol(mol), set()
    for root, link, *_rest in rows:
        copy.GetAtomWithIdx(link).SetNoImplicit(False)
        removed |= _side(mol, root, link)
    acid = _name(copy, Chem, removed) if organyl else ''
    if (not _ASSEMBLY.search(acid) or not acid.endswith('carboxylic acid') or ' ' in acid.removesuffix(' acid')
            or 'carboxy' in acid.removesuffix('carboxylic acid')):
        return ''
    return normalize_enclosing_marks(_ester_words(acid, multiply_component(organyl, len(rows)) if len(rows) > 1 else organyl))


_ACYL_ON_RING = re.compile(r"(?:acetyl|anoyl).*(?:[)\]}][a-z]+an-1-one|(?<!one)(?<!ol)(?<!yl)(?<!amine))$")


def equal_alkanone_name(mol, Chem, name):
    """Two or more equal alkanoyl groups on one ring parent, 1,1′-(...diyl)di(ethan-1-one), or ''.

    P-51.3.1 (1) to (3): the identical ketones have one kind of bond and the
    same locants; P-15.3.1.2.1.2: the central ring may carry other prefixes.
    """
    from .centre_operations import _engine_name
    from .class_followups import _side
    from .constants import MULT, ROOTS
    from .extended_inventory import selection_inventory
    from .polyester_names import EsterSite
    from .polyol_ester_words import _lost_centres, _multivalent_text, _organyl_acid
    from .prefix_presentation import normalize_enclosing_marks

    if ' ' in name or not _ACYL_ON_RING.search(name) or not _supported(mol, Chem):
        return ''
    inventory = selection_inventory(mol)
    groups = inventory.principal
    if not inventory.supported or not 2 <= len(groups) <= 4 or {g.kind for g in groups} not in (
            {'ketone'}, {'pseudoketone'}):
        return ''
    sites, stems = [], set()
    for group in groups:
        centre = mol.GetAtomWithIdx(group.center)
        roots = [n for n in centre.GetNeighbors() if n.IsInRing()]
        if centre.IsInRing() or len(roots) != 1:
            return ''
        # An unbranched, unsubstituted alkanoyl group with its suffix at C-1.
        chain = [mol.GetAtomWithIdx(i) for i in _side(mol, group.center, roots[0].GetIdx()) - set(group.atoms)]
        stems.add(ROOTS.get(len(chain) + 1, ''))
        if len(stems) > 1 or not chain or '' in stems or any(
                a.GetAtomicNum() != 6 or a.IsInRing() or a.GetTotalNumHs() < 2 for a in chain):
            return ''
        sites.append(EsterSite(group.center, group.center, roots[0].GetIdx()))
    unit = _organyl_acid(mol, Chem, sites)
    if unit is None or _lost_centres(mol, Chem, unit) != {}:
        return ''
    ring, _locants = _multivalent_text(_engine_name(unit), len(sites))
    if not ring:
        return ''
    places = ','.join('1' + '′' * k for k in range(len(sites)))
    return normalize_enclosing_marks(f"{places}-({ring}){MULT[len(sites)]}({stems.pop()}an-1-one)")
