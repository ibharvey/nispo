"""The senior acid component of an ester with several acids of one class (P-65.6.3.3.4.2).

The acids are compared as parents: ring before chain, then the ring or the chain
(P-44), multiple bonds (P-44.4.1.1), the number and the locants of the prefixes
(P-45.2) and the letters of the names (P-45.5). Phenyl 3-(benzoyloxy)benzoate
stands on the substituted benzoic acid.
"""
from __future__ import annotations

import re

_UNSATURATED = re.compile(r'-(?P<at>[0-9,]+)-(?P<count>di|tri|tetra|penta|hexa|hepta)?(?P<kind>en|yn)(?=oate|-[0-9])')
_ASSEMBLY = re.compile(r"\[[0-9a-z,'′]+-(?:bi|ter|quater)[a-z(]+\]-[0-9]+[a-z]?['′]*-yl$")
_COUNT = {None: 1, 'di': 2, 'tri': 3, 'tetra': 4, 'penta': 5, 'hexa': 6, 'hepta': 7}
_SEVERAL = re.compile(r'(?:di|tri|tetra)yl |'
                      r' (?!tri(?:dec|cos|acont)|tetra(?:dec|cos|cont|tri))(?:di|tri|tetra|bis|tris|tetrakis)[a-z(\[{]*[^ ]*ates?[)\]}]*$')


def _chain_facts(parent):
    """(minus the length, minus the multiple bonds, minus the double bonds, their locants) of a chain acid, or None."""
    from .constants import ROOTS

    if parent == 'acetate':
        return -2, 0, 0, ()
    root = next((r for r in sorted(ROOTS.values(), key=len, reverse=True) if parent.startswith(r)), None)
    if root is None or not re.fullmatch(root + r'(?:anoate|a?(?:-[0-9,]+-(?:di|tri|tetra|penta|hexa|hepta)?(?:en|yn))+oate)', parent):
        return None
    size = next(n for n, r in ROOTS.items() if r == root)
    bonds = [(m['kind'], _COUNT[m['count']], tuple(map(int, m['at'].split(',')))) for m in _UNSATURATED.finditer(parent)]
    return (-size, -sum(n for _k, n, _at in bonds), -sum(n for k, n, _at in bonds if k == 'en'),
            tuple(sorted(at for _k, _n, row in bonds for at in row)))


def _prefix_facts(rows):
    """P-45.2.1 to P-45.2.3 for the prefixes of an acid."""
    from .ring_frames import locant_key

    locants = [locant_key(loc or '2') for loc, _text in rows]
    return -len(rows), sorted(locants), locants


def _acid_facts(mol, site, anion):
    """The key that ranks the acid of ``site`` among the acids of one class, or None."""
    from .like_ring_parents import _FRONT, spelling_key
    from .modified_acid_names import split_prefixes
    from .polyester_names import _ring_key
    from .senior_class_repairs import _unlocanted

    host = next((n for n in mol.GetAtomWithIdx(site.acyl).GetNeighbors() if n.GetAtomicNum() == 6), None)
    text = _FRONT.sub('', anion, count=1)
    split = split_prefixes(text)
    if host is None or split is None or ' ' in anion:
        return None
    rows, parent = split
    if not rows and parent.endswith('acetate') and parent != 'acetate':
        rows, parent = _unlocanted(text.removesuffix('acetate') + 'acetic acid') or ((), '')
        parent = 'acetate' if parent == 'acetic acid' else ''
    if host.IsInRing():
        from .polyol_ester_words import _ring_system

        ring = _ring_system(mol, host.GetIdx())
        bonds = [b for b in mol.GetBonds() if b.GetBeginAtomIdx() in ring and b.GetEndAtomIdx() in ring and b.IsInRing()]
        double = sum(b.GetBondTypeAsDouble() == 2 for b in bonds) + sum(b.GetIsAromatic() for b in bonds) / 2
        facts = (*_ring_key(mol, host.GetIdx()), -double - sum(b.GetBondTypeAsDouble() == 3 for b in bonds), -double)
        joint = re.search(r'-([0-9]+[a-z]?)-carboxylate$', parent)
        facts += (int(re.match('[0-9]+', joint[1])[0]) if joint else 1,)
    else:
        chain = _chain_facts(parent)
        if chain is None:
            return None
        facts = (1, *chain)
    return facts, _prefix_facts(rows), spelling_key(anion)


def _acids(mol, Chem, sites):
    """({site: key}, {site: anion}) of the acids that may be senior, or None."""
    from .polyester_names import _ring_key
    from .polyol_ester_words import _anion

    def host(site):
        return next((n.GetIdx() for n in mol.GetAtomWithIdx(site.acyl).GetNeighbors() if n.GetAtomicNum() == 6), None)
    if any(host(site) is None for site in sites):
        sites = [site for site in sites if host(site) is not None]      # P-65.1.8: formic acid is last
    rough = {site: _ring_key(mol, host(site)) for site in sites}
    if not rough:
        return None
    rings = [key for key in rough.values() if not key[0]]
    rivals = [site for site in sites if not rings or rough[site] == min(rings)]
    keys, anions = {}, {}
    for site in rivals:
        anions[site] = _anion(mol, Chem, site)
        key = _acid_facts(mol, site, anions[site]) if anions[site] else None
        if key is None:
            return None
        keys[site] = key
    return keys, anions


def _apart(mol, sites, tied):
    """The one senior acid group of a compound whose acid groups are on two parents of one component, or ().

    Methyl 2-[3-(methoxycarbonyl)benzoyl]benzoate has two monobasic acids, not one dibasic acid.
    """
    from .polyester_names import _components
    from .polyol_ester_words import _ring_system

    owner, _parts = _components(mol, sites)
    hosts = [next((n.GetIdx() for n in mol.GetAtomWithIdx(site.acyl).GetNeighbors() if n.GetAtomicNum() == 6), None)
             for site in sites]
    if len(tied) != 1 or any(host is None or not mol.GetAtomWithIdx(host).IsInRing() for host in hosts) or len(
            {frozenset(_ring_system(mol, host)) for host in hosts}) != len(sites):
        return ()
    site, = tied
    return (site,) if sum(owner[other.oxygen] == owner[site.oxygen] for other in sites) == 1 else ()


def senior_acid_ester_name(mol, Chem, name):
    """The name of the ester on its senior acid when ``name`` cites a junior acid of the same class, or ''."""
    from .like_ring_parents import _presented, spelling_key
    from .polyol_ester_words import _anion, _senior_groups, _sites, first_polyvalent_ester
    from .senior_inorganic_esters import _arm

    organyl, _space, cited = name.rpartition(' ')
    if not organyl or not cited.endswith(('oate', 'acetate', 'carboxylate', 'formate')) or _SEVERAL.search(name) or (
            ' ' in organyl or 'phane' in cited):
        return ''
    sites = _sites(mol, Chem, 160)
    if not sites or any(mol.GetAtomWithIdx(site.acyl).GetAtomicNum() != 6 for site in sites) or len(sites) > 6:
        return ''
    found = _acids(mol, Chem, sites)
    if found is None:
        return ''
    keys, anions = found
    best = min(key[:2] for key in keys.values())
    tied = {site for site in keys if keys[site][:2] == best}
    junior = (max(key[:2] for key in keys.values()), 1)
    groups = _senior_groups(mol, sites, {site: (keys[site][:2], 0) if site in keys else junior for site in sites})
    if groups and len(groups[0]) > 1:
        return first_polyvalent_ester(mol, Chem, groups)       # P-65.6.3.3.3: every ester group of the one polyol
    # P-45.5 would compare the complete names; the alcoholic component, too, has its order of seniority.
    here = spelling_key(cited)[0]
    if any(spelling_key(_presented(anions[site]))[0] == here for site in tied) or not any(
            text and spelling_key(_presented(text))[0] == here for text in (
                anions.get(site) or _anion(mol, Chem, site) for site in sites if site not in tied)):
        return ''
    group = groups[0] if len(groups) == 1 else _apart(mol, sites, tied)
    if not group:
        return ''
    organyl = _arm(mol, Chem, group[0].root, group[0].oxygen)
    return _presented(f'{organyl} {anions[group[0]]}') if organyl else ''


def _organyl_facts(mol, site, text):
    """The key of an organyl group among groups of one ring or chain length, or None (P-44.4, P-45.2, P-45.5)."""
    from .like_ring_parents import _FRONT, spelling_key
    from .modified_acid_names import split_prefixes
    from .polyol_ester_words import _ring_system
    from .ring_frames import locant_key

    split = split_prefixes(_FRONT.sub('', text, count=1))
    if split is None or not split[1].endswith('yl'):
        return None
    rows, parent = split
    atoms = _ring_system(mol, site.root) if mol.GetAtomWithIdx(site.root).IsInRing() else ()
    bonds = [b for b in mol.GetBonds() if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms and b.IsInRing()]
    double = sum(b.GetBondTypeAsDouble() == 2 for b in bonds) + sum(b.GetIsAromatic() for b in bonds) / 2
    if not atoms:
        double = parent.count('en') + parent.count('yn')
    joint = re.search(r'-([0-9]+[a-z]?)-yl$', parent)
    locants = [locant_key(loc or '1') for loc, _text in rows]
    return (-double, locant_key(joint[1] if joint else '1'), -len(rows), sorted(locants), locants), spelling_key(text)


def senior_organyl_ester_name(mol, Chem, name):
    """The ester of two equal acids on the senior one of two like alcoholic components, or '' (P-65.6.3.3.4.2).

    More substituents, then lower locants, then the letters decide: 6-[4-(acetyloxy)phenyl]pyridin-3-yl acetate
    stands on the senior ring, which the graph key alone finds.
    """
    from .like_ring_parents import _presented, spelling_key
    from .polyol_ester_words import _anion, _senior_groups, _sites
    from .senior_inorganic_esters import _arm

    organyl, _space, cited = name.rpartition(' ')
    if not organyl or ' ' in organyl or not cited.endswith(('oate', 'acetate', 'carboxylate', 'formate')) or (
            _SEVERAL.search(name) or 'phane' in name):
        return ''
    sites = _sites(mol, Chem, 160)
    if not sites or len(sites) > 6 or any(mol.GetAtomWithIdx(site.acyl).GetAtomicNum() != 6 for site in sites):
        return ''
    anions = {site: _anion(mol, Chem, site) for site in sites}
    here = spelling_key(cited)
    alike = {site for site, text in anions.items() if text and spelling_key(_presented(text)) == here}
    if len(alike) < 2:
        return ''
    groups = _senior_groups(mol, sites, {site: site not in alike for site in sites})
    tied = [group[0] for group in groups if len(group) == 1]
    if not 2 <= len(tied) < 5 or not alike.issuperset(tied):
        return ''
    rows = []
    for site in tied:
        text = _arm(mol, Chem, site.root, site.oxygen)
        facts = _organyl_facts(mol, site, text) if text else None
        if facts is None or _ASSEMBLY.search(text):
            return ''               # both groups on one ring assembly belong to its -diyl component
        rows.append((facts, _presented(f'{text} {anions[site]}')))
    rows.sort(key=lambda row: row[0])
    best = rows[0][1]
    return best if name != best and any(name == text for _facts, text in rows[1:]) else ''
