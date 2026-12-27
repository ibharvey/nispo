"""Unlike esters of one ring acid, and acids and anions of carbamic type.

P-65.6.3.3.2.1: '4-ethyl 2-methyl furan-2,4-dicarboxylate' gives every organyl
group the locant of its own acid group. The locant is read from the name of the
acid in which the ring atom beside that group is labelled with carbon-13.

P-65.2.1.4: carbamic acids and carbamates are named from their methyl esters.
"""
from __future__ import annotations

import re

from .analogue_configuration import mark_origins, with_original_descriptors
from .naming_methods import MethodDecision

_ORIGIN = '_nispoOriginalAtom'
_LABEL = re.compile(r'\((\d+[a-z]?)-13C\)')


def _whole(mol, name, atoms, rule):
    heavy = frozenset(a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
    return MethodDecision(name, 'functional-class', frozenset(atoms), heavy, rule,
                          component_roles=(('source-functional-graph', heavy, ()),))


def group_locants(mol, Chem, atoms, oxygens):
    """{ester oxygen: locant} for the acid on ``atoms``, {} for alike groups, or None.

    ``oxygens`` are the single-bonded oxygen atoms of its ester groups."""
    from .centre_operations import _engine_name
    hosts = {}
    for x in oxygens:
        acyl = next(n for n in mol.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() in atoms)
        host = [n for n in acyl.GetNeighbors() if n.GetAtomicNum() != 8]
        if len(host) != 1 or host[0].GetAtomicNum() != 6:
            return None
        hosts[x] = host[0].GetIdx()
    keep = set(atoms) | set(oxygens)
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    for x in oxygens:
        copy.GetAtomWithIdx(x).SetNoImplicit(False)
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        copy.RemoveAtom(i)
    unit = copy.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        return None
    unit = with_original_descriptors(mol, unit, Chem)
    if unit is None:
        return None
    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in unit.GetAtoms()}
    ranks = list(Chem.CanonicalRankAtoms(unit, breakTies=False))
    if len({ranks[index[h]] for h in hosts.values()}) == 1:
        return {}
    plain, found = _engine_name(unit), {}
    for x, host in hosts.items():
        labelled = Chem.Mol(unit)
        labelled.GetAtomWithIdx(index[host]).SetIsotope(13)
        name = _engine_name(labelled)
        labels = _LABEL.findall(name)
        if len(labels) != 1 or _LABEL.sub('', name).replace('--', '-') != plain:
            return None
        found[x] = labels[0]
    suffix = re.search(r'-(\d+[a-z]?(?:,\d+[a-z]?)+)-\w*carboxylic acid$', plain)
    if not suffix or sorted(suffix.group(1).split(',')) != sorted(found.values()):
        return None
    return found


def _configured_by_esters(mol, Chem, atoms):
    """[(atom, label)] of the acid centres that exist only by the unlike ester groups, or None."""
    from .stereochemistry import assigned_atom_stereochemistry
    unit = Chem.RWMol(mol)
    mark_origins(unit)
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in atoms), reverse=True):
        unit.RemoveAtom(i)
    part = unit.GetMol()
    if Chem.SanitizeMol(part, catchErrors=True):
        return None
    Chem.AssignStereochemistry(part, cleanIt=True, force=True)
    kept = {a.GetIntProp(_ORIGIN) for a in part.GetAtoms() if int(a.GetChiralTag())}
    return [(i, label) for i, label in assigned_atom_stereochemistry(mol, Chem, include_pseudo=True)
            if i in atoms and i not in kept]


def _with_centres(unit, name, centres):
    """``name`` with the descriptors of centres that ``unit`` does not have as such (P-91.3).

    The locant is that of a carbon-13 label. A centre with an equivalent atom
    would need a choice between two locants, so it is declined.
    """
    from rdkit import Chem

    from .centre_operations import _engine_name
    from .multiplicative_configuration import split_front, _locant_order
    ranks = list(Chem.CanonicalRankAtoms(unit, breakTies=False))
    index = {a.GetIntProp(_ORIGIN): a.GetIdx() for a in unit.GetAtoms()}
    plain, rows = _engine_name(unit), []
    for origin, label in centres:
        at = index[origin]
        if ranks.count(ranks[at]) != 1 or unit.GetAtomWithIdx(at).GetAtomicNum() != 6:
            return ''
        labelled = Chem.Mol(unit)
        labelled.GetAtomWithIdx(at).SetIsotope(13)
        marked = _engine_name(labelled)
        found = _LABEL.findall(marked)
        if len(found) != 1 or _LABEL.sub('', marked).replace('--', '-') != plain:
            return ''
        rows.append((found[0], label))
    front, rest = split_front(name)
    rows = sorted([*front, *rows], key=lambda row: _locant_order(row[0]))
    return f'({",".join(loc + label for loc, label in rows)})-{rest}' if rows else name


def mixed_ring_ester_decision(mol, Chem):
    from .acid_class_seniority import _nitro_charges
    from .centre_operations import _engine_name
    from .modified_acid_names import _competes
    from .noncarbon_acids import Declined, ester_words
    from .polyester_names import _anion, _components, _organyls, ester_sites
    if mol.GetNumHeavyAtoms() > 90 or mol.GetStereoGroups() or any(
            a.GetIsotope() or a.GetNumRadicalElectrons() or a.HasQuery() for a in mol.GetAtoms()):
        return None
    if {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol):
        return None
    sites = ester_sites(mol)
    if not sites or not 2 <= len(sites) <= 4:
        return None
    owned = {i for s in sites for i in (s.acyl, s.oxygen)} | {
        n.GetIdx() for s in sites for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() == 8}
    if _competes(mol, (), owned, 1):
        return None
    owner, parts = _components(mol, sites)
    if len({owner[s.acyl] for s in sites}) != 1 or len({owner[s.root] for s in sites}) != len(sites):
        return None
    hosts = [next((n for n in mol.GetAtomWithIdx(s.acyl).GetNeighbors() if n.GetAtomicNum() != 8), None)
             for s in sites]
    if any(h is None or not h.IsInRing() or h.GetAtomicNum() != 6 for h in hosts):
        return None
    first = {h.GetIdx() for h in hosts}
    ring = [set(r) for r in mol.GetRingInfo().AtomRings()]
    if not any(first <= r and any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in r) for r in ring):
        return None                 # carbocycles have their own writer
    texts = _organyls(mol, Chem, sites)
    if not texts or len(set(texts)) < 2:
        return None
    atoms = set(parts[owner[sites[0].acyl]]) - {s.oxygen for s in sites}
    centres = _configured_by_esters(mol, Chem, atoms)
    if centres is None:
        return None
    locants = group_locants(mol, Chem, atoms, [s.oxygen for s in sites])
    if locants is None:
        return None
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    keep = atoms | {s.oxygen for s in sites}
    for i in sorted((a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in keep), reverse=True):
        copy.RemoveAtom(i)
    unit = copy.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        return None
    unit = with_original_descriptors(mol, unit, Chem)
    anion = _anion(_engine_name(unit)) if unit is not None else ''
    if anion and centres:
        anion = _with_centres(unit, anion, centres)
    if not anion or ' ' in anion:
        return None
    try:
        words = ester_words([(locants.get(s.oxygen, ''), t) for s, t in zip(sites, texts)], not locants)
    except Declined:
        return None
    return _whole(mol, ' '.join([*words, anion]), [s.acyl for s in sites], 'P-65.6.3.3.2.1')


def carbamic_decision(mol, Chem):
    """R2N-COOH, R=N-COOH and their anions, by the name of the methyl ester."""
    from .centre_operations import _engine_name
    from .amine_oxide_names import _run
    from .modified_acid_names import split_prefixes
    query = Chem.MolFromSmarts('[NX3,NX2;+0;!R]-[CX3;!R](=[OX1])[OX2H1,OX1-]')
    rows = mol.GetSubstructMatches(query)
    if len(rows) != 1:
        return None
    _nitrogen, carbon, _oxo, oxygen = rows[0]
    charged = mol.GetAtomWithIdx(oxygen).GetFormalCharge() == -1
    copy = Chem.RWMol(mol)
    atom = copy.GetAtomWithIdx(oxygen)
    atom.SetFormalCharge(0)
    atom.SetNoImplicit(False)
    atom.SetNumExplicitHs(0)
    copy.AddBond(oxygen, copy.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
    ester = copy.GetMol()
    if Chem.SanitizeMol(ester, catchErrors=True) or any(a.GetFormalCharge() for a in ester.GetAtoms()):
        return None
    match = re.fullmatch(r'methyl (.*)carbamate', _engine_name(ester))
    if not match or ' ' in match.group(1):
        return None
    prefixes = match.group(1)
    if prefixes.startswith('N'):
        # The nitrogen atom is the only site, so it needs no locant (P-31.1.4.2.1).
        split = split_prefixes(prefixes + 'carbamate')
        if split is None or split[1] != 'carbamate' or any(where != 'N' for where, _ in split[0]):
            return None
        texts = [text for _, text in split[0]]
        if not charged or len(set(texts)) == 1:
            prefixes = _run(texts)
    elif charged and prefixes:
        # ethyl(phenyl)carbamate would read as an ester, so the anion keeps its locants.
        from .formatting import format_prefixes
        from .senior_class_repairs import _unlocanted

        split = _unlocanted(prefixes + 'carbamate')
        if split is not None and split[1] == 'carbamate' and len({text for _, text in split[0]}) > 1:
            prefixes = format_prefixes([('N', text) for _, text in split[0]], hierarchical_enclosures=True)
    return _whole(mol, prefixes + ('carbamate' if charged else 'carbamic acid'), [carbon], 'P-65.2.1.4')


_INFIXES = {16: 'thio', 34: 'seleno', 52: 'telluro'}


def _chalcogen_infix(numbers):
    """'thio', 'dithio', 'selenothio' or '' for the chalcogen atoms of one group (P-65.2.1.2)."""
    words = sorted(_INFIXES[n] for n in numbers if n != 8)
    return ('di' + words[0] if len(words) == 2 and words[0] == words[1] else ''.join(words))


def carbamic_ester_decision(mol, Chem):
    """Esters and anions of carbamic acid and its chalcogen analogues (P-65.2.1.2, P-65.6.3.3).

    The carbonic oxygen analogue is named, and the infix goes into its 'carbamate'."""
    from .acid_class_seniority import _nitro_charges
    from .amine_oxide_names import _run
    from .centre_operations import _engine_name
    from .modified_acid_names import split_prefixes
    from .noncarbon_acids import Declined, ester_words
    site = '[$([O,S,Se,Te;X2;!R][#6;!$([#6]=[O,S,Se,Te,N]);!$([#6]#N)]),$([S,Se,Te;X1;-]),$([OX1-][CX3]=[S,Se,Te])]'
    query = Chem.MolFromSmarts(f'[NX3,NX2;+0;!$(N~[!#6;!#1])]-[CX3;!R](=[O,S,Se,Te;X1])-{site}')
    rows = mol.GetSubstructMatches(query)
    if len(rows) != 1 or len(Chem.GetMolFrags(mol)) != 1:
        return None
    nitrogen, carbon, double, single = rows[0]
    if mol.GetAtomWithIdx(nitrogen).IsInRing():
        return None                 # a carboxylic acid of the ring
    link = mol.GetAtomWithIdx(single)
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()} - _nitro_charges(mol)
    if charged - {single} or any(a.GetIsotope() for a in (link, mol.GetAtomWithIdx(double))):
        return None
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in (double, single)]
    infix = _chalcogen_infix(numbers)
    if not infix and mol.GetAtomWithIdx(nitrogen).GetDegree() < 3:
        return None
    copy = Chem.RWMol(mol)
    mark_origins(copy)
    for i in (double, single):
        atom = copy.GetAtomWithIdx(i)
        atom.SetAtomicNum(8)
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
    if charged:
        copy.AddBond(single, copy.AddAtom(Chem.Atom(6)), Chem.BondType.SINGLE)
    unit = copy.GetMol()
    if Chem.SanitizeMol(unit, catchErrors=True):
        return None
    if infix:
        unit = with_original_descriptors(mol, unit, Chem)
        if unit is None:
            return None
    match = re.fullmatch(r'(\S+) (\S*)carbamate', _engine_name(unit))
    if not match:
        return None
    organyl, prefixes = match.groups()
    if prefixes.startswith('N'):
        # The nitrogen atom is the only site, so alike groups need no locant (P-31.1.4.2.1).
        split = split_prefixes(prefixes + 'carbamate')
        if split is None or split[1] != 'carbamate' or any(where != 'N' for where, _ in split[0]):
            return None
        texts = [text for _, text in split[0]]
        if len(set(texts)) == 1:
            prefixes = _run(texts)
        elif not infix:
            return None             # ethyl(phenyl)carbamate would read as an ester
    ending = f'carbamo{infix}ate' if infix else 'carbamate'
    ending = prefixes + ending
    if not charged:
        letter = link.GetSymbol() if numbers[0] != numbers[1] else ''
        try:
            organyl, = ester_words([(letter, organyl)], not letter)
        except Declined:
            return None
    return _whole(mol, ending if charged else f'{organyl} {ending}', [carbon], 'P-65.2.1.2')
