"""Retained fused parents whose ring states need source-specific numbering."""

from functools import lru_cache

from .naming_methods import MethodDecision


# P-25.2.1 (Table 2.8) and P-25.2.2.2/.4: preferred names, with any fixed
# indicated hydrogen, for retained or "pheno" heterocyclic parents whose
# resources carry another spelling (phenoxarsine, selenochromene, arsindole
# without 1H).  Each maps to the OPSIN numbered frame it is taken from; the
# numbering is that frame's.  Alternative indicated-H states reuse the frame
# graph and numbering with the saturated position moved (same atom order).
_RESOURCE_FRAMES = {
    '1H-arsindole': ('arsindole', None),
    '3H-arsindole': ('arsindole', '[As]1=CCC2=CC=CC=C12'),
    '1H-phosphindole': ('phosphindole', None),
    '3H-phosphindole': ('phosphindole', 'P1=CCC2=CC=CC=C12'),
    '2H-isoarsindole': ('isoarsindole', None),
    '2H-isophosphindole': ('isophosphindole', None),
    '4H-arsinolizine': ('arsinolizine', None),
    '4H-phosphinolizine': ('phosphinolizine', None),
    'acridarsine': ('acridarsine', None),
    'acridophosphine': ('acridophosphine', None),
    '2H-1-benzoselenopyran': ('selenochromene', None),
    '4H-1-benzoselenopyran': ('selenochromene', '[Se]1C=CCC2=CC=CC=C12'),
    '2H-1-benzotelluropyran': ('tellurochromene', None),
    '4H-1-benzotelluropyran': ('tellurochromene', '[Te]1C=CCC2=CC=CC=C12'),
    '1H-2-benzoselenopyran': ('isoselenochromene', None),
    '1H-2-benzotelluropyran': ('isotellurochromene', None),
    'oxanthrene': ('oxanthrene', None),
    'thianthrene': ('thianthrene', None),
    'phenoxathiine': ('phenoxathiine', None),
    '10H-phenoselenazine': ('phenoselenazine', None),
    '10H-phenotellurazine': ('phenotellurazine', None),
    'phenazaphosphinine': ('phenophosphazine', None),
    'phenazarsinine': ('phenarsazine', None),
    '10H-phenoxaphosphinine': ('phenoxaphosphine', None),
    '10H-phenoxarsinine': ('phenoxarsine', None),
    '10H-phenoxastibinine': ('phenoxantimonine', None),
    '10H-phenothiarsinine': ('phenothiarsine', None),
}
_FRAME_ELEMENTS = frozenset({6, 7, 8, 15, 16, 33, 34, 51, 52})


def _bond_agnostic_query(Chem, mol):
    """Element-and-topology query in the template's own atom order."""
    atoms = list(range(mol.GetNumAtoms()))
    smarts = Chem.MolFragmentToSmiles(
        mol, atomsToUse=atoms, canonical=False, allHsExplicit=False,
        atomSymbols=[f'[#{a.GetAtomicNum()}]' for a in mol.GetAtoms()],
        bondSymbols=['~'] * mol.GetNumBonds())
    order = list(mol.GetPropsAsDict(includePrivate=True, includeComputed=True)['_smilesAtomOutputOrder'])
    query = Chem.MolFromSmarts(smarts)
    if query is None or len(order) != len(atoms):
        return None
    # SMARTS atom i is template atom order[i]; renumber to the template order.
    position = {template_idx: i for i, template_idx in enumerate(order)}
    return Chem.RenumberAtoms(query, [position[j] for j in atoms])


@lru_cache(maxsize=1)
def _templates():
    """(preferred name, frame graph, locants, bond-agnostic query) rows."""
    from rdkit import Chem
    from .parent_rules import _curated_fused_templates
    from .resource_templates import _read_json_records

    # P-25.2.1 Table 2.8 fixes both these parent graphs and indicated H.
    parents = {
        'perimidine': ('1H-perimidine', 'C1=Nc2cccc3cccc(c23)N1'),
        'selenoxanthene': ('9H-selenoxanthene', 'c1ccc2c(c1)Cc1ccccc1[Se]2'),
        'telluroxanthene': ('9H-telluroxanthene', 'c1ccc2c(c1)Cc1ccccc1[Te]2'),
    }
    templates = []
    for name, (preferred, smiles) in parents.items():
        canonical = Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
        for row in _curated_fused_templates(Chem):
            query, locants = row['mol'], row['locants']
            if (row['name'] == name and Chem.MolToSmiles(query) == canonical
                    and set(locants) == set(range(query.GetNumAtoms()))):
                templates.append((preferred, query, dict(locants), None))
                break
    records = {}
    for record in _read_json_records('opsin_retained_mono_fused_ring_templates.json'):
        records.setdefault(str(record.get('name', '')), record)
    for preferred, (source, variant) in _RESOURCE_FRAMES.items():
        record = records.get(source)
        if record is None:
            continue
        frame = Chem.MolFromSmiles(record['smiles'])
        locants = {int(i): str(v) for i, v in (record.get('locants') or {}).items()}
        if (frame is None or set(locants) != set(range(frame.GetNumAtoms()))
                or any(not a.IsInRing() for a in frame.GetAtoms())):
            continue
        if variant is not None:
            moved = Chem.MolFromSmiles(variant)
            # The variant must be the same numbered graph, atom for atom.
            if (moved is None or moved.GetNumAtoms() != frame.GetNumAtoms()
                    or any(a.GetAtomicNum() != b.GetAtomicNum()
                           for a, b in zip(frame.GetAtoms(), moved.GetAtoms()))
                    or {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in frame.GetBonds()}
                    != {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in moved.GetBonds()}):
                continue
            frame = moved
        generic = _bond_agnostic_query(Chem, frame)
        if generic is None:
            continue
        templates.append((preferred, frame, locants, generic))
    return tuple(templates)


@lru_cache(maxsize=1)
def _frame_sizes():
    return frozenset(query.GetNumAtoms() for _, query, _, _ in _templates())


def retained_fused_closed_decision(mol, Chem):
    """Admit fixed parent graphs and simple substitution at proved H sites.

    Each source atom's hydrogen budget and all external single bonds are
    checked. Other modifications and characteristic groups are left to the
    normal ring-state selection machinery.
    """
    if (mol.GetNumHeavyAtoms() > 48 or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetAtomicNum() not in {6, 7, 8, 9, 15, 16, 17, 33, 34, 35, 51, 52, 53}
                   or a.GetFormalCharge()
                   or a.GetIsotope() or a.GetNumRadicalElectrons()
                   or int(a.GetChiralTag()) or a.HasQuery() for a in mol.GetAtoms())
            or any(int(b.GetStereo()) or int(b.GetBondDir()) or b.HasQuery() for b in mol.GetBonds())):
        return None
    ring_atoms = [a for a in mol.GetAtoms() if a.IsInRing()]
    if (len(ring_atoms) not in _frame_sizes()
            or any(a.GetAtomicNum() not in _FRAME_ELEMENTS for a in ring_atoms)):
        return None
    from .formatting import format_prefixes, join_prefix_parent, prefix_alphabetization_key
    from .parent_selection import locant_key

    prefixes = {6: 'methyl', 9: 'fluoro', 17: 'chloro', 35: 'bromo', 53: 'iodo'}
    records = []
    for parent, frame, locants, generic in _templates():
        query = frame
        if frame.GetNumAtoms() != len(ring_atoms):
            continue
        for match in mol.GetSubstructMatches(generic if generic is not None else frame,
                                             uniquify=False, maxMatches=1000):
            core = frozenset(match)
            components, terms = [], []
            valid = True
            for qidx, idx in enumerate(match):
                qatom, atom = query.GetAtomWithIdx(qidx), mol.GetAtomWithIdx(idx)
                external = [a for a in atom.GetNeighbors() if a.GetIdx() not in core]
                if (atom.GetTotalNumHs(includeNeighbors=True) + len(external)
                        != qatom.GetTotalNumHs(includeNeighbors=True)):
                    valid = False
                    break
                for branch in external:
                    # Carbon, or the heteroatom that holds the parent's
                    # indicated hydrogen (1H-perimidine, 10H-phenoxarsinine).
                    allowed_host = (atom.GetAtomicNum() == 6
                                    or (qatom.GetAtomicNum() in {7, 15, 33, 51}
                                        and qatom.GetTotalNumHs(includeNeighbors=True) == 1))
                    if (not allowed_host or branch.GetAtomicNum() not in prefixes
                            or branch.GetDegree() != 1 or branch.IsInRing()
                            or mol.GetBondBetweenAtoms(idx, branch.GetIdx()).GetBondTypeAsDouble() != 1
                            or (branch.GetAtomicNum() == 6
                                and branch.GetTotalNumHs(includeNeighbors=True) != 3)):
                        valid = False
                        break
                    components.append(branch.GetIdx())
                    terms.append((locants[qidx], prefixes[branch.GetAtomicNum()]))
                if not valid:
                    break
            if (not valid or len(terms) > 2
                    or core | frozenset(components) != frozenset(range(mol.GetNumAtoms()))):
                continue
            citation = sorted({text for _, text in terms}, key=prefix_alphabetization_key)
            score = (tuple(sorted((locant_key(loc) for loc, _ in terms))),
                     tuple(tuple(sorted(locant_key(loc) for loc, name in terms if name == kind))
                           for kind in citation))
            name = join_prefix_parent(format_prefixes(terms), parent) if terms else parent
            records.append((score, name, core, tuple((idx, locants[qidx]) for qidx, idx in enumerate(match)),
                            tuple(components)))
    if not records:
        return None
    best = min(row[0] for row in records)
    winners = [row for row in records if row[0] == best]
    if len({row[1] for row in winners}) != 1:
        return None
    _, name, core, mapping, components = winners[0]
    heavy = frozenset(range(mol.GetNumAtoms()))
    roles = [('retained-fused-parent', core, mapping)]
    roles.extend(('substituent', frozenset((idx,)), ()) for idx in components)
    return MethodDecision(name, 'retained-parent', core, heavy, 'P-25.2.1/Table 2.8', mapping,
                          component_roles=tuple(roles))
