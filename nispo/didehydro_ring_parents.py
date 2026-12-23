"""P-31.2 didehydro forms of mancude ring parents.

A ring with a triple bond is read as its mancude parent after two hydrogen
atoms have been taken away. The parent rows and numberings are those of the
ordinary ring skeletons; hydro and didehydro locants are compared together
(P-31.1.4.2.4) before the detachable prefixes. Monocyclic carbocycles keep
their own rule: only benzene has a mancude name there.
"""
from __future__ import annotations

from .molecule_iteration import iter_atoms, iter_bonds
from .naming_methods import MethodDecision

RULE = 'P-31.2.1/P-31.2.4.1/P-31.1.4.2.4'
_MAX_ATOMS = 80


def _source_supported(mol):
    from .extended_inventory import selection_inventory

    if mol.GetNumHeavyAtoms() > _MAX_ATOMS or mol.GetStereoGroups():
        return False
    if any(atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or atom.GetIsotope()
           or int(atom.GetChiralTag()) or atom.GetAtomicNum() == 1 for atom in iter_atoms(mol)):
        return False
    if any(int(bond.GetStereo()) for bond in iter_bonds(mol)):
        return False
    inventory = selection_inventory(mol)
    return inventory.supported and not inventory.principal


def _capped_parent(mol, Chem, core):
    """The ring system with each triple bond read as a double bond."""
    capped = Chem.RWMol()
    position = {}
    for atom in core:
        position[atom] = capped.AddAtom(Chem.Atom(mol.GetAtomWithIdx(atom).GetAtomicNum()))
    for bond in mol.GetBonds():
        one, two = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if one in position and two in position:
            order = bond.GetBondType()
            capped.AddBond(position[one], position[two],
                           Chem.BondType.DOUBLE if order == Chem.BondType.TRIPLE else order)
    try:
        Chem.SanitizeMol(capped)
    except (ValueError, RuntimeError):
        return None
    return capped.GetMol()


def didehydro_ring_decision(mol, Chem):
    """Name a molecule whose only ring system is a didehydro mancude parent."""
    if not any(bond.GetBondTypeAsDouble() == 3 and bond.IsInRing() for bond in iter_bonds(mol)):
        return None
    from .component_mapping import mapped_branch
    from .constants import MULT
    from .formatting import format_prefixes, prefix_alphabetization_key
    from .mapped_ring_parents import mapped_references, ring_systems, skeletons
    from .parent_selection import locant_key

    working = Chem.Mol(mol)
    try:
        Chem.Kekulize(working, clearAromaticFlags=True)
    except (ValueError, RuntimeError):
        return None
    systems = tuple(ring_systems(mol))
    if len(systems) != 1 or not _source_supported(mol):
        return None
    core = tuple(sorted(systems[0]))
    monocyclic = len(mol.GetRingInfo().AtomRings()) == 1
    parent = _capped_parent(working, Chem, core)
    if parent is None:
        return None
    hydrogens, branches, owned = {}, [], set(core)
    for index, atom in enumerate(core):
        source = working.GetAtomWithIdx(atom)
        outside = [n.GetIdx() for n in source.GetNeighbors() if n.GetIdx() not in systems[0]]
        hydrogens[index] = source.GetTotalNumHs() + len(outside)
        for root in outside:
            if working.GetBondBetweenAtoms(atom, root).GetBondTypeAsDouble() != 1:
                return None
            text, atoms = mapped_branch(mol, Chem, root, atom)
            if not text or any(c.isspace() for c in text) or owned & set(atoms):
                return None
            owned |= set(atoms)
            branches.append((index, text, frozenset(atoms)))
    if len(owned) != mol.GetNumHeavyAtoms():
        return None

    best = None
    for row in skeletons(parent, Chem, range(len(core))):
        name, sequence, locants, _numbers, _edges, saturated = row[:6]
        if saturated or len(row) > 8:
            continue
        for reference in mapped_references(row):
            change = [hydrogens[atom] - count
                      for atom, count in zip(sequence, reference[0], strict=True)]
            if set(change) - {-1, 0, 1}:
                continue
            sites = [tuple(sorted((locants[i] for i, value in enumerate(change) if value == sign),
                                  key=locant_key)) for sign in (-1, 1)]
            if not sites[0] or any(len(group) not in {0, *MULT} for group in sites) or monocyclic and sites[1]:
                continue
            indicated = tuple(sorted((locants[i] for i in reference[1]), key=locant_key))
            numbered = dict(zip(sequence, locants, strict=True))
            prefixes = [(numbered[index], text) for index, text, _atoms in branches]
            def keys(labels):
                return tuple(sorted(map(locant_key, labels)))
            key = (keys(indicated), keys(sites[0] + sites[1]), keys(sites[0]),
                   keys(loc for loc, _text in prefixes),
                   tuple(locant_key(loc) for _text, loc in sorted(
                       (prefix_alphabetization_key(text), loc) for loc, text in prefixes)))
            words = [','.join(group) + '-' + MULT[len(group)] + word
                     for group, word in zip(sites, ('dehydro', 'hydro')) if group]
            stem = ('-' if name[0].isdigit() else '') + name
            if indicated:
                stem = '-' + ','.join(loc + 'H' for loc in indicated) + '-' + name
            complete = '-'.join(([format_prefixes(prefixes)] if prefixes else []) + words) + stem
            if best is None or (key, complete) < best[:2]:
                best = key, complete, tuple((core[atom], loc) for atom, loc in numbered.items())
    if best is None:
        return None
    _key, name, atom_locants = best
    return MethodDecision(
        name=name, method='substitutive', principal_centers=frozenset(),
        atoms=frozenset(owned), rule=RULE, atom_locants=atom_locants,
        component_roles=(('dehydro-parent', frozenset(core), atom_locants),
                         *((f'substituent:{text}', atoms, ()) for _index, text, atoms in branches)))
