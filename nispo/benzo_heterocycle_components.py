"""Numbered heterocyclic fusion components built from their own graphs.

A benzene ring fused to a heteromonocycle of five or more members is one
component unless the pair already has a retained name (P-25.2.2.4, P-25.3.5).
Hantzsch-Widman monocycles (P-22.2.2.1) of five and seven to ten members
complete the ones that the component catalogue already supplies.
"""
from functools import lru_cache
from itertools import product
import re

_NAME = re.compile(r'\[(\d+(?:,\d+)*)\](benz.+)')
_MONOCYCLE = re.compile(r'(?:\[(\d+(?:,\d+)*)\])?[a-z]+?(ol|(?:ep|oc|on|ec)in)[eo]')
_CONTRACTED = (('furo', 'furan'), ('thieno', 'thiophene'), ('pyrano', 'pyran'))
_SIZES = (('ole', 5), ('furan', 5), ('ophene', 5), ('pyran', 6), ('epine', 7),
          ('ocine', 8), ('onine', 9), ('ecine', 10), ('ine', 6))


def _elements(name):
    """Heteroatoms to try for a component name, in their citation order."""
    heavy = tuple(number for number, stem in ((34, 'selen'), (52, 'tellur')) if stem in name)
    return (8, 16, *heavy, 7)


def benzo_prefix(name):
    """The fusion prefix of a benzo component, contracted as its monocycle is."""
    if _NAME.fullmatch(name) is None:
        return None
    for prefix, parent in _CONTRACTED:
        if name.endswith(parent):
            return name[:-len(parent)] + prefix
    return name[:-1] + 'o' if name.endswith('e') else None


def _parent_name(name):
    if not name.endswith('o'):
        return name
    for prefix, parent in _CONTRACTED:
        if name.endswith(prefix):
            return name[:-len(prefix)] + parent
    return name[:-1] + 'e'


def _graph(numbers, hydrogens, bonds, Chem):
    graph = Chem.RWMol()
    for number, count in zip(numbers, hydrogens, strict=True):
        atom = Chem.Atom(number)
        atom.SetNumExplicitHs(count)
        atom.SetNoImplicit(True)
        graph.AddAtom(atom)
    for left, right, aromatic, order in bonds:
        graph.AddBond(left, right, Chem.BondType.AROMATIC if aromatic else
                      Chem.BondType.DOUBLE if order == 2 else Chem.BondType.SINGLE)
    mol = graph.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except (ValueError, RuntimeError):
        return None
    return mol


@lru_cache(maxsize=1024)
def monocycle_component(name):
    """Resolve one five- or seven- to ten-membered heteromonocycle or its prefix."""
    from rdkit import Chem
    from .fusion_components import component_from_graph
    from .ring_state_parent import _hw_name, _reference_states

    match = _MONOCYCLE.fullmatch(name)
    if match is None:
        return None
    parent = name[:-1] + 'e'
    size = dict(_SIZES)[match[2] + 'e']
    positions = tuple(int(value) for value in (match[1] or '1').split(','))
    if (positions != tuple(sorted(set(positions))) or positions[0] != 1
            or positions[-1] > size or len(positions) > 4):
        return None
    edges = tuple((i, (i + 1) % size) for i in range(size))
    for elements in product(_elements(name), repeat=len(positions)):
        numbers = [6] * size
        for position, element in zip(positions, elements, strict=True):
            numbers[position - 1] = element
        spelled = re.sub(r'^(\d+(?:,\d+)*)-', r'[\1]', _hw_name(tuple(numbers), False))
        if spelled != parent:
            continue
        for hydrogens, _indicated, bonds in _reference_states(tuple(numbers), edges):
            mol = _graph(numbers, hydrogens, bonds, Chem)
            component = (component_from_graph(mol, {i: str(i + 1) for i in range(size)})
                         if mol is not None else None)
            if component is not None:
                return component
    return None


@lru_cache(maxsize=1024)
def _numbered(numbers, edges):
    """Name one benzo pair and return its component with locants per atom."""
    from rdkit import Chem
    from .fusion_components import component_from_graph
    from .fusion_state_skeletons import benzo_heterocycle_skeletons
    from .ring_state_parent import _reference_states

    states = _reference_states(numbers, edges)
    if not states:
        return None
    for hydrogens, _indicated, bonds in states:
        mol = _graph(numbers, hydrogens, bonds, Chem)
        if mol is None:
            continue
        rows = tuple(benzo_heterocycle_skeletons(mol))
        if not rows:
            continue  # Another mancude state can carry the named hydrogen form.
        parent, sequence, locants = rows[0][:3]
        located = re.fullmatch(r'([\d,]+)-(benz.+)', parent)
        if located is None:
            return None
        component = component_from_graph(mol, dict(zip(sequence, locants, strict=True)))
        if component is not None:
            return f'[{located[1]}]{located[2]}', component
    return None


@lru_cache(maxsize=1024)
def benzo_component(name):
    """Resolve a bracketed benzo-heterocycle parent or prefix."""
    name = _parent_name(name)
    match = _NAME.fullmatch(name)
    if match is None:
        return None
    size = next((size for ending, size in _SIZES if name.endswith(ending)), None)
    positions = tuple(sorted(int(value) for value in match[1].split(',')))
    if size is None or positions[-1] > size - 2 or len(set(positions)) != len(positions) or len(positions) > 4:
        return None
    count = size + 4
    # Atoms run round the perimeter: heterocycle, junction, benzo ring, junction.
    edges = tuple((i, (i + 1) % count) for i in range(count)) + ((size - 2, count - 1),)
    for elements in product(_elements(name), repeat=len(positions)):
        numbers = [6] * count
        for position, element in zip(positions, elements, strict=True):
            numbers[position - 1] = element
        numbered = _numbered(tuple(numbers), edges)
        if numbered is not None and numbered[0] == name:
            return numbered[1]
    return None


def benzo_pair(mol, atoms):
    """(name, component) for a benzene/heteromonocycle pair of faces in mol."""
    order = tuple(sorted(atoms))
    position = {atom: i for i, atom in enumerate(order)}
    edges = tuple((position[bond.GetBeginAtomIdx()], position[bond.GetEndAtomIdx()])
                  for bond in mol.GetBonds()
                  if bond.GetBeginAtomIdx() in position and bond.GetEndAtomIdx() in position)
    numbered = _numbered(tuple(mol.GetAtomWithIdx(atom).GetAtomicNum() for atom in order), edges)
    component = benzo_component(numbered[0]) if numbered is not None else None
    if (component is None or component.label_elements != numbered[1].label_elements
            or component.bonds != numbered[1].bonds):
        return None
    return numbered[0], component
