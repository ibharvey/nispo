"""Preferred stereodescriptors in a delivered full-mode name (P-91 to P-93).

The naming code cites the relation of two pseudoasymmetric ring atoms with
``(cis)-`` or ``(trans)-``. Those words are for general nomenclature
(P-91.2.1.2.1); the preferred name cites the CIP labels ``r`` and ``s`` of both
atoms with their locants (P-92.6, P-93.5.1.1.2). This step runs once, on the
finished name. The labels come from the whole input graph and the locants from
the ring itself. A relation that cannot be tied to one ring of the graph keeps
its general form, which is correct although not preferred.

A descriptor also loses its locant when the component it describes has one
possible stereocentre and is cited without locants (P-14.3.4.2, P-14.3.4.6),
as in ``(R)-chloro(phenyl)acetic acid``.
"""
from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
import re

from .cited_locants import lowest_cited_locants
from .constants import ROOTS
from .formatting import _LOCANTED_NUCLIDE, _simple_isotope_prefix
from .stereochemistry import (
    pseudoasymmetric_cycle_descriptors,
    relative_monocycle_configuration,
)

_NAMING = ContextVar("nispo_configuration_naming", default=False)

_RELATIVE = re.compile(r"\((cis|trans)\)-")
_BRACKETED_HALOGEN = re.compile(r"\[(\d+(?:F|Cl|Br|I))\](?=fluoro|chloro|bromo|iodo)")
_RING_ROOT = "|".join(sorted((root for size, root in ROOTS.items() if size >= 3),
                             key=len, reverse=True))
_CYCLE = re.compile(rf"(?<!bi)(?<!tri)(?<!spiro)cyclo({_RING_ROOT})(?=an|yl)")
# P-29.2: cyclohexyl, also with a nuclide. A second free valence keeps locants.
_CYCLOALKYL = re.compile(rf"(?<=[a-z)\]}}])(?<!bi)(cyclo(?:{_RING_ROOT}))an-1-yl(?=[)\]}} ]|oxy|$)")
_RING_SIZE = {root: size for size, root in ROOTS.items()}


@contextmanager
def outermost_name():
    """Tell a delivered name from the name of a fragment inside another name.

    Fragment names are joined and checked by writers that read the internal
    descriptors, so only the outermost name is rewritten.
    """
    outermost = not _NAMING.get()
    token = _NAMING.set(True)
    try:
        yield outermost
    finally:
        _NAMING.reset(token)


def _component_text(name, start, spaces=False):
    """The depth-zero letters and locants of the component that starts here."""
    depth, text = 0, []
    for char in name[start:]:
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
            if depth < 0:
                break
        elif char == " " and not depth and not spaces:
            break
        text.append(char if not depth and char not in ")]}" else "·")
    return "".join(text)


_ETHENE_BOND = re.compile(r"\(1([EZ])\)-")
_SOLE_CENTRE = re.compile(r"(?:(?<=[(\[{ ])|^)\((?P<locant>[12])(?P<label>[RSrs])\)-")
_SOLE_CENTRE_PARENT = {
    "1": re.compile(r"[^0-9]*meth(?:yl|ane|anol|anethiol|aneselenol|ane(?:dithio|diseleno)?peroxol)"),
    "2": re.compile(r"[^0-9]*acet(?:ic acid|ate|aldehyde|onitrile|yl)"),
}


def _omit_sole_centre_locants(name):
    """Drop the locant of the only centre of an unlocanted C1 or C2 parent."""
    def rewrite(match):
        text = _component_text(name, match.end(), spaces=True)
        return (f"({match['label']})-"
                if _SOLE_CENTRE_PARENT[match["locant"]].fullmatch(text) else match[0])

    return _SOLE_CENTRE.sub(rewrite, name)


_ACETIC_WORD = re.compile(
    r"(?:^|(?<= ))(?P<label>\(2?[RSrs]\)-)?(?P<prefixes>2(?:,2)*-\S+)"
    r"(?P<parent>acetic acid|acetate|acetaldehyde|acetonitrile)$")
_PREFIX_LOCANTS = re.compile(r"2(?:,2)*-")


def _enclosed_end(text, start):
    """The index after the group that opens at ``start``."""
    depth = 0
    for index in range(start, len(text)):
        if text[index] in "([{":
            depth += 1
        elif text[index] in ")]}":
            depth -= 1
            if not depth:
                return index + 1
    return -1


def _omit_acetic_prefix_locants(name):
    """P-14.3.4.6: only one atom of these parents can carry a prefix.

    Rewrite the prefixes of a last word such as ``2-(A)-2-(B)acetic acid``.
    Every prefix must have the locant 2, otherwise the word is not changed.
    """
    word = _ACETIC_WORD.search(name)
    if word is None:
        return name
    text, position, units = word["prefixes"], 0, []
    while position < len(text):
        cited = _PREFIX_LOCANTS.match(text, position)
        if cited is None:
            return name
        letters = re.compile(r"[a-z]*").match(text, cited.end())
        end = letters.end()
        if end < len(text) and text[end] in "([{":
            nuclide = _LOCANTED_NUCLIDE.match(text, end) and not letters[0]
            end = _enclosed_end(text, end)
            if nuclide:
                end = re.compile(r"[a-z]*").match(text, end).end()
            unit = text[cited.end():end]
        else:
            unit = letters[0]
            if units and "," in cited[0]:
                return name
            if units:
                unit = f"({unit})"
        if _LOCANTED_NUCLIDE.match(unit) and _simple_isotope_prefix(unit):
            unit = f"[{unit}]"
        if not unit or end < 0 or end < len(text) and text[end] != "-":
            return name
        units.append(unit)
        position = end + 1
    return name[:word.start()] + (word["label"] or "") + "".join(units) + word["parent"]


def _carbocycle_units(mol, Chem):
    """Saturated carbocycles whose only substituted atoms are two labelled atoms."""
    units = []
    for ring in mol.GetRingInfo().AtomRings():
        members = set(ring)
        if any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in ring):
            continue
        substituted = {i for i in ring if any(
            n.GetIdx() not in members and n.GetAtomicNum() > 1
            for n in mol.GetAtomWithIdx(i).GetNeighbors())}
        if len(substituted) != 2:
            continue
        labels = pseudoasymmetric_cycle_descriptors(mol, Chem, substituted)
        relation = relative_monocycle_configuration(mol, Chem, ring) if labels else ""
        if not relation:
            continue
        first, second = (ring.index(i) for i in substituted)
        distance = abs(first - second)
        units.append((len(ring), relation, 1 + min(distance, len(ring) - distance), labels))
    return units


def _cites(name, start, locant, text):
    """Whether the component from ``start`` has the prefix ``text`` at ``locant``."""
    prefix = re.compile(rf"(?<![\d,']){locant}-[(\[{{]?{re.escape(text)}")
    depth = 0
    for index in range(start, len(name)):
        if not depth and prefix.match(name, index):
            return True
        if name[index] in "([{":
            depth += 1
        elif name[index] in ")]}":
            depth -= 1
            if depth < 0:
                break
    return False


def _first_locant_atom(mol, Chem, name, match, labels, second):
    """The atom numbered 1 in a ring whose two labels differ.

    A substituent prefix is numbered from its attachment atom. A parent ring
    is identified by the prefix cited with one of its two locants.
    """
    from .component_mapping import mapped_branch

    attached, cited = set(), {1: set(), second: set()}
    for root in labels:
        ring_atoms = {i for ring in mol.GetRingInfo().AtomRings() if root in ring for i in ring}
        for neighbor in mol.GetAtomWithIdx(root).GetNeighbors():
            outside = neighbor.GetIdx()
            if outside in ring_atoms or neighbor.GetAtomicNum() <= 1:
                continue
            text, _atoms = mapped_branch(mol, Chem, root, outside)
            if text and name.startswith(text, match.start()):
                attached.add(root)
            text, _atoms = mapped_branch(mol, Chem, outside, root)
            for locant, atoms in cited.items():
                if text and _cites(name, match.end(), locant, text):
                    atoms.add(root)
    if len(attached) == 1:
        return attached.pop()
    if len(cited[1]) == 1:
        return cited[1].pop()
    if len(cited[second]) == 1:
        return next(i for i in labels if i not in cited[second])
    return None


def _preferred_unit(mol, Chem, name, match, units):
    body = _component_text(name, match.end())
    cycles = _CYCLE.findall(body)
    if not cycles:
        return None
    size = _RING_SIZE[cycles[-1]]
    choices = {}
    for ring_size, relation, second, labels in units:
        if ring_size == size and relation == match[1]:
            choices.setdefault((second, tuple(sorted(labels.values()))), []).append(labels)
    if len(choices) != 1:
        return None
    (second, values), owners = next(iter(choices.items()))
    if not re.search(rf"(?<!\d){second}(?=[-,])", body):
        return None
    if values[0] == values[1]:
        return f"(1{values[0]},{second}{values[1]})-"
    texts = set()
    for labels in owners:
        first = _first_locant_atom(mol, Chem, name, match, labels, second)
        if first is not None:
            other = next(i for i in labels if i != first)
            texts.add(f"(1{labels[first]},{second}{labels[other]})-")
    return texts.pop() if len(texts) == 1 else None


_BOND_LABEL = re.compile(r"(?<=[(,])(\d*'*[a-z]?'*)([EZ])(?=[,)])")
_DESCRIPTOR_LIST = re.compile(r"\((\d+[a-z]?(?:[RSrsEZ]|Ξ|seqCis|seqTrans)"
                              r"(?:,\d+[a-z]?(?:[RSrsEZ]|Ξ|seqCis|seqTrans))+)\)-")


def unknown_bond_presentation(mol, Chem, name, name_of):
    """P-91.2.1.2.1: cite a double bond that is drawn as unknown with ``Ξ``.

    An ordinary bond without a configuration stays implicit. Only a bond that
    the input marks as unknown gets the descriptor. The Z and E isomers are
    named, and their common name shows the place of the descriptor.
    """
    unknown = [b.GetIdx() for b in mol.GetBonds()
               if b.GetStereo() == Chem.BondStereo.STEREOANY
               and b.GetBondType() == Chem.BondType.DOUBLE]
    if not name or not unknown:
        return name
    names = []
    for stereo in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS):
        isomer = Chem.Mol(mol)
        for index in unknown:
            bond = isomer.GetBondWithIdx(index)
            sides = [min((n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() != other.GetIdx()),
                         default=None)
                     for atom, other in ((bond.GetBeginAtom(), bond.GetEndAtom()),
                                         (bond.GetEndAtom(), bond.GetBeginAtom()))]
            if None in sides:
                return name
            bond.SetStereoAtoms(*sides)
            bond.SetStereo(stereo)
        isomer = Chem.MolFromSmiles(Chem.MolToSmiles(isomer))
        names.append(name_of(isomer) if isomer is not None else "")
    first, second = (_BOND_LABEL.split(text) for text in names)
    if len(first) != len(second) or not all(names):
        return name
    changed = [i for i, (a, b) in enumerate(zip(first, second)) if a != b]
    if len(changed) != len(unknown) or any(i % 3 != 2 for i in changed):
        return name
    for i in changed:
        first[i] = "Ξ"
    return "".join(first)


def _sequence_rule_bonds(mol, Chem, name):
    """P-93.4.2.1.1: seqCis and seqTrans where only configurations differ.

    The labeler writes ``z`` and ``e`` for a double bond whose ends are ranked
    by the last sequence rules. A name that also has other double bonds is
    left with its general descriptors, because the text does not tell them
    apart.
    """
    centres = sum(1 for atom in mol.GetAtoms() if int(atom.GetChiralTag()))
    configured = [bond for bond in mol.GetBonds() if int(bond.GetStereo())]
    if centres + len(configured) < 3 or not configured:
        return name
    from rdkit.Chem import rdCIPLabeler

    graph = Chem.Mol(mol)
    for item in (*graph.GetAtoms(), *graph.GetBonds()):
        item.ClearProp("_CIPCode")
    try:
        rdCIPLabeler.AssignCIPLabels(graph, maxRecursiveIterations=1_000_000)
    except (ValueError, RuntimeError):
        return name
    labels = [bond.GetProp("_CIPCode") for bond in graph.GetBonds() if bond.HasProp("_CIPCode")]
    cited = _BOND_LABEL.findall(name)
    if (not labels or len(set(labels)) != 1 or labels[0] not in {"z", "e"}
            or len(cited) != len(labels)
            or {label for _locant, label in cited} != {labels[0].upper()}):
        return name
    word = "seqCis" if labels[0] == "z" else "seqTrans"
    return _BOND_LABEL.sub(lambda match: match[1] + word, name)


def _ascending_descriptors(match):
    """P-91.3: the descriptors of one component in the order of their locants."""
    def key(descriptor):
        locant, letter = re.match(r"(\d+)((?:[a-z](?=[RSrsEZΞ]))?)", descriptor).groups()
        return int(locant), letter

    return "(" + ",".join(sorted(match[1].split(","), key=key)) + ")-"


def preferred_configuration_presentation(mol, Chem, name):
    """Write the preferred descriptors of a finished full-mode name."""
    if "E" in name or "Z" in name:
        name = _sequence_rule_bonds(mol, Chem, name)
        name = _DESCRIPTOR_LIST.sub(_ascending_descriptors, name)
    name = _nuclide_descriptors(mol, name)
    name = _relative_to_labels(mol, Chem, name)
    if "an-1-yl" in name:
        name = _CYCLOALKYL.sub(r"\1yl", name)
    if "ethen" in name:
        name = _omit_ethenyl_locants(name)
    if "2-" in name:
        name = _omit_acetic_prefix_locants(name)
    name = lowest_cited_locants(name)
    return _omit_sole_centre_locants(name) if ")-" in name else name


def _omit_ethenyl_locants(name):
    """(E)-2-phenylethen-1-yl: the bond of a monovalent ethenyl prefix has no
    cited locant, so neither has its descriptor (P-93.4.2.1.1)."""
    out, start = [], 0
    for match in _ETHENE_BOND.finditer(name):
        if _component_text(name, match.end()).endswith(('ethen-1-yl', 'ethenyl')):
            out += [name[start:match.start()], f"({match[1]})-"]
            start = match.end()
    return "".join(out) + name[start:]


def _nuclide_descriptors(mol, name):
    """P-82.2.1: parentheses for a nuclide, and no count of one where the
    cited position has a single hydrogen.

    Square brackets denote an isotopically labelled compound (P-83), which a
    molecular graph never expresses.
    """
    if "[" in name:
        name = _BRACKETED_HALOGEN.sub(r"(\1)", name)
    for mass in ("2", "3"):
        if f"{mass}H1" not in name:
            continue
        hosts = [n for a in mol.GetAtoms() if a.GetAtomicNum() == 1 and a.GetIsotope() == int(mass)
                 for n in a.GetNeighbors()]
        if hosts and all(n.GetTotalNumHs(includeNeighbors=True) == 1 for n in hosts):
            name = re.sub(rf"([(,][^(),]*-{mass}H)1(?=[,)])", r"\1", name)
    return name


def _relative_to_labels(mol, Chem, name):
    """Replace cis/trans of pseudoasymmetric ring atoms by locanted r/s."""
    if "(cis)-" not in name and "(trans)-" not in name:
        return name
    units = _carbocycle_units(mol, Chem)
    if not units:
        return name
    pieces, end = [], 0
    for match in _RELATIVE.finditer(name):
        text = _preferred_unit(mol, Chem, name, match, units)
        if text:
            pieces += [name[end:match.start()], text]
            end = match.end()
    return "".join(pieces) + name[end:]
