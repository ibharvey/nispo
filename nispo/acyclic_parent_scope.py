"""Which acyclic parent a neutral molecule may take: hydride, 'a' chain or carbon chain.

A chain that crosses heteroatoms is a skeletal replacement parent, and
P-51.4.1 admits one only when it holds four or more heterounits between
permitted terminal atoms. Below that threshold the parent is a substituted
heteroatom hydride where one is senior to carbon (P-44.1.2, for example a
silane or a disiloxane), and otherwise the senior carbon chain (P-44.3), whose
ether, sulfide and amine arms are prefixes.

Both the full and the fast writer use these paths. The module selects atoms
only; each writer renders its own prefixes. It leaves charged and radical
molecules to their own rules.
"""
from __future__ import annotations

import re

from .constants import ROOTS
from .formatting import prefix_alphabetization_key
from .heterane_parent_hydrides import _ALTERNATION_ORDER, _A_TERM, _HYDRIDE, _NUMERAL, _elide
from .molecule_cache import mol_cache_get, mol_cache_set

REPLACEMENT_THRESHOLD = 4
MAX_PATHS = 32
_NUCLIDE = re.compile(r"[(\[](?:[\d,]+-)?\d+[A-Z]|\d[A-Z][a-z]?\d*[)\]]")
# P-51.4.1.4: an 'a' chain ends in carbon or in a Group 13 to 15 atom other than N.
_TERMINAL = frozenset({5, 6, 13, 14, 15, 31, 32, 33, 49, 50, 51, 81, 82, 83})
# P-44.1.2 classes that precede carbon and that are not cited as amines.
_HYDRIDE_ORDER = (15, 33, 51, 83, 14, 32, 50, 82, 5, 13, 31, 49, 81)
_CHALCOGENS = frozenset({8, 16, 34, 52})
# P-44.3.3: seniority of skeletal heteroatoms between chains of equal length.
_SENIORITY = (8, 16, 34, 52, 7) + _HYDRIDE_ORDER
_SKELETAL = frozenset(_SENIORITY) | {6}


def neutral_closed_shell(mol):
    """No radical, no net charge, and every charge paired with its neighbour's."""
    cached = mol_cache_get(mol, "acyclic_scope_neutral")
    if cached is not None:
        return cached
    total, result = 0, True
    for atom in mol.GetAtoms():
        charge = atom.GetFormalCharge()
        total += charge
        if atom.GetNumRadicalElectrons():
            result = False
            break
        if charge and not any(n.GetFormalCharge() * charge < 0 for n in atom.GetNeighbors()):
            result = False
            break
    return mol_cache_set(mol, "acyclic_scope_neutral", result and not total)


def heterounit_count(mol, path):
    """P-51.4.1.1 heterounits, or 0 when the chain ends in a forbidden atom."""
    numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
    if numbers.count(6) + REPLACEMENT_THRESHOLD > len(numbers):
        return 0
    if numbers[0] not in _TERMINAL or numbers[-1] not in _TERMINAL:
        return 0
    from .heterochain_parents import _units
    from .replacement_eligibility import _heterounits

    atoms, count, start = frozenset(path), 0, 0
    while start < len(path):
        if numbers[start] == 6:
            start += 1
            continue
        end = start
        while end < len(path) and numbers[end] != 6:
            end += 1
        segment, elements = list(path[start:end]), numbers[start:end]
        units = _heterounits(mol, segment, atoms)
        if units is not None:
            count += len(units)
        elif len(set(elements)) == 1 or elements == elements[::-1]:
            # hydrazinediyl, trisulfanediyl or a substituted disiloxanediyl:
            # one named multivalent group is one unit.
            count += 1
        else:
            count += _units(mol, segment)       # the P-O-P of a diphosphate is one diphosphoxane unit
        start = end
    return count


def _tree_paths(neighbors):
    """Longest leaf-to-leaf paths over every component of an acyclic graph."""
    best, found, remaining = 0, [], set(neighbors)
    while remaining:
        root = remaining.pop()
        component, stack = {root}, [root]
        while stack:
            for other in neighbors[stack.pop()]:
                if other not in component:
                    component.add(other)
                    stack.append(other)
        remaining -= component
        if len(component) < best:
            continue
        ends = sorted(i for i in component if len(neighbors[i]) <= 1)
        for position, start in enumerate(ends):
            previous, order = {start: None}, [start]
            for current in order:
                for other in neighbors[current]:
                    if other not in previous:
                        previous[other] = current
                        order.append(other)
            for end in ends[position:]:
                if end == start and len(component) > 1:
                    continue
                path, current = [], end
                while current is not None:
                    path.append(current)
                    current = previous[current]
                if len(path) > best:
                    best, found = len(path), []
                if len(path) == best:
                    found.append(tuple(path))
    return found


def carbon_chain_paths(mol, allowed, excluded_ends=()):
    """Every longest unbranched carbon chain (P-44.3.2) in the allowed atoms."""
    carbon = {i for i in allowed if mol.GetAtomWithIdx(i).GetAtomicNum() == 6}
    neighbors = {i: tuple(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                          if n.GetIdx() in carbon) for i in carbon}
    trimmed = {i for i in excluded_ends if i in carbon and len(neighbors[i]) <= 1}
    if trimmed and len(trimmed) < len(carbon):
        carbon -= trimmed
        neighbors = {i: tuple(n for n in neighbors[i] if n in carbon) for i in carbon}
    return _tree_paths(neighbors)


def heteroatom_hydride_paths(mol, allowed):
    """Longest chain of the senior hydride class: Si-Si..., Si-O-Si... or one atom."""
    numbers = {mol.GetAtomWithIdx(i).GetAtomicNum() for i in allowed}
    senior = next((z for z in _HYDRIDE_ORDER if z in numbers), None)
    if senior is None:
        return []
    centers = [i for i in allowed if mol.GetAtomWithIdx(i).GetAtomicNum() == senior]
    if len(centers) == 1:
        return [(centers[0],)]
    symbol = mol.GetAtomWithIdx(centers[0]).GetSymbol()
    center_set = set(centers)
    options = [_tree_paths({i: tuple(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                                     if n.GetIdx() in center_set) for i in centers})]
    for linker in sorted(_CHALCOGENS & numbers):
        if _ALTERNATION_ORDER.index(symbol) < _ALTERNATION_ORDER.index(
                next(s for s, z in (("O", 8), ("S", 16), ("Se", 34), ("Te", 52)) if z == linker)):
            continue
        neighbors = {i: [] for i in centers}
        for i in allowed:
            atom = mol.GetAtomWithIdx(i)
            if atom.GetAtomicNum() != linker or atom.GetTotalValence() != 2:
                continue
            ends = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() in center_set]
            if len(ends) == 2:
                neighbors[i] = tuple(ends)
                for end in ends:
                    neighbors[end].append(i)
        options.append(_tree_paths(neighbors))
    # P-44.1.2 and P-44.3.1: more senior atoms first; a homogeneous hydride
    # and a longer alternating one both rank by the senior atoms they hold.
    def rank(paths):
        return (sum(i in center_set for i in paths[0]), len(paths[0])) if paths else (0, 0)
    return max(options, key=rank)


def heteroatom_hydride_name(mol, path):
    """Name an all-heteroatom path as its P-21.2 hydride, or '' outside that scope."""
    symbols = [mol.GetAtomWithIdx(i).GetSymbol() for i in path]
    if any(s not in _HYDRIDE or mol.GetAtomWithIdx(i).GetTotalValence() != _HYDRIDE[s][1]
           for s, i in zip(symbols, path)):
        return ""
    if len(symbols) == 1:
        return _HYDRIDE[symbols[0]][0]
    if any(mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() != 1 for a, b in zip(path, path[1:])):
        return ""
    if len(set(symbols)) == 1:
        return _NUMERAL.get(len(symbols), "") and _NUMERAL[len(symbols)] + _HYDRIDE[symbols[0]][0]
    x, y = symbols[:2]
    if len(symbols) % 2 == 0 or any(s != (y if i % 2 else x) for i, s in enumerate(symbols)):
        return ""
    count = (len(symbols) + 1) // 2
    ending = _A_TERM[y][:-1] + "ane"
    return _NUMERAL[count] + _elide(_A_TERM[x], ending) + ending if count in _NUMERAL else ""


def is_heteroatom_path(mol, path):
    return all(mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in path)


def has_suffix_group(mol, ignored=None):
    """Whether some group is cited as a suffix (P-41), so a plain hydride cannot be senior.

    This is a structural screen, not a class ranking: a chalcogen hydride, an
    amine-type nitrogen, a nitrile, or a carbon with a chalcogen or nitrogen
    double bond. Pseudohalides (-N=C=O and its analogues) are prefixes.
    ``ignored`` atoms belong to the parent that the caller is testing.
    """
    ignored = frozenset(() if ignored is None else (ignored,) if isinstance(ignored, int) else ignored)
    key = "acyclic_scope_suffix", ignored
    cached = mol_cache_get(mol, key)
    if cached is not None:
        return cached
    found = False
    for atom in mol.GetAtoms():
        if atom.GetIdx() in ignored:
            continue
        number = atom.GetAtomicNum()
        if number in _CHALCOGENS:
            found = (atom.GetDegree() < 3 and bool(atom.GetTotalNumHs(includeNeighbors=True))
                     and not _ends_chalcogen_run(atom))
        elif number == 7 and not atom.GetFormalCharge() and not atom.IsInRing():
            found = all(b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds())
        elif number == 6:
            orders = [(b.GetBondTypeAsDouble(), b.GetOtherAtom(atom)) for b in atom.GetBonds()]
            hetero = [n for order, n in orders if order == 2 and n.GetAtomicNum() in _CHALCOGENS | {7}
                      and not _ring_bond(mol, atom, n)]
            found = (len(hetero) == 1
                     or any(order == 3 and n.GetAtomicNum() == 7 for order, n in orders))
        if found:
            break
    return mol_cache_set(mol, key, found)


def _ends_chalcogen_run(atom):
    """The SH of -SSSH, which is a trisulfanyl group and not a peroxol (P-63.4.2)."""
    before, run = None, atom
    for _ in range(2):
        ahead = [n for n in run.GetNeighbors() if n.GetAtomicNum() == atom.GetAtomicNum()
                 and n.GetIdx() != before]
        if len(ahead) != 1:
            return False
        before, run = run.GetIdx(), ahead[0]
    return True


def _ring_bond(mol, first, second):
    return mol.GetBondBetweenAtoms(first.GetIdx(), second.GetIdx()).IsInRing()


def substitutive_parent_paths(mol, allowed, replacement_paths, excluded_ends=(), suffixes=True):
    """Parent paths for a neutral molecule in decreasing seniority of class.

    ``replacement_paths`` are the writer's own proposals that may cross
    heteroatoms; only those that meet P-51.4.1 survive. An empty result means
    that this scope does not apply and the writer keeps its own order. A
    writer that cites every group as a prefix passes ``suffixes=False``.
    """
    numbers = {mol.GetAtomWithIdx(i).GetAtomicNum() for i in allowed}
    if numbers <= {6} or not neutral_closed_shell(mol):
        return []
    if any(mol.GetAtomWithIdx(i).GetFormalCharge() for i in allowed):
        return []
    if any(a.GetAtomicNum() in _HYDRIDE_ORDER and int(a.GetChiralTag()) for a in mol.GetAtoms()):
        return []  # a stereogenic P or Si centre keeps the writer that can cite it
    groups = []
    if len(allowed) > REPLACEMENT_THRESHOLD:
        counted = [(heterounit_count(mol, path), path) for path in replacement_paths]
        most = max((count for count, _ in counted), default=0)
        if most >= REPLACEMENT_THRESHOLD:
            groups.append([path for count, path in counted if count == most])
    hydrides = [] if suffixes and has_suffix_group(mol) else heteroatom_hydride_paths(mol, allowed)
    if hydrides:
        groups.append(hydrides[:MAX_PATHS])
    carbon = carbon_chain_paths(mol, allowed, excluded_ends)
    if carbon:
        groups.append(carbon[:MAX_PATHS])
    return groups


def _hydroxy_locants(mol, path):
    """Positions of the simple hydroxy groups that a parent writer may cite as -ol."""
    return tuple(i for i, atom in enumerate(path, 1)
                 if mol.GetAtomWithIdx(atom).GetAtomicNum() == 6
                 for n in mol.GetAtomWithIdx(atom).GetNeighbors()
                 if n.GetAtomicNum() == 8 and n.GetDegree() == 1 and n.GetTotalNumHs() == 1)


def carbon_parent_key(mol, path, attachment_locants):
    """P-31.1.4, P-44.4.1 and P-45.2: suffix, unsaturation, then the prefixes."""
    orders = [mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() for a, b in zip(path, path[1:])]
    multiple = tuple(i for i, order in enumerate(orders, 1) if order != 1)
    double = tuple(i for i, order in enumerate(orders, 1) if order == 2)
    hetero = tuple(i for i, atom in enumerate(path, 1)
                   if mol.GetAtomWithIdx(atom).GetAtomicNum() != 6)
    return (-len(path), -len(multiple), -len(double), (hetero, _hydroxy_locants(mol, path)), multiple, double,
            -len(attachment_locants), tuple(sorted(attachment_locants)))


def citation_key(prefixes):
    """P-45.2.3 then P-45.5: locants in order of citation, then the prefixes themselves.

    Prefixes that differ only in a nuclide tie in P-45.5; the parent whose
    first cited prefix is unmodified comes first (P-45.4).
    """
    rows = {}
    for locant, text in prefixes:
        rows.setdefault(text, []).append(int(locant))
    ordered = sorted(rows, key=lambda text: (prefix_alphabetization_key(text), text))
    return (tuple(locant for text in ordered for locant in sorted(rows[text])),
            tuple(prefix_alphabetization_key(text)[:3] for text in ordered),
            tuple((_NUCLIDE.search(text) is not None, prefix_alphabetization_key(text)[3])
                  for text in ordered))


def fully_and_evenly_substituted(mol, path, prefixes):
    """P-14.3.4.5: every hydrogen of the parent hydride is replaced by one prefix."""
    return (len({text for _, text in prefixes}) == 1 and len(prefixes) > 1
            and not any(mol.GetAtomWithIdx(i).GetTotalNumHs(includeNeighbors=True) for i in path)
            and all(mol.GetBondBetweenAtoms(i, n.GetIdx()).GetBondTypeAsDouble() == 1
                    for i in path for n in mol.GetAtomWithIdx(i).GetNeighbors()))


def _sole_ylidene_arrangement(mol, path, prefixes):
    """P-14.3.4: divalent prefixes on every atom able to hold one, in the only way possible.

    In CH2=P-O-PH-O-P=CH2 just the two ends of the hydride have the two
    hydrogens that a methylidene group replaces.
    """
    if len(path) < 2:
        return False
    held, able = {}, []
    on_path = set(path)
    for k, i in enumerate(path):
        atom = mol.GetAtomWithIdx(i)
        orders = [mol.GetBondBetweenAtoms(i, n.GetIdx()).GetBondTypeAsDouble()
                  for n in atom.GetNeighbors() if n.GetIdx() not in on_path and n.GetAtomicNum() > 1]
        if any(order != 2 for order in orders) or len(orders) > 1:
            return False
        inside = sum(n.GetIdx() in on_path for n in atom.GetNeighbors())
        if atom.GetTotalValence() - inside > 3:
            return False
        if atom.GetTotalValence() - inside > 1:
            able.append(k)
        if orders:
            held[k] = True
    return (len(held) == len(prefixes) and (
        list(held) == able and (len({text for _, text in prefixes}) == 1
                                or able == [0, len(path) - 1])
        or len(held) == 1 and able == [0, len(path) - 1]))


def render_hydride(mol, path, prefixes):
    """Substituted heteroatom hydride, with P-14.3.4 locant omission."""
    parent = heteroatom_hydride_name(mol, path)
    if not parent:
        return ""
    if not prefixes:
        return parent
    from .formatting import format_prefixes, join_prefix_parent

    mononuclear = len(path) == 1
    # Both ends of methyldisilane and methyldisiloxane are the same position.
    one_way = len(prefixes) == 1 and (len(path) == 2 or len(path) == 3 and mol.GetAtomWithIdx(
        path[1]).GetAtomicNum() in _CHALCOGENS)
    ylidenes = _sole_ylidene_arrangement(mol, path, prefixes)
    omit = mononuclear or one_way or ylidenes or fully_and_evenly_substituted(mol, path, prefixes)
    return join_prefix_parent(format_prefixes(
        list(prefixes), omit_locants=omit, separate_unlocanted=mononuclear or ylidenes,
        hierarchical_enclosures=True), parent)


def _unwritten_isotope(mol, path):
    """A labelled atom inside a prefix, which the prefix writers cannot place."""
    on_path = set(path)
    return any(a.GetIsotope() and a.GetIdx() not in on_path and a.GetAtomicNum() in _SKELETAL
               for a in mol.GetAtoms())


def ranked_parent_names(mol, groups, prefixes_for, name_for):
    """Yield (path, name) lists, one list per tier of equally senior parents.

    ``prefixes_for(path)`` and ``name_for(path, prefixes)`` belong to the
    writer. Paths it cannot render are skipped rather than promoted by a
    change of rank, so a later tier is reached only when a tier has no name.
    """
    for paths in groups:
        ranked = {}
        for path in paths:
            if len(path) not in ROOTS:
                continue
            if _unwritten_isotope(mol, path):
                return
            for oriented in dict.fromkeys((tuple(path), tuple(reversed(path)))):
                on_path = set(oriented)
                attachments = [locant for locant, atom in enumerate(oriented, 1)
                               for n in mol.GetAtomWithIdx(atom).GetNeighbors()
                               if n.GetIdx() not in on_path
                               and (n.GetAtomicNum() > 1 or n.GetIsotope())]
                ranked.setdefault(carbon_parent_key(mol, oriented, attachments), []).append(oriented)
        for key in sorted(ranked):
            rows = []
            for oriented in ranked[key]:
                prefixes = prefixes_for(oriented)
                if prefixes is None:
                    continue
                name = name_for(oriented, prefixes)
                if name:
                    rows.append((citation_key(prefixes), name, oriented))
            if rows:
                best = min(row[0] for row in rows)
                yield [(oriented, name) for rank, name, oriented in sorted(rows) if rank == best]


def _rooted_tree_paths(mol, root, allowed):
    """Every path from the root to a leaf of its connected allowed atoms."""
    previous, order = {root: None}, [root]
    leaves = []
    for current in order:
        leaf = True
        for other in mol.GetAtomWithIdx(current).GetNeighbors():
            index = other.GetIdx()
            if index in allowed and index not in previous:
                previous[index] = current
                order.append(index)
                leaf = False
        if leaf:
            leaves.append(current)
    for leaf in leaves:
        path, current = [], leaf
        while current is not None:
            path.append(current)
            current = previous[current]
        yield tuple(reversed(path))


def _lambda_chalcogen(atom):
    """A sulfane, selane or tellane with more than two single bonds."""
    return (atom.GetAtomicNum() in (16, 34, 52) and not atom.GetFormalCharge() and atom.GetTotalValence() > 2
            and all(b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds()))


def substituent_chain_paths(mol, root, atoms, allowed):
    """Senior chains of a carbon-rooted prefix (P-46.1), or None out of scope.

    ``atoms`` is the whole branch and ``allowed`` its skeletal atoms. A chain
    crosses heteroatoms only as an 'a' prefix of four or more heterounits
    (P-51.4.1, P-46.1.2); otherwise the prefix is the senior carbon chain.
    """
    first = mol.GetAtomWithIdx(root)
    if first.GetAtomicNum() != 6 or first.IsInRing() or root not in allowed:
        return None
    hetero, cations = 0, set()
    for i in atoms:
        atom = mol.GetAtomWithIdx(i)
        if atom.GetNumRadicalElectrons():
            return None
        if i in allowed and atom.GetAtomicNum() != 6:
            if atom.GetFormalCharge():
                if atom.GetAtomicNum() != 7 or atom.IsInRing():
                    return None
                cations.add(i)
            hetero += 1
    if not hetero:
        return None
    # P-73.4 and P-73.6: 'azonia' is not used; the cationic centre is the prefix azaniumyl or aminiumyl.
    allowed, hetero = allowed - cations, hetero - len(cations)
    if hetero >= REPLACEMENT_THRESHOLD:
        ranked = {}
        for path in _rooted_tree_paths(mol, root, allowed):
            end = len(path)
            while end and mol.GetAtomWithIdx(path[end - 1]).GetAtomicNum() not in _TERMINAL:
                end -= 1
            path = path[:end]
            units = heterounit_count(mol, path) if len(path) in ROOTS else 0
            if units >= REPLACEMENT_THRESHOLD:
                numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in path]
                order = tuple(-numbers.count(z) for z in _SENIORITY)
                # P-44.4.1.4: the chain with the higher bonding numbers.
                bonding = tuple(sorted((-mol.GetAtomWithIdx(i).GetTotalValence() for i in path
                                        if _lambda_chalcogen(mol.GetAtomWithIdx(i)))))
                ranked.setdefault((-units, -len(path), order, bonding or (0,)), set()).add(path)
        if ranked:
            return sorted(ranked[min(ranked)])
    carbon = {i for i in allowed if mol.GetAtomWithIdx(i).GetAtomicNum() == 6}
    ranked = {}
    for path in _rooted_tree_paths(mol, root, carbon):
        on_path = set(path)
        prefixes = sum(n.GetIdx() in atoms and n.GetIdx() not in on_path
                       and (n.GetAtomicNum() > 1 or n.GetIsotope())
                       for i in path for n in mol.GetAtomWithIdx(i).GetNeighbors())
        length, multiple, double, _, first_multiple, first_double, _, _ = carbon_parent_key(mol, path, ())
        ranked.setdefault((length, multiple, double, first_multiple, first_double, -prefixes),
                          []).append(path)
    return ranked[min(ranked)]


def may_hold_replacement_chain(mol):
    """Cheap screen: enough heteroatoms for one 'a' chain anywhere in the molecule."""
    cached = mol_cache_get(mol, "acyclic_scope_hetero")
    if cached is not None:
        return cached
    count = sum(a.GetAtomicNum() in _SKELETAL and a.GetAtomicNum() != 6 and not a.IsInRing()
                for a in mol.GetAtoms())
    return mol_cache_set(mol, "acyclic_scope_hetero", count >= REPLACEMENT_THRESHOLD)


def numbered_substituent_path(mol, path):
    """Direction in which a carbon-rooted 'a' prefix is numbered.

    P-14.4 fixes the heteroatom locants of an 'a' chain before the free
    valence, so the chain may be numbered towards its attachment point. A
    carbon chain is numbered from the attachment point.
    """
    path = tuple(path)

    def key(oriented):
        numbers = [mol.GetAtomWithIdx(i).GetAtomicNum() for i in oriented]
        return (tuple(i for i, z in enumerate(numbers, 1) if z != 6),
                tuple(tuple(i for i, z in enumerate(numbers, 1) if z == senior)
                      for senior in _SENIORITY))

    if len(path) < 5 or mol.GetAtomWithIdx(path[0]).GetAtomicNum() != 6 or is_carbon_path(mol, path):
        return path
    reverse = path[::-1]
    return reverse if key(reverse) < key(path) else path


def is_carbon_path(mol, path):
    return all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in path)


# Substituent prefixes of the mononuclear hydrides (P-29.3.1, P-62.2.4, P-63.1.5).
_HYDRIDE_PREFIX = {7: "amino", 15: "phosphanyl", 33: "arsanyl", 51: "stibanyl", 83: "bismuthanyl",
                   14: "silyl", 32: "germyl", 50: "stannyl", 82: "plumbyl", 5: "boranyl",
                   13: "alumanyl", 31: "gallanyl", 49: "indiganyl", 81: "thallanyl"}


def mononuclear_hydride_prefix(mol, root, blocked):
    """The unsubstituted prefix of a single neutral heteroatom, or ''."""
    atom, bond = mol.GetAtomWithIdx(root), mol.GetBondBetweenAtoms(root, blocked)
    symbol = atom.GetSymbol()
    if (atom.GetFormalCharge() or atom.GetNumRadicalElectrons() or bond is None
            or bond.GetBondTypeAsDouble() != 1 or symbol not in _HYDRIDE
            or atom.GetTotalValence() != _HYDRIDE[symbol][1]):
        return ""
    return _HYDRIDE_PREFIX.get(atom.GetAtomicNum(), "")


def hydride_chain_prefix(mol, root, blocked, branch_name):
    """Prefix from a homogeneous or a(ba)n hydride chain through the root (P-29.3.2.2).

    Only chains of two or more senior atoms are named here; a single atom
    keeps its mononuclear prefix. ``branch_name(atom, host)`` renders a branch.
    """
    atom, bond = mol.GetAtomWithIdx(root), mol.GetBondBetweenAtoms(root, blocked)
    if (atom.IsInRing() or atom.GetSymbol() not in _HYDRIDE or bond is None
            or bond.GetBondTypeAsDouble() not in (1, 2)):
        return ""
    if not any(n.GetAtomicNum() != 6 and n.GetIdx() != blocked for n in atom.GetNeighbors()):
        return ""
    element, atoms, stack = atom.GetAtomicNum(), {root}, [root]
    while stack:
        for other in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
            index, number = other.GetIdx(), other.GetAtomicNum()
            if (index not in atoms and index != blocked and not other.IsInRing()
                    and not other.GetFormalCharge() and not other.GetNumRadicalElectrons()
                    and (number == element or number in _CHALCOGENS and element not in _CHALCOGENS
                         and other.GetDegree() == 2 and not other.GetTotalNumHs())):
                atoms.add(index)
                stack.append(index)
    linkers = {mol.GetAtomWithIdx(i).GetAtomicNum() for i in atoms} - {element}
    best = None
    for linker in (None, *sorted(linkers)):
        kept = {i for i in atoms if mol.GetAtomWithIdx(i).GetAtomicNum() in (element, linker)}
        arms = [path for path in _rooted_tree_paths(mol, root, kept)]
        trimmed = []
        for path in arms:
            while mol.GetAtomWithIdx(path[-1]).GetAtomicNum() != element:
                path = path[:-1]
            trimmed.append(path)
        options = list(trimmed)
        for first in range(len(trimmed)):
            for second in range(first + 1, len(trimmed)):
                one, two = trimmed[first], trimmed[second]
                if len(one) > 1 and len(two) > 1 and one[1] != two[1]:
                    options.append(one[:0:-1] + two)
        for path in options:
            if len(path) < 2 or not heteroatom_hydride_name(mol, path):
                continue
            for oriented in (path, path[::-1]):
                locant = oriented.index(root) + 1
                on_path = set(oriented)
                branches = [(i, n.GetIdx()) for i, host in enumerate(oriented, 1)
                            for n in mol.GetAtomWithIdx(host).GetNeighbors()
                            if n.GetIdx() not in on_path and n.GetIdx() != blocked
                            and n.GetAtomicNum() > 1]
                senior = sum(mol.GetAtomWithIdx(i).GetAtomicNum() == element for i in oriented)
                key = (-senior, len(oriented), locant, -len(branches),
                       tuple(sorted(i for i, _ in branches)))
                if best is None or key < best[0]:
                    best = key, oriented, locant, branches
    if best is None:
        return ""
    _, path, locant, branches = best
    prefixes = []
    for position, index in branches:
        text = branch_name(index, path[position - 1])
        if not text:
            return ""
        prefixes.append((str(position), text))
    from .formatting import format_prefixes

    # Two equivalent parent atoms leave the free valence no choice of locant.
    unlocanted = len(path) == 2
    full = len({text for _, text in prefixes}) == 1 and not any(
        mol.GetAtomWithIdx(i).GetTotalNumHs(includeNeighbors=True) for i in path)
    ending = "yl" if bond.GetBondTypeAsDouble() == 1 else "ylidene"
    stem = heteroatom_hydride_name(mol, path)[:-1]
    name = stem + (ending if unlocanted else f"-{locant}-{ending}")
    return format_prefixes(prefixes, omit_locants=full, hierarchical_enclosures=True) + name
