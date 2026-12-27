"""P-26 / P-52.2.5 phane names with substituent prefixes.

A bounded producer for whole molecules whose preferred parent is a phane:

* cyclophanes (P-52.2.5.1(1)): one simplified macrocycle of at least six nodes
  with two or more amplificants, at least one of them mancude;
* linear phanes (P-52.2.5.1(2)/P-52.2.5.3): at least seven nodes with at
  least four amplificants, two of them terminal, chosen from a tree-shaped
  simplified graph.

Amplificants are taken from a small table of parent hydrides whose numbering
is fixed by a template. Atoms outside the phane skeleton become substituent
prefixes named by the mapped branch writers. Anything outside this scope
(other principal characteristic groups, charges, stereo, bicyclic or spiro
skeletons, unlisted amplificants) returns ``None`` so that the other routes
keep their behaviour. Cyclophanes may also have multiple bonds between chain
nodes (P-31.1.6) and partly hydrogenated mancude amplificants (P-31.2.3.3.4).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache
from itertools import product
import re

from .molecule_iteration import iter_atoms, iter_bonds


# (parent name, amplification prefix, SMARTS, locant of each SMARTS atom, mancude)
_TEMPLATES = (
    ("naphthalene", "naphthalena", "c1ccc2ccccc2c1",
     ("2", "3", "4", "4a", "5", "6", "7", "8", "8a", "1"), True),
    ("pyrazine", "pyrazina", "n1ccncc1", ("1", "2", "3", "4", "5", "6"), True),
    ("pyrimidine", "pyrimidina", "n1cnccc1", ("1", "2", "3", "4", "5", "6"), True),
    ("pyridazine", "pyridazina", "n1ncccc1", ("1", "2", "3", "4", "5", "6"), True),
    ("pyridine", "pyridina", "n1ccccc1", ("1", "2", "3", "4", "5", "6"), True),
    ("furan", "furana", "o1cccc1", ("1", "2", "3", "4", "5"), True),
    ("thiophene", "thiophena", "s1cccc1", ("1", "2", "3", "4", "5"), True),
    ("selenophene", "selenophena", "[se]1cccc1", ("1", "2", "3", "4", "5"), True),
    ("benzene", "benzena", "c1ccccc1", ("1", "2", "3", "4", "5", "6"), True),
) + tuple(
    (f"cyclo{stem}ane", f"cyclo{stem}ana", "[C;!a]1" + "[C;!a]" * (size - 1) + "1",
     tuple(str(i) for i in range(1, size + 1)), False)
    for size, stem in ((3, "prop"), (4, "but"), (5, "pent"), (6, "hex"), (7, "hept"), (8, "oct"))
)

# P-15.4 / P-26.5.4.2: O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B
_HETERO_ORDER = (8, 16, 34, 52, 7, 15, 33, 51, 83, 14, 32, 50, 82, 5)
_HETERO_PREFIX = {8: "oxa", 16: "thia", 34: "selena", 52: "tellura", 7: "aza",
                  15: "phospha", 33: "arsa", 51: "stiba", 83: "bisma", 14: "sila",
                  32: "germa", 50: "stanna", 82: "plumba", 5: "bora"}
_SKELETON_VALENCE = {6: 4, 7: 3, 8: 2, 16: 2, 34: 2, 14: 4, 32: 4}
_ALLOWED = {1, 6, 7, 8, 9, 14, 16, 17, 34, 35, 53}
_SIMPLE_MULT = {2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa", 7: "hepta",
                8: "octa", 9: "nona", 10: "deca"}


@dataclass(frozen=True, slots=True)
class PhaneName:
    name: str
    atom_locants: tuple[tuple[int, str], ...]
    rule: str


@dataclass(frozen=True, slots=True)
class _Unit:
    atoms: frozenset
    parent: str
    prefix: str
    mancude: bool
    seniority: tuple
    numberings: tuple  # tuple of dict-like tuples ((atom, locant), ...)
    hydro: frozenset = frozenset()


def _locant_key(text):
    match = re.fullmatch(r"(\d+)([a-z]?)", text)
    return (int(match.group(1)), match.group(2)) if match else (999, text)


@lru_cache(maxsize=None)
def _template_mols(Chem):
    return tuple((name, prefix, Chem.MolFromSmarts(smarts), locants, mancude)
                 for name, prefix, smarts, locants, mancude in _TEMPLATES)


def _seniority(elements, ring_count, mancude):
    from .parent_selection import ring_seniority_key
    return ring_seniority_key(tuple(sorted(elements.items())), ring_count) + (0 if mancude else 1,)


@lru_cache(maxsize=None)
def _hydro_templates(Chem):
    """Mancude templates matched by elements and connections alone.

    Benzene is absent: a partly hydrogenated benzene ring is a cycloalkene.
    """
    rows = []
    for name, prefix, query, locants, mancude in _template_mols(Chem):
        if not mancude or name == "benzene":
            continue
        loose = Chem.RWMol(query)
        for atom in query.GetAtoms():
            loose.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]"))
        for bond in query.GetBonds():
            loose.ReplaceBond(bond.GetIdx(), Chem.BondFromSmarts("~"))
        rows.append((name, prefix, loose.GetMol(), locants, mancude))
    return tuple(rows)


def _hydro_positions(mol, atoms):
    """Atoms of a partly hydrogenated ring system outside its double bonds."""
    paired = set()
    for bond in iter_bonds(mol):
        ends = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        if not ends & atoms or bond.GetBondTypeAsDouble() == 1:
            continue
        if not ends <= atoms or bond.GetBondTypeAsDouble() > 2:
            return None
        paired |= ends
    hydro = frozenset(i for i in atoms - paired
                      if mol.GetAtomWithIdx(i).GetAtomicNum() in {6, 7})
    return hydro if hydro and paired and len(hydro) % 2 == 0 else None


def _match_unit(mol, Chem, atoms):
    unit = _match_templates(mol, atoms, _template_mols(Chem))
    if unit is None:
        hydro = _hydro_positions(mol, atoms)
        if hydro:
            unit = _match_templates(mol, atoms, _hydro_templates(Chem))
            if unit is not None:
                unit = replace(unit, hydro=hydro)
    return unit


def _match_templates(mol, atoms, templates):
    for name, prefix, query, locants, mancude in templates:
        if query.GetNumAtoms() != len(atoms):
            continue
        seen = set()
        numberings = []
        for match in mol.GetSubstructMatches(query, uniquify=False, useChirality=False):
            if set(match) != atoms:
                continue
            numbering = tuple(sorted(zip(match, locants)))
            if numbering not in seen:
                seen.add(numbering)
                numberings.append(numbering)
        if not numberings:
            continue
        # The unit must be exactly the template: no extra ring bonds.
        internal = sum(1 for b in iter_bonds(mol)
                       if b.GetBeginAtomIdx() in atoms and b.GetEndAtomIdx() in atoms)
        if internal != query.GetNumBonds():
            return None
        if not mancude and any(mol.GetAtomWithIdx(i).GetTotalNumHs() + mol.GetAtomWithIdx(i).GetDegree() != 4
                               for i in atoms):
            return None
        elements = {}
        for i in atoms:
            z = mol.GetAtomWithIdx(i).GetAtomicNum()
            elements[z] = elements.get(z, 0) + 1
        ring_count = 2 if name == "naphthalene" else 1
        return _Unit(frozenset(atoms), name, prefix, mancude,
                     _seniority(elements, ring_count, mancude), tuple(numberings))
    return None


def _units(mol, Chem):
    rings = [frozenset(r) for r in mol.GetRingInfo().AtomRings() if len(r) <= 8]
    systems = []
    for ring in rings:
        merged = set(ring)
        keep = []
        for system in systems:
            if len(system & merged) >= 2:
                merged |= system
            elif system & merged:
                return None  # spiro junction between small rings
            else:
                keep.append(system)
        systems = keep + [frozenset(merged)]
    # A second pass merges systems joined transitively.
    changed = True
    while changed:
        changed = False
        for i in range(len(systems)):
            for j in range(i + 1, len(systems)):
                if systems[i] & systems[j]:
                    systems[i] = systems[i] | systems[j]
                    del systems[j]
                    changed = True
                    break
            if changed:
                break
    return systems


def _scope_ok(mol, Chem):
    if mol.GetNumAtoms() > 160 or mol.GetStereoGroups():
        return False
    for atom in iter_atoms(mol):
        if (atom.GetAtomicNum() not in _ALLOWED or atom.GetFormalCharge()
                or atom.GetIsotope() or atom.GetNumRadicalElectrons()
                or int(atom.GetChiralTag())):
            return False
    for bond in iter_bonds(mol):
        if int(bond.GetStereo()) or bond.GetBondDir() != Chem.BondDir.NONE:
            return False
    return True


def _no_principal_group(mol, Chem, skeleton_atoms, unit_atoms, suffix_atoms=()):
    """Only prefix-only substituents: hydrocarbyl, halo, ether and sulfide links."""
    if all(mol.GetAtomWithIdx(i).GetAtomicNum() in {6, 8, 16, 34, 52} for i in skeleton_atoms) and any(
            atom.GetAtomicNum() == 14 and atom.GetIdx() not in skeleton_atoms for atom in iter_atoms(mol)):
        return False  # P-41: a silane is senior to a parent of C, O and S.
    for atom in iter_atoms(mol):
        idx = atom.GetIdx()
        z = atom.GetAtomicNum()
        if z == 1 or idx in unit_atoms or idx in suffix_atoms:
            continue
        if idx in skeleton_atoms:
            continue
        if z in {9, 17, 35, 53}:
            if atom.GetDegree() != 1:
                return False
            continue
        if z == 6:
            for bond in atom.GetBonds():
                other = bond.GetOtherAtom(atom)
                if other.GetAtomicNum() != 6 and bond.GetBondType() != Chem.BondType.SINGLE:
                    return False
            continue
        if z in {8, 16, 34}:
            if atom.GetTotalNumHs() or atom.GetDegree() != 2:
                return False
            if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
                return False
            if any(n.GetAtomicNum() not in {6, 14} for n in atom.GetNeighbors()):
                return False
            continue
        if z == 14:
            if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
                return False
            if any(n.GetAtomicNum() not in {6, 14, 1} for n in atom.GetNeighbors()):
                return False
            continue
        return False
    return True


def _principal_groups(mol, Chem, skeleton_atoms):
    """P-62/P-63 amine or hydroxy suffix groups on skeleton atoms.

    Returns {heteroatom: host} for a single suffix class, {} for none, or
    None when another characteristic group would need its own treatment.
    """
    found = {"amine": {}, "ol": {}}
    for host in skeleton_atoms:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            idx = neighbor.GetIdx()
            if idx in skeleton_atoms or neighbor.IsInRing():
                continue
            bond = mol.GetBondBetweenAtoms(host, idx)
            if bond.GetBondType() != Chem.BondType.SINGLE:
                continue
            z = neighbor.GetAtomicNum()
            if z == 7 and neighbor.GetTotalValence() == 3:
                others = [n for n in neighbor.GetNeighbors() if n.GetIdx() != host]
                if all(n.GetAtomicNum() == 6 and not n.IsInRing() and n.GetDegree() <= 4
                       and all(b.GetBondType() == Chem.BondType.SINGLE for b in n.GetBonds())
                       for n in others):
                    found["amine"][idx] = host
            elif z == 8 and neighbor.GetTotalNumHs() == 1 and neighbor.GetDegree() == 1:
                found["ol"][idx] = host
    if found["amine"] and found["ol"]:
        return None
    for kind in ("amine", "ol"):
        if found[kind]:
            return kind, found[kind]
    return "", {}


class _Graph:
    def __init__(self, mol, units):
        self.mol = mol
        self.units = units
        unit_of = {}
        for u, unit in enumerate(units):
            for i in unit.atoms:
                unit_of[i] = u
        self.nodes = [("unit", u) for u in range(len(units))]
        self.node_of = {}
        for u, unit in enumerate(units):
            for i in unit.atoms:
                self.node_of[i] = u
        for atom in iter_atoms(mol):
            if atom.GetAtomicNum() > 1 and atom.GetIdx() not in unit_of:
                self.node_of[atom.GetIdx()] = len(self.nodes)
                self.nodes.append(("atom", atom.GetIdx()))
        self.adj = {n: {} for n in range(len(self.nodes))}  # node -> {node: (atom_here, atom_there, bond)}
        self.ok = True
        for bond in iter_bonds(mol):
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a not in self.node_of or b not in self.node_of:
                continue
            na, nb = self.node_of[a], self.node_of[b]
            if na == nb:
                continue
            if nb in self.adj[na]:
                self.ok = False  # two bonds between the same nodes: fused or bridged
                return
            self.adj[na][nb] = (a, b, bond)
            self.adj[nb][na] = (b, a, bond)

    def edge_count(self):
        return sum(len(v) for v in self.adj.values()) // 2


def _cycle_nodes(graph):
    degree = {n: len(v) for n, v in graph.adj.items()}
    alive = set(graph.adj)
    leaves = [n for n in alive if degree[n] <= 1]
    while leaves:
        n = leaves.pop()
        if n not in alive:
            continue
        alive.discard(n)
        for m in graph.adj[n]:
            if m in alive:
                degree[m] -= 1
                if degree[m] == 1:
                    leaves.append(m)
    if any(sum(1 for m in graph.adj[n] if m in alive) != 2 for n in alive):
        return None
    start = min(alive)
    order = [start]
    prev = None
    while True:
        cur = order[-1]
        nxt = [m for m in graph.adj[cur] if m in alive and m != prev]
        if prev is None:
            nxt = nxt[:1]
        if not nxt:
            return None
        if nxt[0] == start:
            break
        prev = cur
        order.append(nxt[0])
        if len(order) > len(alive):
            return None
    return tuple(order) if len(order) == len(alive) else None


def _tree_path(graph, a, b):
    prev = {a: None}
    queue = [a]
    while queue:
        n = queue.pop(0)
        if n == b:
            break
        for m in graph.adj[n]:
            if m not in prev:
                prev[m] = n
                queue.append(m)
    if b not in prev:
        return None
    path = [b]
    while path[-1] != a:
        path.append(prev[path[-1]])
    return tuple(reversed(path))


def _skeleton_node_ok(graph, node, Chem):
    kind, ref = graph.nodes[node]
    if kind == "unit":
        return True
    atom = graph.mol.GetAtomWithIdx(ref)
    z = atom.GetAtomicNum()
    if z not in _SKELETON_VALENCE:
        return False
    try:
        if atom.GetTotalValence() != _SKELETON_VALENCE[z]:
            return False
    except Exception:
        return False
    return True


def _numerical_term(n):
    from .linear_phane_methods import _basic_numerical_term
    return _basic_numerical_term(n)


def _render_parent(graph, order, cyclic, numbering):
    """numbering: {unit index: {atom: locant}}"""
    mol = graph.mol
    pos = {node: i + 1 for i, node in enumerate(order)}
    by_type = {}
    for node in order:
        kind, ref = graph.nodes[node]
        if kind != "unit":
            continue
        unit = graph.units[ref]
        directed = _directed_attachments(graph, order, cyclic, node, numbering[ref])
        by_type.setdefault((unit.seniority, unit.parent, unit.prefix), []).append((pos[node], directed))
    chunks = []
    for (_, parent, prefix), rows in sorted(by_type.items()):
        groups = {}
        for loc, directed in rows:
            groups.setdefault(directed, []).append(loc)
        listed = sorted((sorted(locs), directed) for directed, locs in groups.items())
        text = ",".join(",".join(map(str, locs)) + "(" + ",".join(directed) + ")"
                        for locs, directed in listed)
        count = len(rows)
        mult = "" if count == 1 else _SIMPLE_MULT.get(count)
        if mult is None:
            return None
        chunks.append(text + "-" + mult + prefix)
    hetero = []
    for z in _HETERO_ORDER:
        locs = sorted(pos[node] for node in order
                      if graph.nodes[node][0] == "atom"
                      and mol.GetAtomWithIdx(graph.nodes[node][1]).GetAtomicNum() == z)
        if not locs:
            continue
        mult = "" if len(locs) == 1 else _SIMPLE_MULT.get(len(locs))
        if mult is None:
            return None
        hetero.append(",".join(map(str, locs)) + "-" + mult + _HETERO_PREFIX[z])
    term = _numerical_term(len(order))
    if term is None:
        return None
    hydro = sorted((_composite(pos, numbering, atom, graph) for node in order
                    if graph.nodes[node][0] == "unit"
                    for atom in graph.units[graph.nodes[node][1]].hydro))
    lead = ""
    if hydro:
        mult = _SIMPLE_MULT.get(len(hydro))
        if mult is None:
            return None
        lead = ",".join(shown for _, shown in hydro) + "-" + mult + "hydro-"
    ending = ""
    for syllable, locs in zip(("en", "yn"), _multiple_bonds(graph, order, cyclic)):
        if not locs:
            continue
        mult = "" if len(locs) == 1 else _SIMPLE_MULT.get(len(locs))
        if mult is None:
            return None
        ending += ("a" if mult else "") + "-" + ",".join(map(str, locs)) + "-" + mult + syllable
    return (lead + "".join(h + "-" for h in hetero) + "-".join(chunks)
            + ("cyclo" if cyclic else "") + term + "phan" + ending + "e")


def _multiple_bonds(graph, order, cyclic):
    """Lower locants of double and of triple bonds between chain nodes."""
    rows = {2: [], 3: []}
    for i in range(len(order) if cyclic else len(order) - 1):
        after = (i + 1) % len(order)
        kind = graph.adj[order[i]][order[after]][2].GetBondTypeAsDouble()
        if kind in rows:
            # The ring-closing bond never qualifies: node 1 is an amplificant.
            rows[kind].append(min(i, after) + 1)
    return tuple(rows[2]), tuple(rows[3])


def _neighbor_positions(order, cyclic, index):
    n = len(order)
    result = []
    if index > 0:
        result.append(index - 1)
    elif cyclic:
        result.append(n - 1)
    if index < n - 1:
        result.append(index + 1)
    elif cyclic:
        result.append(0)
    return result


def _directed_attachments(graph, order, cyclic, node, local):
    index = order.index(node)
    rows = []
    for j in _neighbor_positions(order, cyclic, index):
        here, _, _ = graph.adj[node][order[j]]
        rows.append((j + 1, local[here]))
    rows.sort()
    return tuple(loc for _, loc in rows)


def _composite(pos, local, atom, graph, suffix=None):
    if suffix and atom in suffix:
        key, shown = _composite(pos, local, suffix[atom], graph)
        return key, "N^" + shown
    node = graph.node_of[atom]
    if graph.nodes[node][0] == "unit":
        sub = local[graph.nodes[node][1]][atom]
        return (pos[node], _locant_key(sub)), f"{pos[node]}^{sub}"
    return (pos[node], (0, "")), str(pos[node])


def _candidate(graph, order, cyclic, choice, branches, Chem, suffix=None):
    """Return (key, name, atom_locants) for one complete numbering."""
    mol = graph.mol
    pos = {node: i + 1 for i, node in enumerate(order)}
    local = {u: dict(numbering) for u, numbering in choice.items()}
    unit_nodes = [node for node in order if graph.nodes[node][0] == "unit"]
    # P-26.4.2.2: unordered attachment sets, by seniority then superatom locant.
    by_type = {}
    directed = []
    for node in unit_nodes:
        unit = graph.units[graph.nodes[node][1]]
        d = _directed_attachments(graph, order, cyclic, node, local[graph.nodes[node][1]])
        by_type.setdefault(unit.seniority, []).append(
            (pos[node], tuple(sorted(map(_locant_key, d)))))
        directed.append((pos[node], tuple(map(_locant_key, d))))
    attach_key = tuple(tuple(s for _, s in sorted(rows)) for _, rows in sorted(by_type.items()))
    directed_key = tuple(d for _, d in sorted(directed))
    # P-26.5.4: skeletal heteroatoms together, then by element seniority.
    hetero_all = tuple(sorted(pos[node] for node in order if graph.nodes[node][0] == "atom"
                              and mol.GetAtomWithIdx(graph.nodes[node][1]).GetAtomicNum() != 6))
    hetero_each = tuple(tuple(sorted(pos[node] for node in order if graph.nodes[node][0] == "atom"
                                     and mol.GetAtomWithIdx(graph.nodes[node][1]).GetAtomicNum() == z))
                        for z in _HETERO_ORDER)
    # P-14.4: detachable prefixes together (primary, then complete
    # composite locants, P-26.4.3.3), then in order of citation.
    from .formatting import prefix_alphabetization_key
    prefix_locs = []
    for host, root, text in branches:
        key, shown = _composite(pos, local, host, graph, suffix)
        prefix_locs.append((key, shown, text))
    suffix_locs = sorted(_composite(pos, local, host, graph) for host in (suffix or {}).values())
    suffix_key = (tuple(sorted(k[0] for k, _ in suffix_locs)), tuple(k for k, _ in suffix_locs))
    # P-14.4: hydro prefixes and endings together, then double bonds.
    doubles, triples = _multiple_bonds(graph, order, cyclic)
    hydro = [_composite(pos, local, atom, graph)[0] for node in unit_nodes
             for atom in graph.units[graph.nodes[node][1]].hydro]
    unsaturation = (tuple(sorted(hydro + [(loc, (0, "")) for loc in doubles + triples])),
                    tuple(sorted(hydro)), doubles)
    primaries = tuple(sorted(k[0] for k, _, _ in prefix_locs))
    complete = tuple(sorted(k for k, _, _ in prefix_locs))
    citation = tuple(k for _, k in sorted((prefix_alphabetization_key(text), k)
                                         for k, _, text in prefix_locs))
    key = (attach_key, directed_key, hetero_all, hetero_each, suffix_key, unsaturation, primaries, complete, citation)
    parent = _render_parent(graph, order, cyclic, local)
    if parent is None:
        return None
    atom_locants = []
    for node in order:
        kind, ref = graph.nodes[node]
        if kind == "unit":
            atom_locants.extend((a, f"{pos[node]}^{loc}") for a, loc in local[ref].items())
        else:
            atom_locants.append((ref, str(pos[node])))
    prefixes = [(shown, text) for _, shown, text in prefix_locs]
    if suffix_locs:
        parent = (parent, tuple(shown for _, shown in suffix_locs))
    return key, parent, prefixes, tuple(sorted(atom_locants))


def _orientations(order, cyclic):
    n = len(order)
    if not cyclic:
        return (tuple(order), tuple(reversed(order)))
    result = []
    for start in range(n):
        for step in (1, -1):
            result.append(tuple(order[(start + step * i) % n] for i in range(n)))
    return tuple(result)


def _pre_key(graph, order):
    pos = {node: i + 1 for i, node in enumerate(order)}
    supers = tuple(sorted(pos[n] for n in order if graph.nodes[n][0] == "unit"))
    by_type = {}
    for node in order:
        if graph.nodes[node][0] == "unit":
            by_type.setdefault(graph.units[graph.nodes[node][1]].seniority, []).append(pos[node])
    return (supers, tuple(tuple(sorted(v)) for _, v in sorted(by_type.items())))


def _numbering_choices(graph, order, cyclic, node):
    unit_index = graph.nodes[node][1]
    unit = graph.units[unit_index]
    index = order.index(node)
    attachments = [graph.adj[node][order[j]][0] for j in _neighbor_positions(order, cyclic, index)]
    if len(set(attachments)) != len(attachments):
        return ()
    best = None
    rows = []
    for numbering in unit.numberings:
        local = dict(numbering)
        key = tuple(sorted(_locant_key(local[a]) for a in attachments))
        rows.append((key, numbering))
        if best is None or key < best:
            best = key
    return tuple(numbering for key, numbering in rows if key == best)


def _branches(graph, skeleton_atoms, Chem, special=None, suffix=None):
    from .component_mapping import mapped_branch
    mol = graph.mol
    rows = []
    owned_all = set(suffix or ())
    hosts = sorted(skeleton_atoms) + sorted(suffix or ())
    for host in hosts:
        for neighbor in mol.GetAtomWithIdx(host).GetNeighbors():
            root = neighbor.GetIdx()
            if neighbor.GetAtomicNum() == 1 or root in skeleton_atoms:
                continue
            if suffix and (root in suffix or host in suffix and suffix[host] == root):
                continue
            bond = mol.GetBondBetweenAtoms(host, root)
            if bond.GetBondType() != Chem.BondType.SINGLE:
                return None
            if special and root in special:
                text, owned = special[root]
            else:
                text, owned = mapped_branch(mol, Chem, root, host)
            if not text or not owned or root not in owned or owned & skeleton_atoms or owned & owned_all:
                return None
            if any(c.isspace() for c in text):
                return None
            owned_all |= set(owned)
            rows.append((host, root, text))
    heavy = {a.GetIdx() for a in iter_atoms(mol) if a.GetAtomicNum() > 1}
    if owned_all | set(skeleton_atoms) != heavy:
        return None
    return tuple(rows)


def _suffix_count(graph, order, Chem):
    """Number of amine or hydroxy groups a skeleton can cite as suffixes (P-44.1.1)."""
    groups = _principal_groups(graph.mol, Chem, _skeleton_atoms(graph, order))
    return len(groups[1]) if groups else 0


def _amino_prefixes(graph, skeleton_atoms, unit_atoms, kind, suffix):
    """Primary amines off the skeleton, cited as amino prefixes beside the amine suffix.

    None when a substituent ring holds as many amines as the skeleton and
    would compete for the parent (P-44.1.1).
    """
    if kind != "amine":
        return set()
    found, held = set(), {}
    for atom in iter_atoms(graph.mol):
        idx = atom.GetIdx()
        if (atom.GetAtomicNum() != 7 or idx in skeleton_atoms or idx in unit_atoms or idx in suffix
                or atom.GetTotalNumHs() != 2 or atom.GetDegree() != 1):
            continue
        host = atom.GetNeighbors()[0].GetIdx()
        found.add(idx)
        held[graph.node_of[host]] = held.get(graph.node_of[host], 0) + 1
    if any(count >= len(suffix) for count in held.values()):
        return None
    return found


def _best_for_skeleton(graph, order, cyclic, Chem, special=None, branches=None, also=()):
    skeleton_atoms = set()
    for node in order:
        kind, ref = graph.nodes[node]
        skeleton_atoms |= graph.units[ref].atoms if kind == "unit" else {ref}
    unit_atoms = set().union(*(u.atoms for u in graph.units))
    groups = _principal_groups(graph.mol, Chem, skeleton_atoms)
    if groups is None:
        return None
    kind, suffix = groups
    if suffix and (branches is not None or special or also):
        return None
    amino = _amino_prefixes(graph, skeleton_atoms, unit_atoms, kind, suffix)
    if amino is None or not _no_principal_group(
            graph.mol, Chem, skeleton_atoms | set(also), unit_atoms, set(suffix) | amino):
        return None
    if branches is None:
        branches = _branches(graph, skeleton_atoms, Chem, special, suffix)
    if branches is None:
        return None
    orientations = _orientations(order, cyclic)
    keyed = [(_pre_key(graph, o), o) for o in orientations]
    best_pre = min(k for k, _ in keyed)
    best = None
    count = 0
    for pre, orientation in keyed:
        if pre != best_pre:
            continue
        unit_nodes = [n for n in orientation if graph.nodes[n][0] == "unit"]
        choice_sets = []
        for node in unit_nodes:
            choices = _numbering_choices(graph, orientation, cyclic, node)
            if not choices:
                return None
            choice_sets.append(choices)
        for combo in product(*choice_sets):
            count += 1
            if count > 20000:
                return None
            choice = {graph.nodes[n][1]: c for n, c in zip(unit_nodes, combo)}
            row = _candidate(graph, orientation, cyclic, choice, branches, Chem, suffix)
            if row is None:
                return None
            full = (pre,) + row[0]
            if best is None or full < best[0]:
                best = (full,) + row[1:]
    if best is not None and suffix:
        from .formatting import elides_terminal_e, multiplied_suffix
        parent, locants = best[1]
        word = multiplied_suffix(len(locants), kind)
        if not word:
            return None
        stem = parent[:-1] if elides_terminal_e(word) else parent
        best = (best[0], stem + "-" + ",".join(locants) + "-" + word) + best[2:]
    return best


def _assemble(parent, prefixes):
    from .formatting import format_prefixes
    if not prefixes:
        return parent
    text = format_prefixes(list(prefixes), hierarchical_enclosures=True)
    if not text:
        return None
    return text + "-" + parent


def phane_name(mol, Chem) -> PhaneName | None:
    if mol is None or not _scope_ok(mol, Chem):
        return None
    systems = _units(mol, Chem)
    if not systems or len(systems) < 2:
        return None
    units = [_match_unit(mol, Chem, set(atoms)) for atoms in systems]
    return _with_unknown_units(mol, Chem, systems, units)


def _with_unknown_units(mol, Chem, systems, units):
    # Opaque units are modelled as units with no numbering; they may appear
    # only in substituents.
    opaque = []
    for atoms, unit in zip(systems, units):
        opaque.append(unit if unit is not None else _Unit(frozenset(atoms), "", "", False, (), ()))
    graph = _Graph(mol, opaque)
    if not graph.ok:
        return None
    return _from_graph(graph, Chem)


def _from_graph(graph, Chem):
    mol = graph.mol
    n_nodes = len(graph.nodes)
    edges = graph.edge_count()
    # Connected single component only.
    seen = {0}
    stack = [0]
    while stack:
        n = stack.pop()
        for m in graph.adj[n]:
            if m not in seen:
                seen.add(m)
                stack.append(m)
    if len(seen) != n_nodes:
        return None
    cyclomatic = edges - n_nodes + 1
    candidates = []
    if cyclomatic == 1:
        cycle = _cycle_nodes(graph)
        if cycle is None:
            return None
        if not _cycle_gate(graph, cycle, Chem):
            return None
        best = _best_for_skeleton(graph, cycle, True, Chem)
        if best is None:
            return None
        candidates.append(((), best, True))
        rule = "P-52.2.5.1(1)/P-26"
    elif cyclomatic == 0:
        unit_nodes = [n for n, (k, _) in enumerate(graph.nodes) if k == "unit"]
        if len(unit_nodes) < 4 or len(unit_nodes) > 12:
            return None
        paths = []
        for i, a in enumerate(unit_nodes):
            for b in unit_nodes[i + 1:]:
                path = _tree_path(graph, a, b)
                if path is None or not _linear_gate(graph, path, Chem):
                    continue
                paths.append(path)
        if not paths:
            return None
        scored = []
        for path in paths:
            scored.append(((-_suffix_count(graph, path, Chem), _path_key(graph, path)), path))
        top = min(k for k, _ in scored)
        for key, path in scored:
            if key != top:
                continue
            best = _best_for_skeleton(graph, path, False, Chem)
            if best is None:
                return None
            candidates.append((key, best, False))
        rule = "P-52.2.5.3/P-26"
    elif cyclomatic == 2:
        result = _two_cyclophanes(graph, Chem)
        if result is None:
            return None
        candidates.append(result)
        rule = "P-52.2.5.1(1)/P-44.2/P-26"
    else:
        return None
    winner = min(candidates, key=lambda row: row[1][0])
    winners = [row for row in candidates if row[1][0] == winner[1][0]]
    names = set()
    for _, best, _ in winners:
        names.add(_assemble(best[1], best[2]))
    if len(names) != 1 or None in names:
        return None
    name = names.pop()
    return PhaneName(name, winner[1][3], rule)


def _unit_ok_on_skeleton(graph, node, order, cyclic, adjacent_forbidden):
    kind, ref = graph.nodes[node]
    unit = graph.units[ref]
    if not unit.prefix or not unit.numberings:
        return False
    index = order.index(node)
    attachments = [graph.adj[node][order[j]][0] for j in _neighbor_positions(order, cyclic, index)]
    if len(set(attachments)) != len(attachments):
        return False
    if adjacent_forbidden and len(attachments) == 2:
        if graph.mol.GetBondBetweenAtoms(attachments[0], attachments[1]) is not None:
            return False
    for j in _neighbor_positions(order, cyclic, index):
        bond = graph.adj[node][order[j]][2]
        if bond.GetBondType() != Chem_single(bond):
            return False
    return True


def Chem_single(bond):
    # Compare against the bond's own enum type without importing RDKit here.
    return type(bond.GetBondType()).SINGLE


def _skeleton_bonds_single(graph, order, cyclic, chain_multiple=False):
    n = len(order)
    pairs = [(order[i], order[i + 1]) for i in range(n - 1)]
    if cyclic:
        pairs.append((order[-1], order[0]))
    for a, b in pairs:
        if b not in graph.adj[a]:
            return False
        bond = graph.adj[a][b][2]
        if bond.GetIsAromatic():
            return False
        chain = graph.nodes[a][0] == graph.nodes[b][0] == "atom"
        if bond.GetBondType() != Chem_single(bond) and not (chain_multiple and chain):
            return False
    return True


def _cycle_gate(graph, cycle, Chem, ignore=()):
    if len(cycle) < 6:
        return False
    unit_nodes = [n for n in cycle if graph.nodes[n][0] == "unit"]
    if len(unit_nodes) < 2:
        return False
    if not any(graph.units[graph.nodes[n][1]].mancude for n in unit_nodes):
        return False
    if any(not _skeleton_node_ok(graph, n, Chem) for n in cycle):
        return False
    if not _skeleton_bonds_single(graph, cycle, True, chain_multiple=True):
        return False
    if any(not _unit_ok_on_skeleton(graph, n, cycle, True, True) for n in unit_nodes):
        return False
    return _substituent_rings_ok(graph, set(cycle) | set(ignore))


def _linear_gate(graph, path, Chem):
    if len(path) < 7:
        return False
    if graph.nodes[path[0]][0] != "unit" or graph.nodes[path[-1]][0] != "unit":
        return False
    unit_nodes = [n for n in path if graph.nodes[n][0] == "unit"]
    if len(unit_nodes) < 4:
        return False
    # P-52.2.5.1: a phane has at least one mancude ring.
    if not any(graph.units[graph.nodes[n][1]].mancude for n in unit_nodes):
        return False
    if any(not _skeleton_node_ok(graph, n, Chem) for n in path):
        return False
    if not _skeleton_bonds_single(graph, path, False):
        return False
    if any(graph.units[graph.nodes[n][1]].hydro
           or not _unit_ok_on_skeleton(graph, n, path, False, False) for n in unit_nodes):
        return False
    return _substituent_rings_ok(graph, path)


def _substituent_rings_ok(graph, order):
    """Keep heterocyclic or unrecognised rings out of substituents (P-44.2 seniority
    between the phane and such rings is outside this producer)."""
    on = set(order)
    for n, (kind, ref) in enumerate(graph.nodes):
        if kind != "unit" or n in on:
            continue
        unit = graph.units[ref]
        if any(graph.mol.GetAtomWithIdx(i).GetAtomicNum() != 6 for i in unit.atoms):
            return False
    # Rings formed by substituent atoms outside small units (large rings) are
    # excluded by the cyclomatic count of the caller.
    return True


def _path_key(graph, path):
    mol = graph.mol
    units = [n for n in path if graph.nodes[n][0] == "unit"]
    counts = {}
    for n in path:
        kind, ref = graph.nodes[n]
        atoms = graph.units[ref].atoms if kind == "unit" else (ref,)
        for i in atoms:
            z = mol.GetAtomWithIdx(i).GetAtomicNum()
            if z != 6:
                counts[z] = counts.get(z, 0) + 1
    seniority = tuple(sorted(graph.units[graph.nodes[n][1]].seniority for n in units))
    return (-len(units), -sum(counts.values()), tuple(-counts.get(z, 0) for z in _HETERO_ORDER),
            seniority, -len(path))


def _cycles(graph):
    """Two vertex-disjoint simple cycles joined by one bridge edge, or None."""
    degree = {n: len(v) for n, v in graph.adj.items()}
    alive = set(graph.adj)
    leaves = [n for n in alive if degree[n] <= 1]
    while leaves:
        n = leaves.pop()
        if n not in alive:
            continue
        alive.discard(n)
        for m in graph.adj[n]:
            if m in alive:
                degree[m] -= 1
                if degree[m] == 1:
                    leaves.append(m)
    core = {n: [m for m in graph.adj[n] if m in alive] for n in alive}
    hubs = [n for n, ns in core.items() if len(ns) == 3]
    if len(hubs) != 2 or any(len(ns) not in {2, 3} for ns in core.values()):
        return None
    a, b = hubs
    if b not in core[a]:
        return None  # only a direct bond between the two cycles is supported
    cycles = []
    for hub, other in ((a, b), (b, a)):
        order = [hub]
        prev = other
        nxt = [m for m in core[hub] if m != other][0]
        while nxt != hub:
            if len(order) > len(core):
                return None
            order.append(nxt)
            following = [m for m in core[nxt] if m != order[-2]]
            if len(following) != 1:
                return None
            nxt = following[0]
        cycles.append(tuple(order))
    if set(cycles[0]) & set(cycles[1]) or len(cycles[0]) + len(cycles[1]) != len(core):
        return None
    return cycles, (a, b)


def _skeleton_atoms(graph, order):
    atoms = set()
    for node in order:
        kind, ref = graph.nodes[node]
        atoms |= graph.units[ref].atoms if kind == "unit" else {ref}
    return atoms


def _phane_seniority(graph, order):
    from .parent_selection import ring_seniority_key
    elements = {}
    rings = 1
    amps = []
    for node in order:
        kind, ref = graph.nodes[node]
        atoms = graph.units[ref].atoms if kind == "unit" else (ref,)
        if kind == "unit":
            unit = graph.units[ref]
            rings += 2 if unit.parent == "naphthalene" else 1
            amps.append(unit.seniority)
        for i in atoms:
            z = graph.mol.GetAtomWithIdx(i).GetAtomicNum()
            elements[z] = elements.get(z, 0) + 1
    return ring_seniority_key(tuple(sorted(elements.items())), rings) + (tuple(sorted(amps)),)


def _phane_prefix(graph, order, attach, Chem, also):
    best = _best_for_skeleton(graph, order, True, Chem, branches=((attach, None, "yl"),), also=also)
    if best is None:
        return None
    _, parent, prefixes, _ = best
    if len(prefixes) != 1 or not parent.endswith("e"):
        return None
    return parent[:-1] + "-" + prefixes[0][0] + "-yl"


def _two_cyclophanes(graph, Chem):
    found = _cycles(graph)
    if found is None:
        return None
    cycles, hubs = found
    if not all(_cycle_gate(graph, c, Chem, ignore=set(other))
               for c, other in ((cycles[0], cycles[1]), (cycles[1], cycles[0]))):
        return None
    if any(any(_multiple_bonds(graph, c, True)) for c in cycles) or any(u.hydro for u in graph.units):
        return None  # Unsaturation as a tie-break between two phanes is not decided here.
    rows = []
    for k in (0, 1):
        parent, sub = cycles[k], cycles[1 - k]
        parent_hub, sub_hub = hubs[k], hubs[1 - k]
        host, root, _ = graph.adj[parent_hub][sub_hub]
        sub_atoms = _skeleton_atoms(graph, sub)
        # The substituent phane must carry nothing else.
        heavy_outside = {a.GetIdx() for a in iter_atoms(graph.mol) if a.GetAtomicNum() > 1}
        bare = _best_for_skeleton(graph, parent, True, Chem, branches=(), also=sub_atoms)
        if bare is None:
            return None
        text = _phane_prefix(graph, sub, root, Chem, _skeleton_atoms(graph, parent))
        if text is None:
            return None
        special = {root: (text, frozenset(sub_atoms))}
        best = _best_for_skeleton(graph, parent, True, Chem, special=special, also=sub_atoms)
        if best is None:
            return None
        rows.append(((_phane_seniority(graph, parent), bare[0]), best))
    rows.sort(key=lambda row: row[0])
    if rows[0][0] == rows[1][0]:
        # Identical parents: both choices must spell the same name.
        if _assemble(rows[0][1][1], rows[0][1][2]) != _assemble(rows[1][1][1], rows[1][1][2]):
            return None
    return ((), rows[0][1], True)
