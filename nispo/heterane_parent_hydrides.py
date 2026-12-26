"""Unsubstituted heteroatom parent hydrides with no carbon (Blue Book P-21).

Names whole, neutral molecules made only of Group 13 to 17 heteroatoms and
hydrogen, as their parent hydride names:

- P-21.1.1.1 mononuclear hydrides with standard bonding numbers (Table 2.1);
  common names are not used for preferred names (P-21.1.1.2).
- P-21.1.2.1 mononuclear hydrides with nonstandard bonding numbers (λn).
- P-21.2.2 homogeneous unbranched chains, keeping the retained name for N2H4
  (P-12.3).
- P-21.2.3.1 chains of alternating atoms a(ba)n terminated by the element later
  in the seniority order; with nitrogen in the chain an amine name is used.
- P-31.1.4 the same chains with double bonds, as '-ene' and '-diene'.
- P-21.2.4 nonstandard bonding numbers in chains, as λn after each locant, with
  low locants first to the λ atoms and then to the higher bonding number.
- P-44.1.2 a two-element chain of one senior hydride run and one terminal atom
  of a less senior element, named substitutively.

Anything else (carbon, rings, branches, other multiple bonds, charges, isotopes,
stereo, halogens in chains, chalcogen-terminated mixed chains that need a
suffix) returns None so the rest of the engine decides.
"""
from __future__ import annotations

# Table 2.1 and the standard bonding numbers of P-14.1.
_HYDRIDE = {
    "B": ("borane", 3), "Al": ("alumane", 3), "Ga": ("gallane", 3), "In": ("indigane", 3),
    "Tl": ("thallane", 3),
    "Si": ("silane", 4), "Ge": ("germane", 4), "Sn": ("stannane", 4), "Pb": ("plumbane", 4),
    "N": ("azane", 3), "P": ("phosphane", 3), "As": ("arsane", 3), "Sb": ("stibane", 3),
    "Bi": ("bismuthane", 3),
    "O": ("oxidane", 2), "S": ("sulfane", 2), "Se": ("selane", 2), "Te": ("tellane", 2),
    "Po": ("polane", 2),
    "F": ("fluorane", 1), "Cl": ("chlorane", 1), "Br": ("bromane", 1), "I": ("iodane", 1),
    "At": ("astatane", 1),
}
_HALOGENS = frozenset({"F", "Cl", "Br", "I", "At"})
_CHALCOGENS = frozenset({"O", "S", "Se", "Te", "Po"})
# Table 2.4 'a' terms.
_A_TERM = {
    "O": "oxa", "S": "thia", "Se": "selena", "Te": "tellura", "Po": "polona",
    "N": "aza", "P": "phospha", "As": "arsa", "Sb": "stiba", "Bi": "bisma",
    "Si": "sila", "Ge": "germa", "Sn": "stanna", "Pb": "plumba",
    "B": "bora", "Al": "aluma", "Ga": "galla", "In": "inda", "Tl": "thalla",
}
# P-21.2.3.1: O > S > Se > Te > N > P > As > Sb > Bi > Si > Ge > Sn > Pb > B > Al > Ga > In > Tl.
_ALTERNATION_ORDER = ("O", "S", "Se", "Te", "N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb",
                      "B", "Al", "Ga", "In", "Tl")
# P-44.1.2: seniority of heteroatom parent hydrides.
_PARENT_ORDER = ("N", "P", "As", "Sb", "Bi", "Si", "Ge", "Sn", "Pb", "B", "Al", "Ga", "In", "Tl",
                 "O", "S", "Se", "Te")
# Substituent prefixes of the mononuclear hydrides (P-29.3); Group 14 use 'yl'.
_PREFIX = {
    "Si": "silyl", "Ge": "germyl", "Sn": "stannyl", "Pb": "plumbyl",
    "B": "boranyl", "Al": "alumanyl", "Ga": "gallanyl", "In": "indiganyl", "Tl": "thallanyl",
    "P": "phosphanyl", "As": "arsanyl", "Sb": "stibanyl", "Bi": "bismuthanyl",
}
_NUMERAL = {
    2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa", 7: "hepta", 8: "octa", 9: "nona",
    10: "deca", 11: "undeca", 12: "dodeca", 13: "trideca", 14: "tetradeca", 15: "pentadeca",
    16: "hexadeca", 17: "heptadeca", 18: "octadeca", 19: "nonadeca", 20: "icosa", 21: "henicosa", 22: "docosa", 23: "tricosa", 24: "tetracosa", 25: "pentacosa",
    26: "hexacosa", 27: "heptacosa", 28: "octacosa", 29: "nonacosa", 30: "triaconta",
}
_SUBVALENT = {"B": 1, "Al": 1, "Ga": 1, "In": 1, "Tl": 1, "Si": 2, "Ge": 2, "Sn": 2, "Pb": 2}


def _bonding_number(atom):
    return int(round(sum(b.GetBondTypeAsDouble() for b in atom.GetBonds()))) + atom.GetTotalNumHs()


def _lambda(bonding, symbol):
    return "" if bonding == _HYDRIDE[symbol][1] else f"λ{bonding}"


def _mononuclear(atom):
    symbol = atom.GetSymbol()
    name, standard = _HYDRIDE[symbol]
    bonding = atom.GetTotalNumHs()
    radicals = atom.GetNumRadicalElectrons()
    if radicals and bonding != standard:
        # RDKit can mark a heavy hydride with its full standard bonding number
        # as a radical; that hydride is saturated and named as usual.
        # P-21.1.2.1: a Group 13/14 hydride with fewer hydrogens than its
        # standard bonding number keeps the missing electrons as a lone pair
        # (λ2, λ1); anything else is a radical (P-71).
        if symbol not in _SUBVALENT or bonding != _SUBVALENT[symbol] or radicals != standard - bonding:
            return None
    if bonding == standard:
        return name
    if bonding < 1 or symbol in _HALOGENS and bonding not in (3, 5, 7):
        return None
    return f"λ{bonding}-{name}"


def _chain_order(mol):
    """Atom indices along an unbranched acyclic chain, or None."""
    n = mol.GetNumAtoms()
    if n == 1:
        return [0]
    ends = [a.GetIdx() for a in mol.GetAtoms() if a.GetDegree() == 1]
    if len(ends) != 2 or any(a.GetDegree() > 2 for a in mol.GetAtoms()):
        return None
    order, prev = [ends[0]], None
    while len(order) < n:
        cur = order[-1]
        nxt = [nb.GetIdx() for nb in mol.GetAtomWithIdx(cur).GetNeighbors() if nb.GetIdx() != prev]
        if len(nxt) != 1:
            return None
        prev = cur
        order.append(nxt[0])
    return order


def _lambda_locants(bondings, symbols):
    """λ descriptors for a chain numbered either way (P-21.2.4.1, P-21.2.4.2)."""
    def descriptors(seq):
        return [(i + 1, b) for i, (b, s) in enumerate(seq) if b != _HYDRIDE[s][1]]
    fwd = descriptors(list(zip(bondings, symbols)))
    rev = descriptors(list(zip(bondings[::-1], symbols[::-1])))
    def key(d):
        return ([i for i, _ in d], [-b for _, b in d])
    best = min(fwd, rev, key=key)
    return ",".join(f"{i}λ{b}" for i, b in best)


def _elide(term, following):
    return term[:-1] if term.endswith("a") and following[:1] in "aeiou" else term


def heterane_parent_hydride_name(mol):
    """Return the P-21 name of a carbon-free parent hydride molecule, or None."""
    atoms = list(mol.GetAtoms())
    if not atoms or len(atoms) > 20:
        return None
    for a in atoms:
        if (a.GetSymbol() not in _HYDRIDE or a.GetFormalCharge() or a.GetIsotope()
                or a.GetIsAromatic() or a.HasQuery()):
            return None
    if mol.GetNumAtoms() == 1:
        return _mononuclear(atoms[0])
    if any(a.GetNumRadicalElectrons() for a in atoms):
        return None
    if any(b.GetBondTypeAsDouble() not in (1.0, 2.0) or b.GetStereo() != b.GetStereo().STEREONONE
           for b in mol.GetBonds()):
        return None
    if any(a.GetSymbol() in _HALOGENS for a in atoms):
        return None
    order = _chain_order(mol)
    if order is None:
        return None
    if any(b.GetBondTypeAsDouble() == 2.0 for b in mol.GetBonds()):
        return _unsaturated_alternating_name(mol, order)
    seq = [mol.GetAtomWithIdx(i) for i in order]
    symbols = [a.GetSymbol() for a in seq]
    bondings = [_bonding_number(a) for a in seq]
    if any(b < 1 for b in bondings):
        return None
    n = len(seq)
    elements = set(symbols)
    lam = _lambda_locants(bondings, symbols)

    if len(elements) == 1:
        symbol = symbols[0]
        if symbol == "N" and n == 2 and not lam:
            return "hydrazine"
        if n not in _NUMERAL:
            return None
        name = _NUMERAL[n] + _HYDRIDE[symbol][0]
        if symbol == "B":
            return f"{name}({n + 2})" if not lam else None     # P-68.1.1.2
        return f"{lam}-{name}" if lam else name

    if len(elements) == 2:
        x, y = symbols[0], symbols[1]
        alternating = n % 2 == 1 and all(s == (x if i % 2 == 0 else y) for i, s in enumerate(symbols))
        if alternating and _ALTERNATION_ORDER.index(x) > _ALTERNATION_ORDER.index(y):
            if y == "N":
                # P-21.2.3.1: nitrogen makes it an amine (P-62).
                if n != 3 or lam or x not in _PREFIX:
                    return None
                return f"N-{_PREFIX[x]}{_HYDRIDE[x][0][:-1]}amine"
            count = (n + 1) // 2
            if count not in _NUMERAL:
                return None
            ending = _A_TERM[y][:-1] + "ane"
            name = _NUMERAL[count] + _elide(_A_TERM[x], ending) + ending
            return f"{lam}-{name}" if lam else name
        if n == 2 and "N" in elements and "B" in elements and not lam:
            return "boranamine"             # P-62.2.1.1.2
        return _terminal_substituent_name(symbols, bondings)
    return None


def _unsaturated_alternating_name(mol, order):
    """P-31.1.4 on a P-21.2.3.1 chain: '-ene' endings on an a(ba)n hydride."""
    symbols = [mol.GetAtomWithIdx(i).GetSymbol() for i in order]
    x, y, n = symbols[0], symbols[1], len(symbols)
    if (n < 3 or n % 2 == 0 or x == y or y == "N" or (n + 1) // 2 not in _NUMERAL
            or any(s != (y if i % 2 else x) for i, s in enumerate(symbols))
            or _ALTERNATION_ORDER.index(x) < _ALTERNATION_ORDER.index(y)
            or any(_bonding_number(mol.GetAtomWithIdx(i)) != _HYDRIDE[s][1]
                   for i, s in zip(order, symbols))):
        return None
    rows = []
    for path in (order, order[::-1]):
        rows.append([k for k, (a, b) in enumerate(zip(path, path[1:]), 1)
                     if mol.GetBondBetweenAtoms(a, b).GetBondTypeAsDouble() == 2.0])
    enes, term = min(rows), _A_TERM[y]
    count = "" if len(enes) == 1 else _NUMERAL[len(enes)]
    return (_NUMERAL[(n + 1) // 2] + _elide(_A_TERM[x], term) + (term if count else term[:-1])
            + f"-{','.join(map(str, enes))}-{count}ene")


def _terminal_substituent_name(symbols, bondings):
    """P-44.1.2: a senior hydride run carrying one less senior terminal atom."""
    if any(b != _HYDRIDE[s][1] for s, b in zip(symbols, bondings)):
        return None
    for seq in (symbols, symbols[::-1]):
        head, run = seq[0], seq[1:]
        if len(set(run)) != 1 or head == run[0]:
            continue
        parent = run[0]
        if head not in _PREFIX or parent in _CHALCOGENS or head in _CHALCOGENS:
            continue
        if _PARENT_ORDER.index(parent) > _PARENT_ORDER.index(head):
            continue
        if len(run) == 1:
            return _PREFIX[head] + _HYDRIDE[parent][0]
        if len(run) == 2 and parent == "N":
            return _PREFIX[head] + "hydrazine"
    return None
