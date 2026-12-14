"""Unsubstituted heteromonocyclic parent hydrides (Blue Book P-22.2).

Names a whole, neutral molecule that is one ring and nothing else (every
atom in the ring, only hydrogen outside it) when the ring needs vocabulary or
conventions the general ring routes do not cover:

- P-22.2.2 Hantzsch-Widman names for 3- to 10-membered rings with the full
  Table 2.4 prefix set (B, Al, Ga, In, Tl, Si, Ge, Sn, Pb, P, As, Sb, Bi,
  halogens), the Table 2.5 stems including the 6A/6B/6C six-membered stems,
  elision of the final 'a' of prefixes and multiplying prefixes
  (P-22.2.2.1.1, P-22.2.2.1.2), indicated hydrogen (P-22.2.2.1.4) and
  omission of locants (P-22.2.2.1.7).
- P-22.2.3 skeletal replacement names for rings of eleven or more members,
  with double bond locants (P-31.1.3.2).
- P-22.2.6 rings of repeating heterounits, which take the names above.
- P-22.2.7 the lambda convention for ring atoms with nonstandard bonding
  numbers; lower locants go to the higher bonding number (P-22.2.7.2).

Only rings that hold a heteroatom outside N, O, S, Se and Te, an atom with a
nonstandard bonding number, or eleven or more members are named here; the
ordinary C/N/O/S/Se/Te rings, with their retained names, stay with the
general routes. Anything outside scope (charges, isotopes, radicals, stereo,
triple bonds, partly hydrogenated Hantzsch-Widman rings, cumulated double
bonds) returns None so the rest of the engine decides.
"""
from __future__ import annotations

from collections import Counter

# Table 2.4, in decreasing seniority, with standard bonding numbers.
_PREFIX = {
    "F": ("fluora", 1), "Cl": ("chlora", 1), "Br": ("broma", 1), "I": ("ioda", 1),
    "O": ("oxa", 2), "S": ("thia", 2), "Se": ("selena", 2), "Te": ("tellura", 2),
    "N": ("aza", 3), "P": ("phospha", 3), "As": ("arsa", 3), "Sb": ("stiba", 3),
    "Bi": ("bisma", 3), "Si": ("sila", 4), "Ge": ("germa", 4), "Sn": ("stanna", 4),
    "Pb": ("plumba", 4), "B": ("bora", 3), "Al": ("aluma", 3), "Ga": ("galla", 3),
    "In": ("indiga", 3), "Tl": ("thalla", 3),
}
_SENIORITY = tuple(_PREFIX)
_STANDARD = {**{s: b for s, (_, b) in _PREFIX.items()}, "C": 4}
_ORDINARY = frozenset({"N", "O", "S", "Se", "Te"})
_HALOGENS = frozenset({"F", "Cl", "Br", "I"})
# Table 2.5 six-membered groups.
_SIX_A = frozenset({"O", "S", "Se", "Te", "Bi"})
_SIX_B = frozenset({"N", "Si", "Ge", "Sn", "Pb"})

_MULT = {
    2: "di", 3: "tri", 4: "tetra", 5: "penta", 6: "hexa", 7: "hepta", 8: "octa",
    9: "nona", 10: "deca", 11: "undeca", 12: "dodeca", 13: "trideca", 14: "tetradeca",
    15: "pentadeca", 16: "hexadeca", 17: "heptadeca", 18: "octadeca", 19: "nonadeca",
    20: "icosa",
}
_ALKANE = {
    11: "undecane", 12: "dodecane", 13: "tridecane", 14: "tetradecane", 15: "pentadecane",
    16: "hexadecane", 17: "heptadecane", 18: "octadecane", 19: "nonadecane", 20: "icosane",
    21: "henicosane", 22: "docosane", 23: "tricosane", 24: "tetracosane", 25: "pentacosane",
    26: "hexacosane", 27: "heptacosane", 28: "octacosane", 29: "nonacosane", 30: "triacontane",
}
_VOWELS = "aeiou"
# P-22.2.1 Tables 2.2 and 2.3: retained names, keyed by ring size and the
# heteroatom locants by element; (unsaturated, saturated). They keep the
# lambda convention (P-22.2.7.1, 1H-1λ4-thiophene, 1λ4-thiopyran).
_RETAINED = {
    (5, (("N", (1,)),)): ("pyrrole", "pyrrolidine"),
    (5, (("O", (1,)),)): ("furan", ""),
    (5, (("S", (1,)),)): ("thiophene", ""),
    (5, (("Se", (1,)),)): ("selenophene", ""),
    (5, (("Te", (1,)),)): ("tellurophene", ""),
    (5, (("N", (1, 2)),)): ("pyrazole", "pyrazolidine"),
    (5, (("N", (1, 3)),)): ("imidazole", "imidazolidine"),
    (6, (("N", (1,)),)): ("pyridine", "piperidine"),
    (6, (("O", (1,)),)): ("pyran", ""),
    (6, (("S", (1,)),)): ("thiopyran", ""),
    (6, (("Se", (1,)),)): ("selenopyran", ""),
    (6, (("Te", (1,)),)): ("telluropyran", ""),
    (6, (("N", (1, 2)),)): ("pyridazine", ""),
    (6, (("N", (1, 3)),)): ("pyrimidine", ""),
    (6, (("N", (1, 4)),)): ("pyrazine", "piperazine"),
    (6, (("O", (1,)), ("N", (4,)))): ("", "morpholine"),
    (6, (("S", (1,)), ("N", (4,)))): ("", "thiomorpholine"),
    (6, (("Se", (1,)), ("N", (4,)))): ("", "selenomorpholine"),
    (6, (("Te", (1,)), ("N", (4,)))): ("", "telluromorpholine"),
}


def _cycle(mol):
    """Atom indices in ring order, or None when the molecule is not one bare ring."""
    n = mol.GetNumAtoms()
    if n < 3 or mol.GetNumBonds() != n:
        return None
    if any(atom.GetDegree() != 2 for atom in mol.GetAtoms()):
        return None
    order, prev = [0], None
    while True:
        cur = order[-1]
        nxt = [nb.GetIdx() for nb in mol.GetAtomWithIdx(cur).GetNeighbors() if nb.GetIdx() != prev]
        if not nxt:
            return None
        step = nxt[0]
        if step == order[0]:
            break
        if step in order:
            return None
        prev = cur
        order.append(step)
    return order if len(order) == n else None


def _max_matching(eligible, size):
    """Largest set of non-adjacent ring edges whose atoms are all eligible."""
    edges = [i for i in range(size) if eligible[i] and eligible[(i + 1) % size]]
    if len(edges) == size:  # every atom eligible: a cycle of length size
        return size // 2
    best = 0
    # Break the cycle at an ineligible atom: what is left is a set of paths.
    start = next(i for i in range(size) if not eligible[i])
    run = 0
    for k in range(1, size + 1):
        i = (start + k) % size
        if eligible[i]:
            run += 1
        else:
            best += run // 2
            run = 0
    return best


def _elide(word, following):
    return word[:-1] if word.endswith("a") and following[:1] in _VOWELS else word


def _hw_stem(symbols, size, unsaturated):
    present = set(symbols) - {"C"}
    has_n = "N" in present
    if size == 3:
        if unsaturated:
            return "irine" if present == {"N"} else "irene"
        return "iridine" if has_n else "irane"
    if size == 4:
        return "ete" if unsaturated else ("etidine" if has_n else "etane")
    if size == 5:
        return "ole" if unsaturated else ("olidine" if has_n else "olane")
    if size == 6:
        last = max(present, key=_SENIORITY.index)
        if last in _SIX_A:
            return "ine" if unsaturated else "ane"
        if last in _SIX_B:
            return "ine" if unsaturated else "inane"
        return "inine" if unsaturated else "inane"
    return {7: ("epine", "epane"), 8: ("ocine", "ocane"), 9: ("onine", "onane"),
            10: ("ecine", "ecane")}[size][0 if unsaturated else 1]


def _dihedral_key(seq):
    n = len(seq)
    rev = seq[::-1]
    return min(o[i:] + o[:i] for o in (seq, rev) for i in range(n))


def _placement_unambiguous(symbols):
    """P-22.2.2.1.7: only one arrangement of these ring atoms exists."""
    counts = Counter(symbols)
    hetero = sum(v for k, v in counts.items() if k != "C")
    if hetero <= 1:
        return True
    elements = sorted(counts)
    n = len(symbols)
    seen = set()
    remaining = dict(counts)
    seq = []

    def visit():
        if len(seq) == n:
            seen.add(_dihedral_key(tuple(seq)))
            return len(seen) > 1
        for e in elements:
            if remaining[e]:
                remaining[e] -= 1
                seq.append(e)
                stop = visit()
                seq.pop()
                remaining[e] += 1
                if stop:
                    return True
        return False

    visit()
    return len(seen) == 1


def heteromonocycle_parent_name(mol):
    """Return the P-22.2 name of a bare heteromonocycle needing it, or None."""
    from rdkit import Chem

    atoms = list(mol.GetAtoms())
    if not 3 <= len(atoms) <= 30:
        return None
    for atom in atoms:
        symbol = atom.GetSymbol()
        if (symbol not in _STANDARD or atom.GetFormalCharge() or atom.GetIsotope()
                or atom.GetNumRadicalElectrons() or atom.HasQuery()
                or atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED):
            return None
    order = _cycle(mol)
    if order is None:
        return None
    if any(a.GetIsAromatic() for a in atoms):
        mol = Chem.Mol(mol)
        try:
            Chem.Kekulize(mol, clearAromaticFlags=True)
        except Exception:  # noqa: BLE001 - not kekulizable: not ours to name
            return None
    size = len(order)
    pos = {idx: k for k, idx in enumerate(order)}
    seq = [mol.GetAtomWithIdx(i) for i in order]
    symbols = [a.GetSymbol() for a in seq]
    if all(s == "C" for s in symbols):
        return None
    hs = [a.GetTotalNumHs() for a in seq]
    double = [0] * size  # double[k]: ring bond k-(k+1) is double
    for bond in mol.GetBonds():
        order_ = bond.GetBondTypeAsDouble()
        if bond.GetStereo() != Chem.BondStereo.STEREONONE:
            return None
        if order_ not in (1.0, 2.0):
            return None
        a, b = pos[bond.GetBeginAtomIdx()], pos[bond.GetEndAtomIdx()]
        k = a if (a + 1) % size == b else b
        if (k + 1) % size not in (a, b):
            return None
        if order_ == 2.0:
            double[k] = 1
    in_double = [double[k] + double[k - 1] for k in range(size)]
    if any(c > 1 for c in in_double):
        return None  # cumulated double bonds (e.g. 1λ6-thiopyran) not handled
    bonding = [2 + in_double[k] + hs[k] for k in range(size)]
    lam = [bonding[k] != _STANDARD[symbols[k]] for k in range(size)]
    if any(lam[k] and symbols[k] == "C" for k in range(size)):
        return None
    if any(lam[k] and symbols[k] in _HALOGENS and bonding[k] not in (3, 5, 7)
           for k in range(size)):
        return None
    hetero = [s != "C" for s in symbols]
    if not (size >= 11 or any(lam) or any(s not in _ORDINARY and s != "C" for s in symbols)):
        return None

    n_double = sum(double)
    unsaturated = False
    indicated = [False] * size
    if size <= 10:
        eligible = [bonding[k] - 2 >= 1 for k in range(size)]
        maximum = _max_matching(eligible, size)
        if n_double and n_double != maximum:
            return None  # partly hydrogenated: hydro prefixes are not handled here
        unsaturated = n_double > 0
        if unsaturated:
            indicated = [eligible[k] and not in_double[k] and hs[k] > 0 for k in range(size)]

    senior = min((s for s in symbols if s != "C"), key=_SENIORITY.index)
    best = None
    for start in range(size):
        if symbols[start] != senior:
            continue
        for step in (1, -1):
            perm = [(start + step * i) % size for i in range(size)]  # locant i+1 -> position
            loc = {p: i + 1 for i, p in enumerate(perm)}
            het = tuple(sorted(loc[p] for p in range(size) if hetero[p]))
            by_element = tuple(tuple(sorted(loc[p] for p in range(size) if symbols[p] == e))
                               for e in _SENIORITY if e in symbols)
            ind = tuple(sorted(loc[p] for p in range(size) if indicated[p]))
            lam_locs = tuple(sorted(loc[p] for p in range(size) if lam[p]))
            lam_bond = tuple(-bonding[perm[i - 1]] for i in lam_locs)
            enes = []
            for k in range(size):
                if double[k]:
                    a, b = loc[k], loc[(k + 1) % size]
                    enes.append(min(a, b) if abs(a - b) == 1 else max(a, b))
            key = (het, by_element, ind, lam_locs, lam_bond, tuple(sorted(enes)))
            if best is None or key < best[0]:
                best = (key, perm, loc)
    if best is None:
        return None
    key, perm, loc = best
    enes = key[5]
    if size in enes:
        return None  # a double bond between the last atom and atom 1

    def locant_text(p):
        return f"{loc[p]}λ{bonding[p]}" if lam[p] else str(loc[p])

    groups = []  # (element, [positions in locant order])
    for e in _SENIORITY:
        ps = sorted((p for p in range(size) if symbols[p] == e), key=lambda p: loc[p])
        if ps:
            groups.append((e, ps))

    if size <= 10:
        signature = (size, tuple((e, tuple(loc[p] for p in ps)) for e, ps in groups))
        retained = _RETAINED.get(signature, ("", ""))[0 if unsaturated else 1]
        if retained:
            # Only the lambda locants are cited with a retained name.
            name = ",".join(locant_text(p) for _, ps in groups for p in ps if lam[p])
            name = f"{name}-{retained}" if name else retained
            if any(indicated):
                name = ",".join(f"{i}H" for i in key[2]) + "-" + name
            return name
        stem = _hw_stem(symbols, size, unsaturated)
        words = []
        for e, ps in groups:
            prefix = _PREFIX[e][0]
            mult = _MULT[len(ps)] if len(ps) > 1 else ""
            words.append(_elide(mult, prefix) + prefix)
        text = "".join(_elide(w, nxt) for w, nxt in zip(words, words[1:] + [stem])) + stem
        locants = [p for _, ps in groups for p in ps]
        show = any(lam) or not _placement_unambiguous(symbols)
        name = (",".join(locant_text(p) for p in locants) + "-" + text) if show else text
        if any(indicated):
            name = ",".join(f"{i}H" for i in key[2]) + "-" + name
        return name

    if size not in _ALKANE or "Al" in symbols or "In" in symbols:
        # OPSIN 2.9 reads 'aluma' and 'indiga' only in Hantzsch-Widman names;
        # keep the general route's replacement names for these rings so the
        # OPSIN round trip does not drop.
        return None
    parts = []
    # Locants are omitted for one heteroatom (P-22.2.3.2.1) and for a ring of
    # one element only (P-22.2.5, dodecasilacyclododecane).
    single = (len(groups) == 1 and (len(groups[0][1]) == 1 or len(groups[0][1]) == size)
              and not any(lam) and not enes)
    for e, ps in groups:
        prefix = _PREFIX[e][0]
        mult = _MULT[len(ps)] if len(ps) > 1 else ""
        word = mult + prefix
        parts.append(word if single else ",".join(locant_text(p) for p in ps) + "-" + word)
    alkane = _ALKANE[size]
    if enes:
        count = len(enes)
        base = alkane[:-3]  # 'tridec'
        ene = "ene" if count == 1 else _MULT[count] + "ene"
        joint = base + ("a" if count > 1 else "")
        ring = f"cyclo{joint}-{','.join(map(str, enes))}-{ene}"
    else:
        ring = "cyclo" + alkane
    return "-".join(parts) + ring
