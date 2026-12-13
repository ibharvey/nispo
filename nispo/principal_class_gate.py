"""P-41 principal-class gate for the general (fallback) candidate pool.

When no dedicated writer accepts a molecule, the general pool can hold both a
name that cites the senior characteristic group as a suffix and names that
cite it only as a prefix (``2-diazo-1-oxo-1-phenylethane``) or that cite a
junior group as the suffix (``1-(4-formylphenyl)methan-1-thione``).  The
heuristic ranker does not compare P-41 classes, so it can pick either.

P-41 / P-44.1.1 require the senior class to be the suffix whenever a name can
express it so.  This gate finds the senior class on the original graph and,
when at least one pool name cites exactly that class as its suffix, drops the
pool names whose suffix is a different, recognized class or that have no
suffix at all.  Names it cannot classify (functional-class names, ions,
multi-word names) are kept, so the gate never removes the only candidates of
a family it does not understand.
"""

from __future__ import annotations

import re
from functools import lru_cache

# P-41 class numbers (seniority order: lower is senior).
ACID, ANHYDRIDE, ESTER, ACID_HALIDE, AMIDE, HYDRAZIDE, IMIDE = 7, 8, 9, 10, 11, 12, 13
NITRILE, ALDEHYDE, KETONE, ALCOHOL, HYDROPEROXIDE, AMINE, IMINE = 14, 15, 16, 17, 18, 19, 20
HYDRIDE = 99  # a name with no principal-group suffix

_CHALCOGEN_RANK = {8: 0, 16: 1, 34: 2, 52: 3}
_CHALCOGEN_SMARTS = "[O,S,Se,Te]"

# (class, smarts, index of the chalcogen atom used for O>S>Se>Te, or None)
_GRAPH_PATTERNS = (
    # Carbon acids and their chalcogen / imidic / peroxy analogues.
    (ACID, "[CX3;+0](=[O,S,Se,Te,N;+0])[O,S,Se,Te;X2;H1;+0]", None),
    (ACID, "[CX3;+0](=[O,S,Se,Te;+0])[O,S,Se,Te;X2;+0][O,S,Se,Te;X2;H1;+0]", None),
    # Heteroatom oxoacids attached to carbon (sulfonic, sulfinic, seleninic,
    # tellurinic, phosphonic, arsonic, ...).
    (ACID, "[#6][S,Se,Te,P,As,Sb;+0](=[O,S,Se,Te,N;+0])[O,S,Se,Te;X2;H1;+0]", None),
    (ANHYDRIDE, "[CX3;+0](=[O,S,Se,Te;+0])[O,S,Se,Te;X2;+0][CX3;+0]=[O,S,Se,Te;+0]", None),
    (ESTER, "[CX3;+0](=[O,S,Se,Te;+0])[O,S,Se,Te;X2;+0][#6;!$([CX3]=[O,S,Se,Te])]", None),
    (ACID_HALIDE, "[CX3;+0](=[O,S,Se,Te;+0])[F,Cl,Br,I]", None),
    (HYDRAZIDE, "[CX3;+0](=[O,S,Se,Te,N;+0])[NX3;+0][NX3;+0]", None),
    (AMIDE, "[CX3;+0;!R](=[O,S,Se,Te;+0])[NX3;+0;!$(N[NX3])]", None),
    (AMIDE, "[CX3;+0;!R](=[NX2;+0])[NX3;H2;+0]", None),
    (NITRILE, "[#6][CX2;+0]#[NX1;+0]", None),
    (ALDEHYDE, "[CX3;H1,H2;+0]=[O,S,Se,Te;+0]", 1),
    (KETONE, "[#6][CX3;+0](=[O,S,Se,Te;+0])[#6]", 2),
    (ALCOHOL, "[#6;!$([CX3]=[O,S,Se,Te,N])][O,S,Se,Te;X2;H1;+0]", 1),
    (HYDROPEROXIDE, "[#6][O,S,Se,Te;X2;+0][O,S,Se,Te;X2;H1;+0]", None),
    # Amines: N bonded only to C/H, not to an acyl/imidoyl carbon.
    (AMINE, "[NX3;+0;!$(N[!#6;!#1]);!$(N[CX3]=[O,S,Se,Te,N]);!$(Na)]([#6])", None),
    (AMINE, "[NX3;+0;!$(N[!#6;!#1]);!$(N[CX3]=[O,S,Se,Te,N])]([c])", None),
    (IMINE, "[CX3;+0;!R]=[NX2;+0;!$(N[!#6;!#1])]", None),
)


@lru_cache(maxsize=None)
def _compiled(Chem):
    return tuple((cls, Chem.MolFromSmarts(smarts), chalcogen)
                 for cls, smarts, chalcogen in _GRAPH_PATTERNS)


def graph_senior_class(mol, Chem):
    """Return (P-41 class, chalcogen rank) of the senior group, or None.

    Returns None when the graph has charged atoms that the classes above do
    not describe and a group could be hidden behind them, or when no class is
    present.  Charged spectators such as a diazo or nitro group are allowed:
    they are always prefixes.
    """
    best = None
    for cls, query, chalcogen_idx in _compiled(Chem):
        if query is None:
            continue
        for match in mol.GetSubstructMatches(query):
            rank = 0
            if chalcogen_idx is not None:
                rank = _CHALCOGEN_RANK.get(mol.GetAtomWithIdx(match[chalcogen_idx]).GetAtomicNum(), 0)
            key = (cls, rank)
            if best is None or key < best:
                best = key
    return best


_ION_ENDINGS = ("ium", "ide", "uide", "ylium", "ate", "ite", "olate", "ylidene", "yl", "diyl")


def name_suffix_class(name: str):
    """Return (P-41 class, chalcogen rank) of the suffix a name cites.

    ``HYDRIDE`` means the name cites no principal-group suffix.  None means
    the name is not a single substitutive word this gate understands.
    """
    n = name.strip()
    if not n:
        return None
    if n.endswith(" acid"):
        return (ACID, 0)
    if " " in n or n.endswith(("oxide", "sulfide")):
        return None
    word = re.sub(r"[\)\]\}]+$", "", n)
    if word.endswith("hydrazide"):
        return (HYDRAZIDE, 0)
    if word.endswith("amide") or word.endswith("amidine"):
        return (AMIDE, 0)
    if word.endswith("imide"):
        return (IMIDE, 0)
    if word.endswith("nitrile"):
        return (NITRILE, 0)
    if word.endswith("peroxol"):
        return (HYDROPEROXIDE, 0)
    for ending, rank in (("tellurol", 3), ("selenol", 2), ("thiol", 1), ("ol", 0)):
        if word.endswith(ending):
            return (ALCOHOL, rank)
    for ending, rank in (("telluraldehyde", 3), ("selenaldehyde", 2), ("thialdehyde", 1),
                         ("aldehyde", 0), ("tellal", 3), ("selenal", 2), ("thial", 1), ("al", 0)):
        if word.endswith(ending):
            return (ALDEHYDE, rank)
    for ending, rank in (("tellone", 3), ("selone", 2), ("thione", 1), ("one", 0)):
        if word.endswith(ending):
            return (KETONE, rank)
    if word.endswith("imine"):
        return (IMINE, 0)
    if word.endswith("amine"):
        return (AMINE, 0)
    if word.endswith(_ION_ENDINGS):
        return None
    return (HYDRIDE, 0)


_PSEUDOKETONE = None


def _pseudoketone_query():
    global _PSEUDOKETONE
    if _PSEUDOKETONE is None:
        from rdkit import Chem
        _PSEUDOKETONE = Chem.MolFromSmarts("[#6;R;+0](=[O,S,Se,Te;+0;!R])@[!#6;!#1;R]")
    return _PSEUDOKETONE


_SPECTATOR_SMARTS = ("[N+](=O)[O-]", "[N+]=[N-]", "[N-]=[N+]=[N-]", "[N+]#[N]")


def _neutral_or_spectator_charges(mol, Chem):
    """True when every charged atom sits in a group that is always a prefix."""
    charged = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge()}
    if not charged:
        return True
    if len(Chem.GetMolFrags(mol)) > 1:
        return False
    covered = set()
    for smarts in _SPECTATOR_SMARTS:
        query = Chem.MolFromSmarts(smarts)
        for match in mol.GetSubstructMatches(query):
            covered.update(match)
    return charged <= covered


def gate_principal_class(mol, Chem, items, name_of):
    """Keep pool items that cite the graph's senior class as the suffix.

    Applies only when some item cites exactly that class (and chalcogen) as
    its suffix; otherwise the pool is returned unchanged.
    """
    if len(items) < 2 or not _neutral_or_spectator_charges(mol, Chem):
        return items
    if mol.HasSubstructMatch(_pseudoketone_query()):
        # A ring carbon with an exocyclic =O/=S/=Se/=Te next to a ring
        # heteroatom (lactam, heterocyclic thione: P-64.1.2) is a
        # pseudoketone, senior to the classes below it, but the patterns
        # above do not model it. Leave such molecules to the ranker.
        return items
    if any(atom.GetIsotope() for atom in mol.GetAtoms()):
        # The class check reads only the name ending, not its isotope
        # descriptors, so it cannot tell a candidate that keeps every label
        # from one that drops some. Leave labelled molecules to the ranker.
        return items
    try:
        senior = graph_senior_class(mol, Chem)
    except Exception:
        return items
    if senior is None:
        return items
    classes = [name_suffix_class(name_of(item) or "") for item in items]
    if not any(c == senior for c in classes):
        return items
    kept = [item for item, c in zip(items, classes) if c is None or c == senior]
    return kept or items
