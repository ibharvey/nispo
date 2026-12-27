"""Acyl and acylamino prefixes that hold a cation or a ring anion (Blue Book P-65.1.7, P-66.1.1.4.3, P-73.6).

The prefix is read from the name of the anion of its acid: 1-methylpyridin-1-ium-3-carboxylate gives
1-methylpyridin-1-ium-3-carbonyl, and with NH beside it 1-methylpyridin-1-ium-3-carboxamido.
"""
from __future__ import annotations

import re

_ANION = re.compile(r'(?:(?P<ring>-carboxylate)|(?P<chain>[a-z]oate)|(?P<acetate>acetate))$')
_ACYL = {'ring': ('carboxylate', 'carbonyl', 'carboxamido'), 'chain': ('ate', 'yl', 'amido'),
         'acetate': ('acetate', 'acetyl', 'acetamido')}


def ionic_arm(mol, Chem, root, link):
    """The prefix of any arm by the writer of ionic names, or ''."""
    from .centre_parents import Declined, Namer

    try:
        return Namer(mol, Chem).prefix(root, link)
    except Declined:
        return ''


def ionic_acyl_arm(mol, Chem, root, link):
    """The prefix of the arm at ``root``, an acyl carbon atom or the NH of an acylamino group, or ''."""
    from .branch_rules import collect_subtree
    from .class_followups import _name
    from .configuration_census import cites_configuration
    from .senior_class_repairs import _same_labels

    amino = mol.GetAtomWithIdx(root)
    carbon, host = root, link
    if amino.GetAtomicNum() == 7:
        if amino.GetDegree() != 2 or amino.GetTotalNumHs() != 1 or amino.GetFormalCharge():
            return ''
        carbon, host = next(n.GetIdx() for n in amino.GetNeighbors() if n.GetIdx() != link), root
    centre = mol.GetAtomWithIdx(carbon)
    if (centre.GetAtomicNum() != 6 or centre.IsInRing() or centre.GetDegree() != 3 or not any(
            bond.GetBondTypeAsDouble() == 2 and bond.GetOtherAtom(centre).GetAtomicNum() == 8
            and bond.GetOtherAtom(centre).GetDegree() == 1 for bond in centre.GetBonds())):
        return ''
    branch = set(collect_subtree(mol, carbon, host))
    if host in branch:
        return ''
    copy = Chem.RWMol(mol)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    oxygen = copy.GetAtomWithIdx(host)
    oxygen.SetAtomicNum(8)
    oxygen.SetFormalCharge(-1)
    oxygen.SetNumExplicitHs(0)
    oxygen.SetNoImplicit(True)
    oxygen.SetIsAromatic(False)
    oxygen.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    for i in sorted(set(range(mol.GetNumAtoms())) - branch - {host}, reverse=True):
        copy.RemoveAtom(i)
    acid = copy.GetMol()
    if Chem.SanitizeMol(acid, catchErrors=True) or len(Chem.GetMolFrags(acid)) != 1:
        return ''
    Chem.AssignStereochemistry(acid, cleanIt=True, force=True)
    if not _same_labels(source, acid, Chem, {host}):
        return ''
    name = _name(Chem.RWMol(acid), Chem)
    found = _ANION.search(name)
    if not found or 'carboxylato' in name or ' ' in name or not cites_configuration(acid, Chem, name):
        return ''
    ending, acyl, amido = _ACYL[found.lastgroup]
    return name[:-len(ending)] + (acyl if carbon == root else amido)
