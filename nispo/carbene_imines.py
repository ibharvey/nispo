"""Imines of the divalent hydride lambda2-methane, R-N=C: (P-21.1.2.1, P-61.9, P-62.3).

The neutral carbon atom of such a carbene tautomer has bonding number two, so
the parent is lambda2-methanimine and its nitrogen atom carries the prefix.
"""
from __future__ import annotations

from .bluebook_ionic_acid_methods import _out
from .formatting import format_prefixes
from .heteroatom_hydrides import _all_groups, _carbonyls, _order
from .heteroatom_prefixes import branch_prefix


def carbene_imine_decision(mol, Chem, carbene):
    site, nitrogen = carbene.GetIdx(), carbene.GetNeighbors()[0]
    if (nitrogen.GetAtomicNum() != 7 or _order(mol, site, nitrogen.GetIdx()) != 2
            or carbene.GetTotalNumHs() or nitrogen.IsInRing() or nitrogen.GetTotalValence() != 3
            or len(Chem.GetMolFrags(mol)) != 1 or mol.GetStereoGroups()
            or any(a.GetFormalCharge() or a.GetIsotope() or int(a.GetChiralTag()) or a.HasQuery()
                   or a.GetNumRadicalElectrons() and a.GetIdx() != site for a in mol.GetAtoms())
            or any(int(b.GetStereo()) > 1 for b in mol.GetBonds())):
        return None
    roots = [n for n in nitrogen.GetNeighbors() if n.GetIdx() != site]
    text, covered = '', {site, nitrogen.GetIdx()}
    if roots:
        if (roots[0].GetAtomicNum() not in (6, 8) or _carbonyls(mol, ())
                or any(g.site != site for g in _all_groups(mol))):
            return None             # a hydrazine, or another suffix senior to the imine
        row = branch_prefix(mol, Chem, roots[0].GetIdx(), nitrogen.GetIdx())
        if row is None:
            return None
        covered |= row[1]
        text = format_prefixes([('N', row[0])], hierarchical_enclosures=True) + '-'
    if len(covered) != mol.GetNumHeavyAtoms():
        return None
    return _out(mol, text + 'lambda2-methanimine', [site], 'P-21.1.2.1/P-62.3')
