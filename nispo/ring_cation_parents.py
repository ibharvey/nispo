"""A ring that holds the only cationic centre of an ion, as the parent of large substituents (P-41, P-73.3, P-73.7).

Cations rank before esters, acids and every other neutral class, so glycosyl
and acyl groups on a benzopyranylium or pyridinium ring are prefixes.
"""
from __future__ import annotations

import re

_ION = re.compile(r'(?<!flavyl)ium$')


def cationic_ring_name(mol, Chem, name):
    """The name on the cationic ring when ``name`` is empty, or hangs that ring on a junior parent, or ''."""
    from .acid_class_seniority import _nitro_charges
    from .anion_parent_repairs import exchanged_name
    from .branch_rules import collect_subtree
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_components
    from .senior_inorganic_esters import _arm

    if name and ('ium' not in name or _ION.search(name)):
        return ''
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge()]
    if not charged or not any(a.GetFormalCharge() == 1 and a.IsInRing() for a in charged):
        return ''
    nitro = _nitro_charges(mol)
    centres = [a for a in charged if a.GetIdx() not in nitro]
    if (len(centres) != 1 or not centres[0].IsInRing() or centres[0].GetAtomicNum() not in (7, 8, 15, 16, 34)
            or mol.GetNumHeavyAtoms() > 160 or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() or a.GetAtomicNum() > 53 for a in mol.GetAtoms())):
        return ''
    ring = next(atoms for atoms, _blocks in ring_components(mol) if centres[0].GetIdx() in atoms)
    arms = {}
    for host in ring:
        for bond in mol.GetAtomWithIdx(host).GetBonds():
            root = bond.GetOtherAtomIdx(host)
            if root not in ring and bond.GetBondTypeAsDouble() == 1:
                arms[host, root] = len(collect_subtree(mol, root, host))
    # Small groups keep the ordinary route; a large one is written alone, whatever its class.
    large = sorted((cut for cut, size in arms.items() if size > 3), key=lambda cut: -arms[cut])
    rows = [(host, root, _arm(mol, Chem, root, host)) for host, root in large if mol.GetAtomWithIdx(host).GetAtomicNum() == 6]
    if not rows or not all(text for *_bond, text in rows):
        return ''
    new = normalize_enclosing_marks(exchanged_name(mol, Chem, rows))
    return new if new != name and _ION.search(new) else ''
