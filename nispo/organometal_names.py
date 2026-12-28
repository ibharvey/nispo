"""Mononuclear compounds of a metal with single metal-carbon bonds (P-69.2.3).

Every ligand is cited in alphabetical order before the name of the metal, an
organyl ligand by its substituent name and an acid of that ligand as a prefix.
"""
from __future__ import annotations

# Metals whose compounds with this many univalent ligands need no polyhedral symbol.
_LIGANDS = {30: 2, 48: 2, 80: 2, 22: 4, 40: 4, 72: 4}
_ONE_LIGAND = (30, 48, 80)     # also with a single ligand: methylmercury
_COUNT = {2: 'di', 3: 'tri', 4: 'tetra'}
_ANIONIC = {1: 'hydrido', 9: 'fluorido', 17: 'chlorido', 35: 'bromido', 53: 'iodido'}


def organometal_name(mol, Chem):
    """'(4-carboxyphenyl)chloridomercury' and its kind, or ''."""
    metals = [a for a in mol.GetAtoms() if a.GetAtomicNum() in _LIGANDS]
    if not metals:
        return ''
    from .centre_parents import cite
    from .coordination import _METALS
    from .formatting import prefix_alphabetization_key
    from .prefix_presentation import normalize_enclosing_marks
    from .senior_inorganic_esters import _arm

    metal = metals[0]
    if (len(metals) > 1 or metal.GetFormalCharge() or metal.IsInRing() or metal.GetIsotope() or metal.GetTotalNumHs()
            or metal.GetDegree() != _LIGANDS[metal.GetAtomicNum()]
            and not (metal.GetDegree() == 1 and metal.GetAtomicNum() in _ONE_LIGAND) or mol.GetNumHeavyAtoms() > 70
            or mol.GetStereoGroups() or len(Chem.GetMolFrags(mol)) != 1
            or any(b.GetBondType() != Chem.BondType.SINGLE for b in metal.GetBonds())
            or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())):
        return ''
    ligands, organyl = [], False
    for atom in metal.GetNeighbors():
        if atom.GetDegree() == 1 and atom.GetAtomicNum() in _ANIONIC and not atom.GetIsotope() and not atom.GetFormalCharge():
            text = _ANIONIC[atom.GetAtomicNum()]
        elif atom.GetAtomicNum() == 8 and atom.GetTotalNumHs() == 1 and not atom.GetFormalCharge():
            text = 'hydroxido'
        elif atom.GetAtomicNum() == 6 and atom.GetTotalDegree() > 2 and not atom.GetFormalCharge():
            organyl = True
            text = _arm(mol, Chem, atom.GetIdx(), metal.GetIdx())
        else:
            return ''
        if not text:
            return ''
        ligands.append(('', text))
    if not organyl:
        return ''
    # The names of anionic ligands stand without enclosing marks: trichlorido(methyl)titanium.
    out, words = '', [text for _where, text in ligands]
    for text in sorted(set(words), key=prefix_alphabetization_key):
        count = words.count(text)
        if text.endswith('ido'):
            out += _COUNT.get(count, '') + text
        else:
            unit = cite([('', text)] * count, False)
            out += f'({unit})' if out and unit[0] not in '([{' and not unit.startswith(('bis', 'tris', 'tetrakis')) else unit
    return normalize_enclosing_marks(out + _METALS[metal.GetSymbol()])
