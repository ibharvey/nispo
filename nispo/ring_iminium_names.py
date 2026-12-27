"""Cations with =N(+) on a ring: the suffix 'iminium' (Blue Book P-73.1.2.1, Table 7.4)."""
from __future__ import annotations

import re

_NAMED = re.compile(r'(?:iminium|-ium|uronium|guanidinium)$')


def ring_iminium_name(mol, Chem, name):
    """N,N-dimethyl-1,3-thiazolidin-2-iminium when ``name`` cites the cation as a prefix or an azanium, or ''."""
    from .branch_rules import collect_subtree
    from .formatting import format_prefixes
    from .functional_inventory import CharacteristicGroup
    from .modified_acid_names import split_prefixes
    from .prefix_presentation import normalize_enclosing_marks
    from .ring_parents import ring_components, ring_parent_name
    from .senior_class_repairs import _HEAD, _same_labels
    from .senior_inorganic_esters import _arm

    if name and ('ium' not in name or _NAMED.search(name)):
        return ''
    charged = [a for a in mol.GetAtoms() if a.GetFormalCharge() and not any(
        n.GetFormalCharge() * a.GetFormalCharge() < 0 for n in a.GetNeighbors())]
    if len(charged) != 1 or charged[0].GetFormalCharge() != 1 or charged[0].GetAtomicNum() != 7:
        return ''
    centre = charged[0]
    hosts = [b.GetOtherAtom(centre) for b in centre.GetBonds() if b.GetBondTypeAsDouble() == 2]
    if (centre.IsInRing() or len(hosts) != 1 or not hosts[0].IsInRing() or hosts[0].GetAtomicNum() != 6
            or any(n.GetAtomicNum() != 6 for n in centre.GetNeighbors()) or mol.GetStereoGroups()
            or len(Chem.GetMolFrags(mol)) != 1 or not any(hosts[0].GetIdx() in atoms for atoms, _ in ring_components(mol))
            or any(a.GetNumRadicalElectrons() or a.GetIsotope() for a in mol.GetAtoms())):
        return ''
    copy = Chem.RWMol(mol)
    removed, arms = set(), []
    for atom in centre.GetNeighbors():
        if atom.GetIdx() != hosts[0].GetIdx():
            text = _arm(mol, Chem, atom.GetIdx(), centre.GetIdx())
            branch = collect_subtree(mol, atom.GetIdx(), centre.GetIdx())
            if not text or centre.GetIdx() in branch:
                return ''
            arms.append(text)
            removed |= set(branch)
    for atom in copy.GetAtoms():
        atom.SetIntProp('_source', atom.GetIdx())
    source = Chem.Mol(copy)
    # The oxo group is the same suffix position: =O and =N(+) hold the ring in one form.
    end = copy.GetAtomWithIdx(centre.GetIdx())
    end.SetAtomicNum(8)
    end.SetFormalCharge(0)
    end.SetNumExplicitHs(0)
    end.SetNoImplicit(True)
    for i in sorted(removed, reverse=True):
        copy.RemoveAtom(i)
    ketone = copy.GetMol()
    if Chem.SanitizeMol(ketone, catchErrors=True) or not _same_labels(source, ketone, Chem, set()):
        return ''
    place = {a.GetIntProp('_source'): a.GetIdx() for a in ketone.GetAtoms()}
    group = CharacteristicGroup('ketone', place[hosts[0].GetIdx()], (place[centre.GetIdx()],))
    text = ring_parent_name(ketone, Chem, None, last_resort=True, onium_groups=(group,))
    head = _HEAD.match(text)
    split = split_prefixes(text[head.end() if head else 0:])
    if not text.endswith('one') or split is None:
        return ''
    rows = split[0] + [('N', arm) for arm in arms]
    parent = split[1][:-3] + 'iminium'
    if not rows:
        return text[:-3] + 'iminium'
    cited = format_prefixes(rows, hierarchical_enclosures=True).replace('(benzylidene)', 'benzylidene')     # P-29.6.2
    return normalize_enclosing_marks((head[0] if head else '') + cited
                                     + ('-' if parent[0].isdigit() else '') + parent)
