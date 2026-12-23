"""Test-only reading of centres that OPSIN 2.9 does not recognise: r and s, and
the R and S that ring atoms have only because of each other or of an r or s.

Only the name is an input, never the original molecule. OPSIN reads the name
without its r and s descriptors, and so supplies the constitution, the locants
of the atoms and every other configuration. If it still rejects the name, all
labels of the blocks with an r or s are removed, and at last all labels. All configurations of the centres that are still open are
labelled by RDKit's CIP implementation. A graph is returned only if exactly one
of them carries each removed descriptor on an atom with the written locant, and
no label that the name does not write.

Locants repeat in different components. Where a name has several blocks, the
ring that a block belongs to is found by letting OPSIN read ``(cis)-`` in its
place. Only the position of the two marked atoms is used, not the geometry.

It imports no naming code of the package under test.
"""
from itertools import product
import re

from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

_BLOCK = re.compile(r"\((\d*[a-z]?'*[RSrsEZ](?:,\d*[a-z]?'*[RSrsEZ])*)\)-")
_MULTIPLIER = re.compile(r'(bis|tris|tetrakis)$')
_COPIES = {'bis': 2, 'tris': 3, 'tetrakis': 4}
_OPEN = (Chem.ChiralType.CHI_UNSPECIFIED, Chem.ChiralType.CHI_TETRAHEDRAL_CW,
         Chem.ChiralType.CHI_TETRAHEDRAL_CCW)


def _copies(name, position):
    """How often a complex multiplier repeats the text at ``position``."""
    count, depth = 1, 0
    for index in range(position - 1, -1, -1):
        if name[index] in ')]}':
            depth += 1
        elif name[index] in '([{':
            if depth:
                depth -= 1
            elif multiplier := _MULTIPLIER.search(name[:index]):
                count *= _COPIES[multiplier[1]]
    return count


def _without(name, removed, *, mixed_only=False):
    """The name without some labels, their entries, and one probe name per block.

    An entry is (locant, label, repeated, block number).
    """
    written, texts, end = [], [], 0
    for number, block in enumerate(_BLOCK.finditer(name)):
        kept = []
        pseudo = any(entry[-1] in 'rs' for entry in block[1].split(','))
        for entry in block[1].split(','):
            if entry[-1] in removed and (pseudo or not mixed_only):
                copies = _copies(name, block.start())
                written.extend([(entry[:-1], entry[-1], copies > 1, number)] * copies)
            else:
                kept.append(entry)
        texts += [name[end:block.start()], f"({','.join(kept)})-" if kept else '']
        end = block.end()
    probes = {}
    for number in {entry[3] for entry in written}:
        if not texts[2 * number + 1]:
            probes[number] = ''.join([*texts[:2 * number + 1], '(cis)-',
                                      *texts[2 * number + 2:], name[end:]])
    return ''.join(texts) + name[end:], written, probes


def _located(line):
    mol = Chem.MolFromSmiles(line) if line else None
    if mol is None:
        return None, {}
    return mol, {atom.GetIdx(): atom.GetProp('molFileValue') if atom.HasProp('molFileValue') else ''
                 for atom in mol.GetAtoms()}


def _marked_atoms(line, mol, locants):
    """Atoms of ``mol`` that have a configuration only in the probe ``line``."""
    probe, probe_locants = _located(line)
    if (probe is None or probe_locants != locants
            or [a.GetAtomicNum() for a in probe.GetAtoms()] != [a.GetAtomicNum() for a in mol.GetAtoms()]
            or any(mol.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) is None
                   for b in probe.GetBonds())):
        return None
    return {a.GetIdx() for a in probe.GetAtoms() if a.GetChiralTag() != _OPEN[0]
            and mol.GetAtomWithIdx(a.GetIdx()).GetChiralTag() == _OPEN[0]} or None


def _fits(written, labelled, scopes):
    """One-to-one assignment of written descriptors to labelled atoms."""
    if not written:
        return not labelled
    (locant, label, repeated, block), *rest = written
    for index, (atom, atom_locant, atom_label) in enumerate(labelled):
        if scopes.get(block) and atom not in scopes[block]:
            continue
        if label == atom_label and (not locant or locant == atom_locant
                                    or repeated and locant == atom_locant.rstrip("'")):
            if _fits(rest, labelled[:index] + labelled[index + 1:], scopes):
                return True
    return False


def recover_unread_centres(name, parse_located):
    """The unique graph of a name with such descriptors, or None.

    ``parse_located`` returns OPSIN's extended SMILES (with locants) of a name.
    """
    for removed, mixed_only in (('rs', False), ('RSrs', True), ('RSrs', False)):
        base, written, probes = _without(name, removed, mixed_only=mixed_only)
        if not written:
            continue
        if len(written) > 9:
            return None
        line = parse_located(base)
        if line:
            break
    else:
        return None
    mol, locants = _located(line)
    if mol is None:
        return None
    scopes = {number: _marked_atoms(parse_located(probe), mol, locants)
              for number, probe in probes.items()}
    centres = [item.centeredOn for item in Chem.FindPotentialStereo(mol, cleanIt=False)
               if item.type == Chem.StereoType.Atom_Tetrahedral
               and item.specified == Chem.StereoSpecified.Unspecified]
    if len(centres) > 10:
        return None
    solutions = set()
    for tags in product(_OPEN, repeat=len(centres)):
        tagged = {atom for atom, tag in zip(centres, tags) if tag != _OPEN[0]}
        if len(tagged) != len(written):
            continue
        candidate = Chem.Mol(mol)
        for atom, tag in zip(centres, tags):
            candidate.GetAtomWithIdx(atom).SetChiralTag(tag)
        rdCIPLabeler.AssignCIPLabels(candidate)
        labels = {atom.GetIdx(): atom.GetProp('_CIPCode') for atom in candidate.GetAtoms()
                  if atom.HasProp('_CIPCode')}
        if not tagged <= labels.keys() or any(
                label in 'rs' for atom, label in labels.items() if atom not in tagged):
            continue
        if _fits(written, [(atom, locants[atom], labels[atom]) for atom in sorted(tagged)], scopes):
            solutions.add(Chem.CanonSmiles(Chem.MolToSmiles(candidate)))
    return solutions.pop() if len(solutions) == 1 else None
