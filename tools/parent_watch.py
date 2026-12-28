"""Compare the parent of finished names with the parent that ``nispo.parent_decision`` asks for.

    python tools/parent_watch.py names.tsv --classpath 'DIR/*' [--out rows.json]
    python tools/parent_watch.py --self-check

``names.tsv`` holds one ``id<TAB>name`` per line. OPSIN 2.10 reads each name and tells which atoms belong to its
parent; the decision is taken on the structure that OPSIN read. A difference is a question to be settled with the
Blue Book, not a fault of the name: either side can be wrong. Names that OPSIN cannot read are only counted.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
READER = ROOT/'tools'/'opsin_parent_reader'/'ParentReader.java'


def read_names(names, classpath, jobs=4):
    """[(atoms, bonds, parents) or None] as OPSIN reads the names."""
    classpath = ':'.join(str(p) for part in classpath.split(':') for p in
                         (sorted(Path(part[:-1]).glob('*.jar')) if part.endswith('*') else [part]))
    env = {k: v for k, v in os.environ.items() if k not in ('JAVA_TOOL_OPTIONS', '_JAVA_OPTIONS')}
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run(['javac', '-proc:none', '-cp', classpath, '-d', folder, str(READER)], check=True, env=env)

        def run(part):
            lines = subprocess.run(['java', '-cp', classpath+':'+folder, 'uk.ac.cam.ch.wwmm.opsin.ParentReader'],
                                   input='\n'.join(part)+'\n', capture_output=True, text=True, env=env).stdout.split('\n')
            return (lines+['']*len(part))[:len(part)]
        size = max(1, -(-len(names)//jobs))
        with ThreadPoolExecutor(jobs) as pool:
            return [line for lines in pool.map(run, [names[i:i+size] for i in range(0, len(names), size)]) for line in lines]


def molecule(line):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog('rdApp.*')
    atoms, bonds, parents = line.split('\t')
    mol = Chem.RWMol()
    for text in atoms.split(','):
        element, charge = text.split(':')
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        mol.AddAtom(atom)
    for text in filter(None, bonds.split(',')):
        a, b, order = map(int, text.split('-'))
        mol.AddBond(a, b, Chem.BondType.values[order])
    Chem.SanitizeMol(mol)
    return mol.GetMol(), [frozenset(map(int, p.split())) for p in parents.split(';') if p]


def verdict(line):
    """(verdict, class, kind of the decided parent, reason, SMILES of decided and named parents)."""
    from rdkit import Chem
    from nispo.parent_decision import decide_parent, senior_groups
    if not line:
        return ('unread', '', '', '', '', '')
    try:
        mol, named = molecule(line)
        decision = decide_parent(mol, Chem)
    except Exception as error:
        return ('error', '', '', repr(error)[:90], '', '')
    if decision.status == 'out-of-scope' or not named:
        return ('out-of-scope', decision.class_name, '', decision.reason or 'no parent in the name', '', '')

    def text(atoms):
        return Chem.MolFragmentToSmiles(mol, sorted(atoms), isomericSmiles=False) if atoms else ''
    parents = decision.parents
    row = (decision.class_name, '/'.join(sorted({p.kind for p in parents})), '',
           ' | '.join(sorted({text(p.atoms) for p in parents})[:4]), ' | '.join(sorted({text(n) for n in named})[:4]))
    if any(p.atoms <= n for p in parents for n in named):
        exact = any(p.atoms == n for p in parents for n in named)
        return ('agree' if exact else 'agree, larger parent', *row)
    if held := parents[0].groups:
        # How many groups of the senior class does one parent of the name cite?
        most = max(sum(x.atoms <= n for x in senior_groups(mol, Chem)) for n in named)
        if not most:
            return ('class', *row)
        if most < len(held):
            return ('number of groups', *row)
    return ('parent', *row)


# (structure, class, atoms of the parent as SMILES), each for one rule.
CASES = [
    # P-41: the senior class decides, whatever the size of the rest.
    ("OCCCCCCCCC(=O)CC(=O)O", "acid", "CCCCCCCCCCC(=O)O"),
    ("CC(=O)Oc1ccc(C(N)=O)cc1", "ester", "CC(=O)O"),
    ("NC(=O)CCCc1ccccc1O", "amide", "CCCC(N)=O"),
    # P-44.1.1: the number of principal groups goes before rings.
    ("OCC(O)CC1CCC(O)CC1", "hydroxy compound", "CC(O)CO"),
    # P-44.1.2.2: a ring goes before a chain with as many of them.
    ("COC(=O)CCCCc1ccc(C(=O)OC)cc1", "ester", "O=C(O)c1ccccc1"),
    # P-44.2.1: nitrogen heterocycles first.
    ("c1ccc(-c2ccc3ccccc3c2)nc1", "hydride", "c1ccncc1"),
    # P-28: the assembly of identical rings.
    ("Cc1ccc(-c2ccccc2)cc1", "hydride", "c1ccc(-c2ccccc2)cc1"),
    # Carbonic and phosphoric acids are parents of their own.
    ("CCOC(=O)NCCO", "ester", "NC(=O)O"),
    ("COP(=O)(OC)OCC=O", "ester", "O=P(O)(O)O"),
    # A carboxy group on a ring nitrogen atom is a suffix of that ring; one on hydrazine or diazene of that hydride.
    ("COC(=O)C1CCCN1C(=O)OC", "ester", "O=C(O)C1CCCN1C(=O)O"),
    ("CN(C)C(=O)N=NC(=O)N(C)C", "amide", "NC(=O)N=NC(N)=O"),
    ("NC(=O)NNc1ccccc1", "amide", "NNC(N)=O"),
    ("CN(N=O)C(N)=O", "amide", "NC(N)=O"),
    # P-51.4.1.1: four heterounits make an 'a' chain, three do not.
    ("CCCOCCOCCOCCOCCC(=O)O", "acid", "CCCOCCOCCOCCOCCC(=O)O"),
    ("CCCOCCOCCOCCC(=O)O", "acid", "CCC(=O)O"),
    # P-52.2.5.1: seven nodes with four rings make a phane.
    ("c1ccccc1Cc1ccc(Cc2ccc(Cc3ccccc3)cc2)cc1", "hydride", "c1ccc(Cc2ccc(Cc3ccc(Cc4ccccc4)cc3)cc2)cc1"),
]


def self_check():
    from rdkit import Chem
    from nispo.parent_decision import decide_parent
    wrong = 0
    for smiles, name, parent in CASES:
        mol = Chem.MolFromSmiles(smiles)
        decision = decide_parent(mol, Chem)
        found = {Chem.MolFragmentToSmiles(mol, sorted(p.atoms), isomericSmiles=False) for p in decision.parents}
        if decision.class_name != name or found != {parent}:
            wrong += 1
            print('WRONG', smiles, decision.class_name, found, decision.reason)
    print(f'{len(CASES)-wrong} of {len(CASES)} decisions as expected')
    return wrong


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('names', nargs='?')
    parser.add_argument('--classpath', help='jars of OPSIN 2.10')
    parser.add_argument('--self-check', action='store_true', help='try the decision on structures with a known parent')
    parser.add_argument('--out')
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    if args.self_check:
        raise SystemExit(bool(self_check()))
    if not (args.names and args.classpath):
        parser.error('names and --classpath are needed')
    rows = [line.rstrip('\n').split('\t') for line in open(args.names, encoding='utf-8') if '\t' in line]
    lines = read_names([r[1] for r in rows], args.classpath, args.jobs)
    with ProcessPoolExecutor(args.jobs) as pool:
        verdicts = list(pool.map(verdict, lines, chunksize=32))
    for name, count in Counter(v[0] for v in verdicts).most_common():
        print(f'{count:7}  {name}')
    if args.out:
        Path(args.out).write_text(json.dumps([[*r, *v] for r, v in zip(rows, verdicts)], ensure_ascii=False), encoding='utf-8')


if __name__ == '__main__':
    main()
