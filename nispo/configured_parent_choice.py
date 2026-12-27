"""Choose between parents and numberings that only the configuration tells apart.

Renderers give several finished names for tied parent chains. The spelling
decides between them, but stereodescriptors in the spelling are no criterion:
``(1E)`` sorts before ``(1Z)`` although Z is senior. This module compares the
spelling without descriptors first, and then the configuration of the
original atoms.
"""
from __future__ import annotations

import re

_DESCRIPTORS = re.compile(
    r"\((?:\d*'*[a-z]?'*(?:RS|SR|cis|trans|seqCis|seqTrans|[RSrsEZMPmp]|Ξ)(?:,|(?=\))))+\)-")


_REPEATED = re.compile(r"(?<![\w,'])(\d+)-([(\[{][^ ]+?[)\]}])-(\d+)-\2(?=[-a-z])")


def without_configuration(name):
    """The spelling of ``name`` without its stereodescriptors.

    Two prefixes that differ only in configuration are cited one by one. They
    get the multiplied form here, as in the name of the constitution.
    """
    if ")-" not in name:
        return name
    plain = _DESCRIPTORS.sub("", name)
    return _REPEATED.sub(_multiplied, plain) if plain != name else name


def _multiplied(match):
    first, second = sorted((match[1], match[3]), key=int)
    return f"{first},{second}-bis{match[2]}"


def _citation_key(name):
    """Z before E and R before S in the order of citation (P-45.6).

    ``trans`` and ``cis`` stand for the r and s atoms of a ring prefix until
    the finished name gets those labels.
    """
    ranks = {"Z": 0, "seqCis": 0, "E": 1, "seqTrans": 1,
             "R": 0, "M": 0, "r": 1, "m": 1, "trans": 1, "S": 2, "P": 2, "s": 3, "p": 3, "cis": 3}
    return tuple(ranks.get(label, 4) for group in _DESCRIPTORS.findall(name)
                 for label in re.findall(r"cis|trans|seqCis|seqTrans|[RSrsEZMPmpΞ]", group)), name


def configuration_twin_key(name):
    """The name with its R/S labels masked, and the rank of the labels."""
    group = _DESCRIPTORS.match(name)
    if group is None:
        return None
    labels = re.findall(r"[RSrs](?=[,)])", group[0])
    if not labels:
        return None
    masked = re.sub(r"[RSrs](?=[,)])", "*", group[0]) + name[group.end():]
    return masked, tuple("RrSs".index(label) for label in labels)


def numbering_key(mol, mapping):
    """P-14.4(j): low locants for all centres, then Z, R and r low."""
    from .parent_annotations import stereo_numbering

    key = stereo_numbering(mol, mapping)
    return (1,) if key is None else (0, *key)


def _seniority_key(mol, mapping):
    """P-44.4.1.12: more Z bonds, then like pairs, then more R centres."""
    from rdkit import Chem

    from .stereochemistry import _indexed_bond_stereochemistry, assigned_atom_stereochemistry

    bonds = [d for a, b, d in _indexed_bond_stereochemistry(mol, Chem)
             if a in mapping and b in mapping]
    centres = [d for i, d in assigned_atom_stereochemistry(
        mol, Chem, atom_order="idx", include_pseudo=True) if i in mapping]
    unlike = len(centres) == 2 and set(centres) == {"R", "S"}
    return (-bonds.count("Z"), unlike, -centres.count("R"), -centres.count("r"))


def by_prefixes(rows, facts):
    """Rows tied except for unlike sets of stereodescriptors: apply P-45.2.

    The number and the locants of the prefixes decide before configurations of
    different kinds, which have no common order, come into question.
    """
    from .parent_selection import compare_parents

    values = [facts(row) for row in rows]
    if len(rows) < 2 or any(value is None or value.prefix_count is None for value in values):
        return rows
    first = values[0]
    for value in values[1:]:
        comparison = compare_parents(first, value)
        if comparison.preference != 0 and (comparison.preference or comparison.rule != 'P-44.4.1.12'):
            return rows
    keys = [(-value.prefix_count, value.prefix_locants, value.prefix_citation_locants) for value in values]
    if any(None in key for key in keys):
        return rows
    return [row for row, key in zip(rows, keys) if key == min(keys)]


def preferred_configured(mol, rows, name, mapping):
    """The preferred row among chemically tied parent candidates.

    ``name`` and ``mapping`` read the finished name and the ``(atom, locant)``
    pairs of the parent from a row.
    """
    rows = list(rows)
    if len(rows) == 1:
        return rows[0]
    spelling = min(without_configuration(name(row)) for row in rows)
    tied = [row for row in rows if without_configuration(name(row)) == spelling]
    if len(tied) == 1:
        return tied[0]
    numbered = {}
    for row in tied:
        locants = dict(mapping(row))
        key = (numbering_key(mol, locants), _citation_key(name(row)))
        atoms = frozenset(locants)
        if atoms not in numbered or key < numbered[atoms][0]:
            numbered[atoms] = (key, row, locants)
    if len(numbered) == 1:
        return next(iter(numbered.values()))[1]
    return min(numbered.values(), key=lambda entry: (
        _seniority_key(mol, entry[2]), entry[0]))[1]
