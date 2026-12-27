"""Numerical prefixes before the names of whole rings (Blue Book P-16.3.6 (c)).

'Dioxirane' is one ring with two oxygen atoms; two oxirane rings are cited as
'bis(oxirane)'. The word alone cannot tell which is meant, so the rings of the
molecule decide.
"""
import re

_TIMES = {'di': 'bis', 'tri': 'tris', 'tetra': 'tetrakis', 'penta': 'pentakis', 'hexa': 'hexakis'}
_STEMS = {'ox': 8, 'thi': 16, 'selen': 34, 'tellur': 52, 'az': 7, 'phosph': 15, 'ars': 33, 'stib': 51,
          'bism': 83, 'sil': 14, 'germ': 32, 'stann': 50, 'plumb': 82, 'bor': 5}
# P-22.2.2.1.1: the Hantzsch-Widman endings with their ring sizes.
_ENDINGS = {'iridine': 3, 'irane': 3, 'irene': 3, 'irine': 3, 'etidine': 4, 'etane': 4, 'ete': 4,
            'olidine': 5, 'olane': 5, 'ole': 5, 'inane': 6, 'inine': 6, 'ine': 6, 'epane': 7, 'epine': 7,
            'ocane': 8, 'ocine': 8, 'onane': 9, 'onine': 9, 'ecane': 10, 'ecine': 10}
_WORD = re.compile('(' + '|'.join(_TIMES) + ')((' + '|'.join(_STEMS) + ')(' + '|'.join(_ENDINGS)
                   + ')|(ox|thi|selen|tellur)(ane))(?=$|[ )\\]}])')
RING = re.compile('(?:' + '|'.join(_STEMS) + ')(?:' + '|'.join(_ENDINGS) + ')|(?:ox|thi|selen|tellur)ane')


def multiplied_ring_presentation(mol, name):
    """``name`` with 'bis(oxirane)' for two rings that 'dioxirane' would make one."""
    if not name or not _WORD.search(name):
        return name

    def one(match):
        count = tuple(_TIMES).index(match[1]) + 2
        number, size = (_STEMS[match[3]], _ENDINGS[match[4]]) if match[3] else (_STEMS[match[5]], 6)
        found = [sum(mol.GetAtomWithIdx(i).GetAtomicNum() == number for i in ring)
                 for ring in mol.GetRingInfo().AtomRings() if len(ring) == size]
        if any(k >= count for k in found) or found.count(1) < count:
            return match[0]
        return f'{_TIMES[match[1]]}({match[2]})'
    return _WORD.sub(one, name)
