"""Test-only reading of a double bond ending that follows the brackets of a spiro name.

P-31.1.5.2.1 cites 'ene' after the last bracket. OPSIN reads it, and the
heteroatoms of a von Baeyer component, only inside the brackets. The words are
moved there and lose the primes of that component; no locant is changed. OPSIN
then supplies the whole graph, so a wrong name still gives a wrong graph. Only
the name is an input. It imports no naming code of the package under test.
"""
import re

_ENDING = re.compile(
    r"(?P<hetero>(?:\d+'(?:lambda\d|λ\d)?(?:,\d+'(?:lambda\d|λ\d)?)*-(?:di|tri|tetra)?(?:oxa|thia|aza)-?)*)"
    r"spiro\[(?P<first>[^\s']*?-\d+,\d+'-)(?P<second>[a-z]*cyclo\[[^\]]*\][a-z]+)ane\]"
    r"-(?P<places>\d+'(?:,\d+')*)-(?P<ending>(?:di|tri|tetra)?en)e?(?=$|-)")


def spiro_unsaturation_inside(name):
    """The name with the ending and the heteroatoms inside the brackets, or ''."""
    name = name.replace('′', "'")
    match = _ENDING.search(name)
    if match is None:
        return ''
    hetero, places = match['hetero'].replace("'", ''), match['places'].replace("'", '')
    joint = '-' if match['ending'] == 'en' else 'a-'
    return (f"{name[:match.start()]}spiro[{match['first']}{hetero}{match['second']}"
            f"{joint}{places}-{match['ending']}e]{name[match.end():]}")
