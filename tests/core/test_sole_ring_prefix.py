"""P-14.3.4.3: one prefix on a ring whose free positions are all alike needs no locant.

The structures were drawn for these tests. The aziridines and the oxetane keep a choice of position.
"""

import pytest


@pytest.mark.parametrize("structures", [
    pytest.param(("C1OC1c1cccc2ccccc12", "C1OC1c1ccc(cc1)-c1ccccc1", "C1O[C@@H]1c1ccc2ccccc2c1",
                  "C1SC1c1ccc2ccccc2c1", "C1OC1C1CCC2CCCCC2C1"), id="one-kind-of-position"),
    pytest.param(("C1NC1c1ccc2ccccc2c1", "C1CN1c1ccc2ccccc2c1", "C1OCC1c1ccc2ccccc2c1",
                  "C1OCOC1c1ccc2ccccc2c1"), id="several-kinds-of-position"),
])
def test_a_sole_prefix_keeps_its_position(naming, assert_graphs, structures):
    assert_graphs(structures, naming.names(structures), raw_only=True)
