# Distributed under the MIT License.
# See LICENSE.txt for details.

import unittest

import numpy as np
import numpy.testing as npt

from spectre.Visualization import BeamOracle as oracle


class TestBeamOracle(unittest.TestCase):
    def test_changes(self):
        states = np.arange(8)
        changes = oracle.masks(states >> 2, (states >> 1) & 1, states & 1)
        npt.assert_equal(np.flatnonzero(changes[0]), [3])
        npt.assert_equal(np.flatnonzero(changes[1]), [2])
        npt.assert_equal(np.flatnonzero(changes[2]), [5])

    def test_interaction(self):
        # A joint improvement of six goes equally to the two necessary
        # factors. The third factor contributes a separate loss of three.
        loss = np.array([0.0, 0.0, 0.0, -6.0, 3.0, 3.0, 3.0, -3.0])
        npt.assert_allclose(oracle.shapley(loss), [3.0, 3.0, -3.0])


if __name__ == "__main__":
    unittest.main()
