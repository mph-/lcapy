from lcapy import *
from lcapy.polyphase import *
from lcapy.discretetime import *
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_polyphase(self):

        A = symbol('A')
        alpha = polyphase_alpha(3)

        V = PhaseVoltageVector((A, A * alpha, A * alpha**2))

    def test_polyphase_matrices(self):

        # The docstrings say that these are equivalent.
        for N in (2, 3, 4):
            self.assertEqual(polyphase_decompose_matrix(N, expand=True),
                             IDFTmatrix(N), "decompose N=%d" % N)
            self.assertEqual(polyphase_compose_matrix(N, expand=True),
                             DFTmatrix(N), "compose N=%d" % N)

    def test_polyphase_sequence(self):

        def components(a, b, c):
            """Return zero, positive, and negative sequence components."""
            V = PhaseVoltageVector((a, b, c)).sequence()
            return [complex(expr(v).subs('alpha', polyphase_alpha(3)).cval)
                    for v in V]

        # Phase b lags phase a by 120 degrees.
        lag = exp(-j * 2 * pi / 3)

        for sequence, expected in (((1, 1, 1), (1, 0, 0)),
                                   ((1, lag, lag**2), (0, 1, 0)),
                                   ((1, lag**2, lag), (0, 0, 1))):
            for value, value2 in zip(components(*sequence), expected):
                self.assertAlmostEqual(value, value2)
