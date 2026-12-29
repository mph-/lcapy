from lcapy import *
import cmath
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_DLTIFilter(self):

        fil = DLTIFilter([1] * 2, [1])

        self.assertEqual(fil.impulse_response(), UnitImpulse(
            n) + UnitImpulse(n - 1), "impulse_response")
        self.assertEqual(fil.transfer_function(),
                         (z + 1) / z, "transfer_function")
        self.assertEqual(fil.difference_equation(), DifferenceEquation(
            expr('y(n)'), expr('x(n) + x(n - 1)')), "difference_equation")

    def test_moving_average_frequency_response(self):

        fil = DLTIFilter([0.25] * 4, [1])

        # Sum of b[m] * exp(-j * 2 * pi * f * m * dt) for f * dt = 0.1
        expected = sum(0.25 * cmath.exp(-0.2j * cmath.pi * m)
                       for m in range(4))
        H = fil.frequency_response().subs(f, 1).subs(dt, 0.1)
        self.assertAlmostEqual(complex(H.evaluate()), expected)

    def test_from_ZPK_preserves_delay(self):
        pole = expr(1) / 2
        fil = DLTIFilter.from_ZPK([], [pole])
        self.assertEqual(fil.transfer_function(), 1 / (z - pole))
        self.assertEqual(fil.impulse_response().evaluate([0, 1, 2]).tolist(),
                         [0, 1, 0.5])

    def test_from_ZPK_preserves_advance(self):
        pole = expr(1) / 2
        fil = DLTIFilter.from_ZPK([0, 0], [pole], K=2)
        self.assertEqual(fil.transfer_function(), 2 * z**2 / (z - pole))
