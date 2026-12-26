from lcapy import *
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy LTIFilter

    """

    def test_initial_response(self):

        # y' + 2 y = x with y(0) = 3
        fil = LTIFilter(1, (1, 2))
        self.assertEqual(fil.sdomain_initial_response((3,)), 3 / (s + 2),
                         "first order")

        # 2 y'' + 6 y' + 4 y = x with y(0) = 1 and y'(0) = 5
        fil = LTIFilter(1, (2, 6, 4))
        self.assertEqual(fil.sdomain_initial_response((1, 5)),
                         (s + 8) / (s**2 + 3 * s + 2), "second order")

        yi = fil.initial_response((1, 5))(t)
        self.assertEqual(yi, (7 * exp(-t) - 6 * exp(-2 * t)) * u(t),
                         "time domain")
