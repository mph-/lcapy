from lcapy import *
import unittest


class LcapyTester(unittest.TestCase):
    """Unit tests for lcapy"""

    def assertEqual2(self, ans1, ans2, comment):

        try:
            self.assertEqual(ans1, ans2, comment)
        except AssertionError as e:
            pprint(ans1)
            pprint(ans2)
            raise AssertionError(e)

    def test_approximate_exp(self):

        H = exp(-s)
        Ha = H.approximate_exp(ndegree=1, ddegree=1)
        Hb = H.approximate_exp(ndegree=1, ddegree=2)

        self.assertEqual2(Ha, (2 - s) / (2 + s),
                          'approximate exp Pade order 1,1')
        self.assertEqual2(Hb, (6 - 2 * s) / (6 + 4 * s + s**2),
                          'approximate exp Pade order 1,2')

    def test_approximate_exp_improper(self):

        self.assertEqual2(exp(-s).approximate_exp(ndegree=2, ddegree=1),
                          (s**2 - 4 * s + 6) / (2 * s + 6),
                          'approximate exp Pade order 2,1')

    def test_approximate_fractional_power(self):

        for degree in (1, 2):
            H = s**expr('1/2')
            Ha = H.approximate_fractional_power(degree, degree)
            Hb = H.approximate_pade(degree, degree, var0=1)

            self.assertEqual(Ha.subs(1), 1)
            self.assertEqual((Ha - Hb).simplify(), 0,
                             'approximate s**0.5 Pade degree %d' % degree)

    def test_approximate_cosh(self):

        self.assertEqual2(cosh(s).approximate_hyperbolic_trig(ndegree=1,
                                                              ddegree=1),
                          (2 - s) / (s + 2) + (s + 2) / (2 - s),
                          'approximate cosh')

    def test_approximate_sinh(self):

        self.assertEqual2(sinh(s).approximate_hyperbolic_trig(ndegree=1,
                                                              ddegree=1),
                          -(2 - s) / (s + 2) + (s + 2) / (2 - s),
                          'approximate sinh')
