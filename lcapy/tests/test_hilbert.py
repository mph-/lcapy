from lcapy import *
from lcapy.expr import TimeDomainExpression
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_hilbert(self):

        self.assertEqual(DiracDelta(t).HT(), 1 / (pi * t), "delta(t)")
        self.assertEqual((1 / t).HT(), -pi * DiracDelta(t), "1 / t")
        self.assertEqual((3 / (2 * t + 1)).HT(),
                         -3 * pi * DiracDelta(2 * t + 1), "3 / (2 * t + 1)")
        self.assertEqual(cos(t).HT(), sin(t), "cos(t)")
        self.assertEqual(sin(t).HT(), -cos(t), "cos(t)")
        self.assertEqual(exp(j * t).HT(), -j * exp(j * t), "exp(j * t)")
        self.assertEqual(exp(-j * t).HT(), j * exp(-j * t), "exp(-j * t)")

    def test_inverse_hilbert(self):

        self.assertEqual((1 / t).IHT(), pi * DiracDelta(t), "-1 / t")
        self.assertEqual(DiracDelta(t).IHT(), -1 / (pi * t), "delta(t)")
        self.assertEqual(cos(t).IHT(), -sin(t), "cos(t)")

        for x in (cos(t), cos(omega), cos(f)):
            self.assertEqual(x.inverse_hilbert(), x.IHT(), "inverse_hilbert")
            self.assertEqual(x.hilbert(), x.HT(), "hilbert")

    def test_hilbert_twice(self):

        for x in (1 / t, 2 / (3 * t - 1), DiracDelta(t - 1), cos(3 * t),
                  sin(t) + 1 / t):
            self.assertEqual(x.HT().HT(), -x, "HT HT %s" % x)
            self.assertEqual(x.HT().IHT(), x, "IHT HT %s" % x)

    def test_hilbert_unevaluated(self):

        x = expr('x(t)')
        X = x.HT()
        self.assertEqual(X.sympy.func.__name__, 'Integral', "x(t)")
        tau = X.sympy.variables[0]
        self.assertEqual(X.sympy.function,
                         x.sympy.subs(t.sympy, tau) / (pi * (t.sympy - tau)),
                         "x(t) integrand")
        self.assertEqual(x.IHT(), -X, "x(t) inverse")
