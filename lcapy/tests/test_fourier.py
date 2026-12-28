from lcapy import *
from lcapy.fexpr import FourierDomainExpression
from lcapy.expr import TimeDomainExpression
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_fourier(self):

        self.assertEqual(DiracDelta(t).FT(), 1, "DiracDelta(t)")
        self.assertEqual(TimeDomainExpression('x(t)').FT(),
                         FourierDomainExpression('X(f)'), "x(t)")
        self.assertEqual(TimeDomainExpression('5 * x(t)').FT(),
                         FourierDomainExpression('5 * X(f)'), "5 * x(t)")

    def test_inverse_fourier(self):

        self.assertEqual((f * 0 + 1).IFT(), DiracDelta(t), "1")
        self.assertEqual((f * 0 + 10).IFT(), 10 * DiracDelta(t), "0")
        self.assertEqual(f.IFT(), DiracDelta(t, 1) / (j * 2 * pi) , "f")
        self.assertEqual(FourierDomainExpression('V(f)').IFT(),
                         TimeDomainExpression('v(t)'), "V(f)")
        self.assertEqual(FourierDomainExpression('10 * V(f)').IFT(),
                         TimeDomainExpression('10 * v(t)'), "V(f)")
        self.assertEqual(TimeDomainExpression('v(t)').FT().IFT(),
                         TimeDomainExpression('v(t)'), "v(t)")
        self.assertEqual(TimeDomainExpression('v(t/2)').FT().IFT(),
                         TimeDomainExpression('v(t/2)'), "v(t/2)")

    def test_fourier_constant_term(self):
        """Test transforms of a sum with a constant term"""

        x = expr('3 + 2 * cos(2 * pi * 5 * t)')
        X = x.FT()
        self.assertEqual(X, 3 * DiracDelta(f) + DiracDelta(f - 5) +
                         DiracDelta(f + 5), "FT")
        self.assertEqual(X.IFT(), x, "IFT(FT)")

        self.assertEqual(expr('a + x(t)').FT(), expr('a * DiracDelta(f) + X(f)'),
                         "a + x(t)")
        self.assertEqual(expr('1 / 3 + exp(-j * 2 * pi * f)').IFT(),
                         DiracDelta(t) / 3 + DiracDelta(t - 1), "IFT")

    def test_fourier2(self):

        # 1
        self.assertEqual((t * 0 + 1).FT(), DiracDelta(f))
        self.assertEqual((t * 0 + 1).FT().IFT(), 1)

        # t
        self.assertEqual(t.FT(), j * DiracDelta(f, 1) / (2 * pi))
        self.assertEqual(t.FT().IFT(), t)

        # t**2
        self.assertEqual((t**2).FT(), -DiracDelta(f, 2) / (2 * pi)**2)
        self.assertEqual((t**2).FT().IFT(), t**2)

        # 2 * cos(2 * pi * t)
        self.assertEqual(2 * cos(2 * pi * t).FT(),
                         DiracDelta(f - 1) + DiracDelta(f + 1))

        # 2 * sin(2 * pi * t)
        self.assertEqual(2 * sin(2 * pi * t).FT(),
                         -j * DiracDelta(f - 1) + j * DiracDelta(f + 1))

        # exp(j * 2 * pi * t)
        self.assertEqual(exp(j * 2 * pi * t).FT(), DiracDelta(f - 1))
        self.assertEqual(exp(j * 2 * pi * t).FT().IFT(),
                         exp(j * 2 * pi * t))

        # exp(-j * 2 * pi * t)
        self.assertEqual(exp(-j * 2 * pi * t).FT(), DiracDelta(f + 1))
        self.assertEqual(exp(-j * 2 * pi * t).FT().IFT(),
                         exp(-j * 2 * pi * t))

        # u(t)
        self.assertEqual(u(t).FT(), DiracDelta(f) / 2 + 1 / (j * 2 * pi * f))
        # TODO teach SymPy that sign(t) + 1 = 2 * u(t)
        # self.assertEqual(u(t).FT().IFT(), u(t))

        # t * u(t)
        self.assertEqual((t * u(t)).FT(), -1 / (2 * pi * f) **
                         2 + j * DiracDelta(f, 1) / (4 * pi))
        # TODO teach SymPy that sign(t) + 1 = 2 * u(t)
        # self.assertEqual((t * u(t)).FT().IFT(), t * u(t))

        # sign(t)
        self.assertEqual(sign(t).FT(), 1 / (j * pi * f))
        self.assertEqual(sign(t).FT().IFT(), sign(t))

        # t * sign(t)
        self.assertEqual((t * sign(t)).FT(), -1 / (2 * pi**2 * f**2))
        self.assertEqual((t * sign(t)).FT().IFT(), t * sign(t))

        # 2 * cos(2 * pi * t + 3)
        self.assertEqual(2 * cos(2 * pi * t + 3).FT(),
                         DiracDelta(f - 1) * exp(3 * j) +
                         DiracDelta(f + 1) * exp(-3 * j))

        self.assertEqual(2 * rect(t).FT(), 2 * sinc(f))
        self.assertEqual(rect(t / 2).FT(), 2 * sinc(2 * f))

        self.assertEqual(2 * sinc(t).FT(), 2 * rect(f))
        self.assertEqual(sinc(2 * t).FT(), rect(f / 2) / 2)
        self.assertEqual(expr('sinc(2 * t)').FT(), rect(f / 2) / 2)
        self.assertEqual(Circuit('''\nV1 1 0 {sinc(t)}''').V1.V(f), rect(f))

        self.assertEqual((rect(t) * cos(2 * pi * t)).FT(),
                         sinc(f - 1) / 2 + sinc(f + 1) / 2)

        self.assertEqual(tri(t).FT(), sinc(f)**2)

        self.assertEqual(trap(t, 1).FT(), sinc(f)**2)
        self.assertEqual(trap(t, 0).FT(), sinc(f))
        self.assertEqual(trap(t, 0.5).FT(), sinc(0.5 * f) * sinc(f))
        # The value at f = 0 is the area.
        self.assertEqual(trap(t, 0.5).FT().subs(f, 0), 1)

        # Time shift
        # rect(t - 2)
        self.assertEqual(rect(t - 2).FT(), sinc(f) * exp(-j * 4 * pi * f))
        self.assertEqual(rect(t - 2).FT().IFT(), rect(t - 2))

        # Frequency shift
        # rect(t) * exp(j * 4 * pi * t)
        self.assertEqual((rect(t) * exp(j * 4 * pi * t)).FT(), sinc(f - 2))
        self.assertEqual((rect(t) * exp(j * 4 * pi * t)).FT().IFT(),
                         (rect(t) * exp(j * 4 * pi * t)))

    def test_fourier_convolution(self):

        a = expr('Integral(3 * x(t - tau) * y(tau), (tau, -oo, oo))')
        A = a(f)
        self.assertEqual(A, expr('3 * X(f) * Y(f)'), "3 * X * Y")
        # self.assertEqual(A(t), a, "a(f)(t)")

        a = expr('Integral(3 * x(tau) * y(t - tau), (tau, -oo, oo))')
        A = a(f)
        self.assertEqual(A, expr('3 * X(f) * Y(f)'), "3 * X * Y")
        # self.assertEqual(A(t), a, "a(f)(t)")

    def test_fourier_derivative(self):

        x = expr('x(t)')
        xd = x.diff(t)
        xdd = xd.diff(t)
        self.assertEqual(xd(f), expr('X(f)') * j * 2 * pi * f,
                         "Derivative(x(t), t)")
        self.assertEqual(xdd(f), expr('X(f)') * (j * 2 * pi * f)**2,
                         "Derivative(Derivative(x(t), t), t)")

        self.assertEqual((x * t)(f), expr('X(f)').diff(f) * j / (2 * pi),
                         'x(t) * t')
        self.assertEqual((x * t)(f)(t), x * t, 'x(t) * t')

    def test_inverse_fourier_derivative(self):

        X = expr('X(f)')
        Xd = X.diff(f)
        Xdd = Xd.diff(f)
        self.assertEqual(Xd(t), expr('x(t)') * (-j * 2 * pi * t),
                         "Derivative(X(f), f)")
        self.assertEqual(Xdd(t), expr('x(t)') * (-j * 2 * pi * t)**2,
                         "Derivative(Derivative(X(f), f), f)")

        self.assertEqual((X * f)(t), expr('x(t)').diff(t) * -j / (2 * pi),
                         'X(f) * f')
        self.assertEqual((X * f)(t)(f), X * f, 'X(f) * f')

    def test_fourier_conjugate(self):

        x = expr('x(t)')
        self.assertEqual(conjugate(x)(f), conjugate(expr('X(-f)')),
                         "conjugate(x(t))")

    def test_inverse_fourier_conjugate(self):

        X = expr('X(f)')
        self.assertEqual(conjugate(X)(t), conjugate(expr('x(-t)')),
                         "conjugate(X(f))")

    def test_inverse_fourier_pole_side(self):

        # The sign of the pole gives the side where the signal is non-zero.
        self.assertEqual((1 / (1 + j * 2 * pi * f))(t), exp(-t) * u(t))
        self.assertEqual((1 / (1 - j * 2 * pi * f))(t), exp(t) * u(-t))
        self.assertEqual((1 / (-1 + j * 2 * pi * f))(t), -exp(t) * u(-t))
        self.assertEqual((1 / (-1 - j * 2 * pi * f))(t), -exp(-t) * u(t))

        for X in (1 / (1 - j * 2 * pi * f), 1 / (f + 2 * j), 1 / (f - 2 * j)):
            self.assertEqual(X(t)(f), X, 'Round trip')

    def test_inverse_fourier_delay(self):
        """Check inverse Fourier transforms of delays times rational functions"""

        self.assertEqual(expr('exp(-j * 2 * pi * f) / (1 + j * 2 * pi * f)')(t),
                         expr('exp(-(t - 1)) * u(t - 1)'))
        self.assertEqual(expr('exp(-j * 2 * pi * f) / (1 + j * 2 * pi * f)**2')(t),
                         expr('(t - 1) * exp(-(t - 1)) * u(t - 1)'))
        self.assertEqual(expr('exp(1 - j * 2 * pi * f) / (1 - j * 2 * pi * f)')(t),
                         expr('exp(t) * u(1 - t)'))

    def test_fourier_rational_function(self):

        # Poles on both sides of the real axis.
        X = expr('1 / (t**2 + 1)')(f)
        self.assertEqual(X, pi * exp(2 * pi * f) * u(-f) +
                         pi * exp(-2 * pi * f) * u(f), "1 / (t**2 + 1)")
        self.assertEqual(X.subs(f, -1), pi * exp(-2 * pi),
                         "1 / (t**2 + 1) at f = -1")
        self.assertEqual(X(t), expr('1 / (t**2 + 1)'), "Round trip")

        # Pole on the real axis.
        self.assertEqual(expr('1 / (t - 1)')(f),
                         -j * pi * sign(f) * exp(-j * 2 * pi * f),
                         "1 / (t - 1)")

        # Repeated pole.
        self.assertEqual((1 / (1 + j * 2 * pi * f)**2)(t),
                         t * exp(-t) * u(t), "1 / (1 + j * 2 * pi * f)**2")

    def test_fourier_power(self):

        step = 1 / (j * 2 * pi * f)
        delay = exp(-j * 2 * pi * f)

        # t**n * x(t) where x(t) has a shift or a scale.
        self.assertEqual((t * u(t - 1)).FT(), j * DiracDelta(f, 1) / (4 * pi) +
                         (step**2 + step) * delay, "t * u(t - 1)")
        self.assertEqual((t * u(-t)).FT(), j * DiracDelta(f, 1) / (4 * pi) -
                         step**2, "t * u(-t)")
        self.assertEqual((t * sign(t - 1)).FT(), 2 * (step**2 + step) * delay,
                         "t * sign(t - 1)")
        self.assertEqual((t**2 * u(t)).FT(), -DiracDelta(f, 2) / (8 * pi**2) +
                         2 * step**3, "t**2 * u(t)")
        self.assertEqual((t**3).FT(), -j * DiracDelta(f, 3) / (8 * pi**3),
                         "t**3")
        self.assertEqual((t * exp(-t) * u(t)).FT(),
                         1 / (1 + j * 2 * pi * f)**2, "t * exp(-t) * u(t)")
        self.assertEqual((f * u(f)).IFT(), -j * DiracDelta(t, 1) / (4 * pi) -
                         1 / (2 * pi * t)**2, "f * u(f)")

        # rampstep(t) uses t * u(t - 1).
        self.assertEqual(expr('rampstep(t)').FT(), DiracDelta(f) / 2 +
                         step**2 * (1 - delay), "rampstep(t)")

    def test_fourier_steps(self):

        s = j * 2 * pi * f

        # Products of steps.
        self.assertEqual((u(t) * u(t - 1)).FT(), u(t - 1).FT(),
                         "u(t) * u(t - 1)")
        self.assertEqual((u(t) * u(2 - t)).FT(), (1 - exp(-2 * s)) / s,
                         "u(t) * u(2 - t)")
        self.assertEqual((u(t - 2) * u(1 - t)).FT(), 0, "u(t - 2) * u(1 - t)")
        self.assertEqual(expr('u(t + a) * u(a - t)').FT().simplify(),
                         expr('sin(2 * pi * a * f) / (pi * f)'),
                         "u(t + a) * u(a - t)")

        # Exponentials with a delay.
        self.assertEqual((exp(-t) * u(t - 1)).FT(), exp(-s - 1) / (s + 1),
                         "exp(-t) * u(t - 1)")
        self.assertEqual((exp(2 * t) * u(1 - 2 * t)).FT(),
                         exp(1 - s / 2) / (2 - s), "exp(2 * t) * u(1 - 2 * t)")

        self.assertEqual((exp(-f) * u(f - 1)).IFT(),
                         exp(j * 2 * pi * t - 1) / (1 - j * 2 * pi * t),
                         "exp(-f) * u(f - 1)")

        # Functions that are rewritten using steps.
        self.assertEqual(expr('ramp(t - 1)').FT(), -DiracDelta(f) / 2 +
                         j * DiracDelta(f, 1) / (4 * pi) + exp(-s) / s**2,
                         "ramp(t - 1)")
        self.assertEqual(expr('rampstep(2 * t)').FT(), DiracDelta(f) / 2 +
                         2 * (1 - exp(-s / 2)) / s**2, "rampstep(2 * t)")
        X = expr('exp(-t) * rect(t)').FT()
        s = j * 2 * pi * 0.3
        self.assertAlmostEqual(X.evaluate(0.3),
                               ((exp((s + 1) / 2) - exp(-(s + 1) / 2)) /
                                (s + 1)).evaluate(), 12, "exp(-t) * rect(t)")

    def test_inverse_fourier_highpass(self):

        # The impulse response of a stable, causal filter is zero for t < 0.
        H = expr('j * 2 * pi * f * R * C / (1 + j * 2 * pi * f * R * C)')
        h = expr('delta(t) - exp(-t / (R * C)) * u(t) / (R * C)')
        self.assertEqual(H(t), h, "high-pass filter")

    def test_fourier_causal_sin(self):
        """Check that Fourier transforms of causal sines can be inverted"""

        for x in (expr('sin(t) * u(t)'), expr('sin(2 * pi * t) * u(t)'),
                  expr('3 * sin(2 * t) * u(t) + delta(t)')):
            X = x(f)
            self.assertEqual(X(t)(f), X, 'Round trip %s' % x)
            for tv in (-1.5, 0.5, 2.5):
                self.assertAlmostEqual(complex(X(t).evaluate(tv)),
                                       complex(x.evaluate(tv)))
