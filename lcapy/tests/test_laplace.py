from lcapy import *
from lcapy.texpr import TimeDomainExpression
import unittest
import sympy as sym


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_laplace(self):

        self.assertEqual(Heaviside(t).laplace(), 1 / s, "Heaviside(t)")
        self.assertEqual(DiracDelta(t).laplace(), 1, "DiracDelta(t)")
        self.assertEqual(TimeDomainVoltage('x(t)').laplace(),
                         LaplaceDomainVoltage('X(s)'), "x(t)")
        self.assertEqual(TimeDomainVoltage('5 * x(t)').laplace(),
                         LaplaceDomainVoltage('5 * X(s)'), "5 * x(t)")

        v = expr('R0 * exp(-alpha * t) * i(t)')
        V = expr('R0 * I(s + alpha)')

        self.assertEqual(v.laplace(), V, "R0 * exp(-alpha * t) * i(t)")

        self.assertEqual(rect(t - 0.5).laplace(), (1 - exp(-s)) / s, "rect(t)")
        self.assertEqual(rect(t / 2 - 0.5).laplace(),
                         (1 - exp(-2 * s)) / s, "rect(t / 2)")
        self.assertEqual(ramp(t).laplace(), 1 / s**2, "ramp(t)")
        self.assertEqual(rampstep(t).laplace(),
                         (1 - exp(-s)) / s**2, "rampstep(t)")

    def test_laplace_conditions(self):
        """Check Laplace transforms of signals that change at some time"""

        for signal, expected in (
                ('Piecewise((1, (t >= 0) & (t < 5)), (0, True))',
                 (1 - exp(-5 * s)) / s),
                ('Piecewise((t, t < 1), (1, True))',
                 (1 - exp(-s)) / s**2),
                ('Piecewise((exp(-t), t >= 2), (0, True))',
                 exp(-2 * s - 2) / (s + 1)),
                ('3 * Piecewise((1, (t >= 0) & (t < 5)), (0, True)) + 2',
                 (5 - 3 * exp(-5 * s)) / s),
                ('Piecewise((exp(-t), t >= 0))', 1 / (s + 1))):
            self.assertEqual(expr(signal).LT(), expected, signal)

        # This has no value after five seconds.
        self.assertRaises(ValueError,
                          expr('Piecewise((1, (t >= 0) & (t < 5)))').LT)

        # Conditions on other symbols are not supported.
        self.assertRaises(ValueError,
                          expr('Piecewise((1, (t >= 0) & (t < T)), (0, True))').LT)

    def test_piecewise_constants(self):
        """Check that True and False are not symbols in expressions"""

        e = expr('Piecewise((1, False), (2, t < 2), (3, True))')
        self.assertEqual(e.sympy.free_symbols, {t.sympy}, 'symbols')
        self.assertEqual(e.evaluate(5), 3, 'default')

    def test_laplace_scaled_functions(self):

        self.assertEqual(rampstep(2 * t).laplace(),
                         2 * (1 - exp(-s / 2)) / s**2, "rampstep(2 * t)")
        self.assertEqual(tri(2 * t).laplace(),
                         1 / s - 2 * (1 - exp(-s / 2)) / s**2, "tri(2 * t)")

        # rect and tri are even functions.
        self.assertEqual(rect(-2 * t).laplace(), rect(2 * t).laplace(),
                         "rect(-2 * t)")
        self.assertEqual(tri(-2 * t).laplace(), tri(2 * t).laplace(),
                         "tri(-2 * t)")

        # These are zero for t > 0.
        self.assertEqual(ramp(-t).laplace(), 0, "ramp(-t)")
        self.assertEqual(rampstep(-t).laplace(), 0, "rampstep(-t)")

    def test_inverse_laplace(self):

        self.assertEqual((1 / s).inverse_laplace(causal=True), Heaviside(t),
                         "1 / s")
        self.assertEqual((s * 0 + 1).inverse_laplace(causal=True), DiracDelta(t),
                         "1")
        self.assertEqual((s).inverse_laplace(causal=True), DiracDelta(t, 1),
                         "s")
        self.assertEqual((s * 0 + 10).inverse_laplace(causal=True), 10
                         * DiracDelta(t), "10")
        self.assertEqual(LaplaceDomainVoltage('V(s)').inverse_laplace(causal=True),
                         TimeDomainVoltage('v(t)'), "V(s)")
        self.assertEqual(LaplaceDomainVoltage('10 * V(s)').inverse_laplace(causal=True),
                         TimeDomainVoltage('10 * v(t)'), "V(s)")
        self.assertEqual(LaplaceDomainVoltage('10 * V(s) * exp(-5 * s)').inverse_laplace(
            causal=True), TimeDomainVoltage('10 * v(t - 5)'), "10 * V(s) * exp(-5 * s)")
        self.assertEqual(TimeDomainVoltage('v(t)').laplace().inverse_laplace(causal=True),
                         TimeDomainVoltage('v(t)'), "v(t)")
        self.assertEqual(expr('1/(s+a)').inverse_laplace(causal=True),
                         expr('exp(-a * t) * u(t)'), "1/(s+a)")
        self.assertEqual(
            expr('1/(s**2)').inverse_laplace(causal=True), expr('t * u(t)'), "1/(s**2)")
        self.assertEqual(expr('1/((s+3)**2)').inverse_laplace(causal=True),
                         expr('t * u(t) * exp(-3 * t)'), "1/((s+3)**2)")
        self.assertEqual(expr('1/(s**3)').inverse_laplace(causal=True),
                         expr('t**2 * u(t) / 2'), "1/(s**3)")
        self.assertEqual(expr('s/(s+a)').inverse_laplace(causal=True),
                         expr('-a * exp(-a * t) * u(t) + delta(t)'), "s/(s+a)")
        self.assertEqual(expr('s/(s**2+a**2)').inverse_laplace(causal=True),
                         expr('cos(a * t) * u(t)'), "s/(s**2+a**2)")
        self.assertEqual(expr('a/(s**2+a**2)').inverse_laplace(causal=True),
                         expr('sin(a * t) * u(t)'), "a/(s**2+a**2)")
        self.assertEqual(expr('(1/s - exp(-s)/s)/s').ILT(causal=True),
                         expr('(t*u(t) + (1 - t)*u(t - 1))'), "(1/s - exp(-s)/s)/s")
        self.assertEqual(expr('(1/s - exp(-s)/s)/s').expand().ILT(causal=True),
                         expr('(t*u(t) + (1 - t)*u(t - 1))'), "(1/s - exp(-s)/s)/s")

        self.assertEqual(expr('s*(1/s - exp(-5*s)/s)/(s + 1)').ILT(causal=True),
                         expr('-exp(5 - t)*u(t - 5) + exp(-t)*u(t)'),
                         "'s*(1/s - exp(-5*s)/s)/(s + 1)")

        self.assertEqual(expr('s*(1/s - exp(-5*s)/s)/(s + 1)').expand().ILT(causal=True),
                         expr('-exp(5 - t)*u(t - 5) + exp(-t)*u(t)'),
                         "'s*(1/s - exp(-5*s)/s)/(s + 1)")

        A4 = (1/s - exp(-5*s)/s)/(s**2 + 707*s/500 + 1)
        self.assertEqual(A4(t)(s), A4, str(A4))
        self.assertEqual(expr('a/(s+a)', causal=True)(t),
                         expr('a*exp(-a * t)*u(t)'), "s/(s+a)")

        A5 = (s + 1) * (s + 2) * expr('X(s)')
        self.assertEqual(A5(t)(s), A5, str(A5))

    def test_laplace_before_zero(self):

        # The unilateral Laplace transform ignores t < 0.
        self.assertEqual(expr('u(t + 1)').laplace(), 1 / s, "u(t + 1)")
        self.assertEqual(expr('u(-t - 1)').laplace(), 0, "u(-t - 1)")
        self.assertEqual(expr('u(1 - t)').laplace(), (1 - exp(-s)) / s,
                         "u(1 - t)")
        self.assertEqual(expr('u(t + T)').laplace(), 1 / s, "u(t + T)")
        self.assertEqual(expr('exp(-t) * u(t + 1)').laplace(), 1 / (s + 1),
                         "exp(-t) * u(t + 1)")
        self.assertEqual(expr('delta(t + 1)').laplace(), 0, "delta(t + 1)")
        self.assertEqual(expr('delta(t) + delta(t + 1)').laplace(), 1,
                         "delta(t) + delta(t + 1)")

        self.assertEqual(ramp(t + 1).laplace(), 1 / s + 1 / s**2,
                         "ramp(t + 1)")
        self.assertEqual(rampstep(t + 2).laplace(), 1 / s, "rampstep(t + 2)")
        self.assertEqual(rect(t - 0.25).laplace(),
                         (1 - exp(-3 * s / 4)) / s, "rect(t - 0.25)")
        self.assertEqual(rect(t + 1).laplace(), 0, "rect(t + 1)")
        self.assertEqual(tri(t + 1).laplace(), 0, "tri(t + 1)")

    def test_laplace_step_products(self):
        """Check products of rising and falling steps"""

        pulse = expr('u(t - 1) * u(2 - t)')
        self.assertEqual(pulse.laplace(), (exp(-s) - exp(-2 * s)) / s,
                         "u(t - 1) * u(2 - t)")
        self.assertEqual(pulse(s)(t), expr('u(t - 1) - u(t - 2)'),
                         "round trip")
        self.assertEqual(expr('u(2 * t - 2) * u(4 - 2 * t)').laplace(),
                         (exp(-s) - exp(-2 * s)) / s,
                         "u(2 * t - 2) * u(4 - 2 * t)")
        self.assertEqual(expr('t * u(t - 1) * u(3 - t)').laplace(),
                         expr('t * u(t - 1) - t * u(t - 3)').laplace(),
                         "t * u(t - 1) * u(3 - t)")
        self.assertEqual(expr('exp(-t) * u(t - 1) * u(3 - t)').laplace(),
                         (exp(-s - 1) - exp(-3 * s - 3)) / (s + 1),
                         "exp(-t) * u(t - 1) * u(3 - t)")
        self.assertEqual(expr('u(t - T) * u(3 * T - t)').laplace(),
                         expr('(exp(-s * T) - exp(-3 * s * T)) / s'),
                         "u(t - T) * u(3 * T - t)")
        self.assertEqual(expr('u(t - 2) * u(1 - t)').laplace(), 0,
                         "u(t - 2) * u(1 - t)")

    def test_damped_sin(self):

        H1 = 2 / (2 * s ** 2 + 5 * s + 6)
        H2 = H1 * s
        H3 = H1 * s * s

        self.assertEqual(H1(t, damped_sin=True)(s), H1, "damped sin1")
        self.assertEqual(H2(t, damped_sin=True)(s), H2, "damped sin2")
        self.assertEqual(H3(t, damped_sin=True)(s), H3, "damped sin3")
        self.assertEqual((H1 + H2)(t, damped_sin=True)
                         (s), H1 + H2, "damped sin1, 2")
        self.assertEqual((H1 + H3)(t, damped_sin=True)
                         (s), H1 + H3, "damped sin1, 3")
        self.assertEqual((H1 + H2 + H3)(t, damped_sin=True)
                         (s), H1 + H2 + H3, "damped sin1, 2, 3")

    def test_derivative_undef(self):

        H = s * 'I(s)' - 'i(0)'
        h = H(t)
        H2 = h(s)

        self.assertEqual(H, H2, "derivative of undef")

        H = s**2 * 'I(s)'
        h = H(t)
        H2 = h(s)

        self.assertEqual(H, H2, "second derivative of undef")

    def test_laplace_delta_product(self):

        self.assertEqual(expr('delta(t) * v(t)').laplace(), expr('v(0)'),
                         "delta(t) * v(t)")
        self.assertEqual(expr('3 * delta(t) * v(t)').laplace(),
                         expr('3 * v(0)'), "3 * delta(t) * v(t)")
        self.assertEqual(expr('delta(t - 1) * v(t)').laplace(),
                         expr('v(1)') * exp(-s), "delta(t - 1) * v(t)")
        self.assertEqual(expr('delta(2 * t - 4) * v(t)').laplace(),
                         expr('v(2)') * exp(-2 * s) / 2,
                         "delta(2 * t - 4) * v(t)")
        self.assertEqual(expr('delta(t + 1) * v(t)').laplace(), 0,
                         "delta(t + 1) * v(t)")

    def test_laplace_convolution(self):

        a = expr('Integral(3 * x(t - tau) * y(tau), (tau, -oo, oo))')
        self.assertEqual(a(s), expr('3 * X(s) * Y(s)'), "3 * X * Y")
        a = expr('Integral(3 * x(tau) * y(t - tau), (tau, -oo, oo))')
        self.assertEqual(a(s), expr('3 * X(s) * Y(s)'), "3 * X * Y")
        a = expr('Integral(3 * x(t - tau) * Heaviside(tau), (tau, -oo, oo))')
        self.assertEqual(a(s), expr('3 * X(s) / s'), "3 * X / s")
        a = expr('Integral(3 * x(tau) * Heaviside(t - tau), (tau, -oo, oo))')
        self.assertEqual(a(s), expr('3 * X(s) / s'), "3 * X / s")

        a = expr('Integral(3 * x(t - tau), (tau, 0, oo))')
        self.assertEqual(a(s), expr('3 * X(s) / s'), "3 * X / s")

        a = expr('Integral(3 * x(tau), (tau, 0, t))')
        self.assertEqual(a(s), expr('3 * X(s) / s'), "3 * X / s")

        a = expr('x(t)').convolve(expr('g(t)'))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)').convolve(expr('g(t)'), commutate=True)
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)').convolve(expr('g(t)', causal=True))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)').convolve(expr('g(t)', causal=True), commutate=True)
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)', causal=True).convolve(expr('g(t)'))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)', causal=True).convolve(expr('g(t)', commutate=True))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)', causal=True).convolve(expr('g(t)', causal=True))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

        a = expr('x(t)', causal=True).convolve(expr('g(t)', causal=True,
                                                    commutate=True))
        self.assertEqual(a(s), expr('X(s) * G(s)'), "X(s) * G(s)")

    def test_inverse_laplace_repeated_complex_poles(self):
        """Check inverse Laplace transforms with repeated complex poles"""

        from sympy import exp, expand

        # The expected values are from tables of Laplace transforms.
        # Compare as exponentials since the form of the result can differ.
        for e, result in (
                ('1 / (s**2 + 4)**2',
                 '(sin(2 * t) - 2 * t * cos(2 * t)) * u(t) / 16'),
                ('s**2 / (s**2 + 4)**2',
                 '(sin(2 * t) + 2 * t * cos(2 * t)) * u(t) / 4'),
                ('1 / (s**2 + 2 * s + 5)**2',
                 '(sin(2 * t) - 2 * t * cos(2 * t)) * exp(-t) * u(t) / 16')):
            diff = expr(e)(t, causal=True) - expr(result)
            self.assertEqual(expand(diff.sympy.rewrite(exp)), 0, e)

    def test_partfrac_repeated_complex_poles(self):
        """Check combined partial fractions with repeated complex poles"""

        for e in ('1 / (s**2 + 4)**2',
                  '1 / (s * (s**2 + 4)**2)',
                  '(3 * s + 2) / (s**2 + 2 * s + 5)**3'):
            H = expr(e)
            self.assertEqual(H.partfrac(combine_conjugates=True), H, e)

    def test_inverse_laplace_fractional_power(self):
        """Check inverse Laplace transforms of fractional powers of s"""

        from sympy import Rational, gamma

        for n in (Rational(1, 4), Rational(1, 2), Rational(3, 2), Rational(5, 2)):
            x = expr(s.sympy**-n)(t, causal=True)
            expected = expr(t.sympy**(n - 1) / gamma(n)) * u(t)
            self.assertEqual(x, expected, 's**-%s' % n)

    def test_inverse_laplace_pure_delay(self):
        """Check inverse Laplace transforms of delays without poles"""

        self.assertEqual(expr('exp(-s)').ILT(), expr('delta(t - 1)'),
                         "exp(-s)")
        self.assertEqual(expr('2 * exp(-3 * s)').ILT(),
                         expr('2 * delta(t - 3)'), "2 * exp(-3 * s)")
        self.assertEqual(expr('s * exp(-s)').ILT(), expr('delta(t - 1, 1)'),
                         "s * exp(-s)")
        self.assertEqual(expr('1 + exp(-s)').ILT(),
                         expr('delta(t) + delta(t - 1)'), "1 + exp(-s)")

        x = expr('2 * delta(t - 3) + exp(-t) * u(t)')
        self.assertEqual(x(s)(t), x, "Round trip")
