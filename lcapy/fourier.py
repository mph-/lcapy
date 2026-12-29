"""This module provides support for Fourier transforms.  It calculates
the bilateral Fourier transform using:

   S(f) = \int_{-\infty}^{\infty} s(t) e^{-j * 2 * \pi * t} dt

It also allows functions that strictly do not have a Fourier transform
by using Dirac deltas.  For example, a, cos(a * t), sin(a * t), exp(j
* a * t).


Copyright 2016--2026 Michael Hayes, UCECE

"""

# TODO:
# Add DiracDelta(t, n)
# Simplify  (-j * DiracDelta(f - 1) + j * DiracDelta(f + 1)).inverse_fourier()
# This should give 2 * sin(2 * pi * t)

# Add exp(-pi*(a * (t-tau))**2)

from sympy.core.function import AppliedUndef
from sympy import sympify, pi, exp, I, oo, S, sign, sin, cos, sinh, cosh, tanh
from sympy import DiracDelta, Heaviside, FourierTransform, Integral, Sum, Symbol
from sympy import fourier_transform as sympy_fourier_transform, Function
from sympy import cancel, conjugate, Derivative, diff, factorial, fraction, im
from sympy import Add, Max, Min, Mul, roots
from .sym import symsimplify, j
from .transformer import BilateralForwardTransformer
from .utils import factor_const, similarity_shift, expand_functions
from .utils import scale_shift, twiddle
from .simplify import simplify_dirac_delta
from .extrafunctions import rect, sincn, sincu, trap, tri, comb, ramp, rampstep

__all__ = ('FT', )


class FourierTransformer(BilateralForwardTransformer):

    name = 'Fourier transform'

    def key(self, expr, t, f, **kwargs):
        return expr, t, f

    def simplify_term(self, expr, var):

        return symsimplify(expr)

    def sympy(self, expr, t, f):

        if False:
            print('Using sympy for %s' % expr)

        f = -f if self.is_inverse else f
        result = sympy_fourier_transform(expr, t, f)
        if expr != 0 and result == 0:
            # There is a bug in SymPy where it returns 0.
            self.error()

        if isinstance(result, FourierTransform):
            self.error()

        return result

    def func(self, expr, t, f):

        if not isinstance(expr, AppliedUndef):
            self.error('Expecting function')

        # Convert v(t) to V(f), etc.
        name = expr.func.__name__
        if self.is_inverse:
            func = Function(name[0].lower() + name[1:])
        else:
            func = Function(name[0].upper() + name[1:])

        result = func(f)
        return result

    def sum(self, expr, t, f):

        # Look for Dirac comb as a summation
        args = expr.args[1]
        var = args.args[0]
        sexpr = expr.args[0]
        func = sexpr.func
        if func == DiracDelta and sexpr.has(var) and \
           args[1] == -oo and args[2] == oo:
            scale, shift = scale_shift(sexpr.args[0], var)
            if shift == t or shift == -t:
                return comb(f, 1 / scale) / scale
        return None

    def integral(self, expr, t, f):

        const, expr = factor_const(expr, t)

        if len(expr.args) != 2:
            self.error()

        integrand = expr.args[0]

        if not isinstance(expr, Integral):
            self.error()

        if len(expr.args[1]) != 3:
            self.error('Require definite integral')

        var = expr.args[1][0]
        limits = expr.args[1][1:]
        const2, expr2 = factor_const(integrand, var)

        if (expr2.is_Function and
                expr2.args[0] == t - var and limits[0] == 0 and limits[1] == oo):
            return const2 * self.term(expr2.subs(t - var, t), t, f) / f

        # Look for convolution integral
        # TODO, handle convolution with causal functions.
        if (limits[0] != -oo) or (limits[1] != oo):
            self.error('Need indefinite limits')

        if (len(expr.args) != 2) or not expr2.is_Mul:
            self.error('Need integral of product of two expressions')

        f1 = expr2.args[0]
        f2 = expr2.args[1]

        def convolution1(g, h, tau, t, f):

            if not g.has(tau) or g.has(t):
                return None
            u = Symbol('_dummy')
            h = h.subs(t, u + tau).simplify()
            if h.has(t) or h.has(tau):
                return None

            G = self.term(g, tau, f)
            H = self.term(h, u, f)
            return G * H

        result = convolution1(f1, f2, var, t, f)
        if result is not None:
            return const * result

        result = convolution1(f2, f1, var, t, f)
        if result is not None:
            return const * result

        self.error('Cannot recognise convolution')

    def product(self, expr, factors, t, f):

        if len(factors) == 1:
            self.error('Internal error: single factor')

        # t * x(t)
        if len(factors) == 2 and factors[0] == t:
            result = self.term(factors[1], t, f)
            result = Derivative(result, f) * j / (2 * pi)
            if self.is_inverse:
                result = -result
            return result

        result = self.term(factors[0], t, f)

        for m in range(len(factors) - 1):
            nu = self.dummy_var(expr, 'tau' if self.is_inverse else 'nu',
                                level=m, real=True)
            factor2 = self.term(factors[m + 1], t, f)
            result = Integral(result.subs(f, f - nu) * factor2.subs(f, nu),
                              (nu, -oo, oo))

        return result

    def power(self, expr, t, f):
        """Handle t**n * x(t) for a positive integer n.  This is the nth
        derivative of X(f) scaled by (j / (2 * pi))**n."""

        x, power = expr.as_independent(t)
        n = 0
        for factor in Mul.make_args(power):
            base, exponent = factor.as_base_exp()
            if base == t and exponent.is_Integer and exponent > 0:
                n += exponent
            else:
                x *= factor
        if n == 0:
            return None

        # Note, f is negated for an inverse transform.
        scale = -I / (2 * pi) if self.is_inverse else I / (2 * pi)
        # Use X(0) * DiracDelta(f) for X(f) * DiracDelta(f), otherwise
        # there are more terms after differentiation.
        X = simplify_dirac_delta(self.term(x, t, f).expand(), f)
        return scale**n * diff(X, f, n)

    def merge_steps(self, expr, t):
        """Rewrite a product of steps u(a * t + b) as a single step or as the
        difference of two steps.  Return None if expr has other functions
        than steps and exponentials."""

        start = -oo
        end = oo
        others = 1

        for factor in Mul.make_args(expr):
            base, exponent = factor.as_base_exp()
            if base.func == Heaviside and exponent.is_Integer and exponent > 0:
                scale, shift = scale_shift(base.args[0], t)
                edge = -shift / scale
                if scale.is_positive:
                    start = Max(start, edge)
                elif scale.is_negative:
                    end = Min(end, edge)
                else:
                    return None
            elif (factor.is_polynomial(t) or
                  (factor.func == exp and factor.args[0].is_polynomial(t) and
                   factor.args[0].as_poly(t).is_linear)):
                others *= factor
            else:
                return None

        if start == -oo and end == oo:
            return None
        if end == oo:
            return others * Heaviside(t - start)
        if start == -oo:
            return others * Heaviside(end - t)
        # The product is zero if end < start.
        return (others * (Heaviside(t - start) - Heaviside(t - end)) *
                Heaviside(end - start))

    def steps(self, expr, t, f):
        """Handle products of steps, exponentials, and functions such as
        rect(t) that can be rewritten using steps."""

        def is_steps(expr):
            return (expr.is_Function and
                    expr.func in (rect, tri, trap, ramp, rampstep) and
                    expr.args[0].is_polynomial(t) and
                    expr.args[0].as_poly(t).is_linear)

        expr2 = expr.replace(is_steps, lambda foo: expand_functions(foo, t))
        result = 0
        for term in Add.make_args(expr2.expand()):
            term = self.merge_steps(term, t)
            if term is None:
                return None
            result += term

        result = result.expand()
        if result == expr:
            return None
        return Add(*[self.term(term, t, f) for term in Add.make_args(result)])

    def function(self, expr, t, f):

        # Note, f is not negated for an inverse transform if the
        # function is even.

        if not expr.is_Function:
            self.error('Expression not a function')
        if not expr.args[0] == t:
            self.error('Expression not a function of t')

        func = expr.func

        if func == rect:
            return sincn(f)
        elif func == tri:
            return sincn(f)**2
        elif func == comb:
            T = expr.args[1]
            return comb(f, 1 / T) / T
        elif func == trap:
            alpha = expr.args[1]

            # Check for trap(t, 0) = rect(t)
            if alpha == 0:
                return sincn(f)
            return sincn(f) * sincn(alpha * f)
        elif func == Heaviside:
            return 1 / (I * 2 * pi * f) + DiracDelta(f) / 2
        elif func == sincn:
            return rect(f)
        elif func == sincu:
            return pi * rect(f * pi)
        elif func == rect:
            return sincn(f)

        return None

    def rational_function(self, expr, t, f):
        """Handle a rational function of t using the residues at its poles.
        For a real pole, this gives the principal value."""

        if not expr.is_rational_function(t) or expr.is_polynomial(t):
            return None

        N, D = [foo.as_poly(t) for foo in fraction(cancel(expr))]
        poles = roots(D)
        if sum(poles.values()) != D.degree():
            return None

        Q, R = N.div(D)
        # Note, f is negated for an inverse transform.
        sf = -f if self.is_inverse else f

        result = 0
        for pole, order in poles.items():
            imag_part = im(pole)
            if imag_part.is_number:
                imag_part = imag_part.evalf(chop=True)

            # The result is non-zero on the side where the exponential decays.
            if imag_part.is_zero:
                side = -sign(sf) / 2
            elif imag_part.is_negative:
                side = -Heaviside(sf)
            elif imag_part.is_positive:
                side = Heaviside(-sf)
            else:
                return None

            others = [(t - p)**n for p, n in poles.items() if p != pole]
            foo = R.as_expr() / Mul(D.LC(), *others) * exp(-I * 2 * pi * sf * t)
            residue = diff(foo, t, order - 1).subs(t, pole) / factorial(order - 1)
            result += I * 2 * pi * residue * side

        if not Q.is_zero:
            result += self.term(Q.as_expr(), t, f)
        return result

    def common(self, expr, t, f):

        # Note, f is negated for an inverse transform, except if the
        # function is even.
        sf = -f if self.is_inverse else f

        if expr == 1:
            return DiracDelta(f)
        elif expr == t:
            if self.is_inverse:
                return -I / (2 * pi) * DiracDelta(f, 1)
            else:
                return I / (2 * pi) * DiracDelta(f, 1)
        elif expr == t**2:
            return -1 / (2 * pi)**2 * DiracDelta(f, 2)
        # TODO check for other powers of t...
        elif expr == abs(t):
            return -1 / (2 * (pi * f)**2)
        elif expr == sign(t):
            return 1 / (I * pi * sf)
        elif expr == sign(t) * t:
            return -2 / (2 * pi * f)**2
        elif expr == Heaviside(t):
            return 1 / (I * 2 * pi * sf) + DiracDelta(f) / 2
        elif expr == DiracDelta(t):
            return 1
        elif expr == DiracDelta(t, 1):
            return I * 2 * pi * sf
        # TODO handle other derivatives of Dirac delta rather than
        # relying on sympy
        elif expr == 1 / t:
            return -I * pi * sign(sf)
        elif expr == 1 / t**2:
            return -2 * pi**2 * sf * sign(sf)
        elif (expr.is_Pow and expr.args[1] == 2 and
              expr.args[0].is_Function and expr.args[0].func == sincn and
              expr.args[0].args[0] == t):
            expr = expr.args[0]
            return tri(f)
        elif False and expr == exp(t):
            # SymPy does not like Dirac Delta of a complex argument.
            return DiracDelta(sf + I / (2 * pi))
        # exp(c1 * t + c0) * u(a * t + b)
        elif (expr.is_Mul and len(expr.args) == 2 and
              expr.args[1].is_Function and expr.args[1].func == exp and
              expr.args[1].args[0].is_polynomial(t) and
              expr.args[1].args[0].as_poly(t).is_linear and
              expr.args[0].is_Function and
              expr.args[0].func == Heaviside and
              expr.args[0].args[0].is_polynomial(t) and
              expr.args[0].args[0].as_poly(t).is_linear):
            c1, c0 = scale_shift(expr.args[1].args[0], t)
            a, b = scale_shift(expr.args[0].args[0], t)
            if not (a.is_positive or a.is_negative):
                return None
            s = I * 2 * pi * sf
            result = exp(c0 - (c1 - s) * b / a) / (s - c1)
            return result if a.is_positive else -result

        # Sympy incorrectly gives exp(-a * t) instead of exp(-a * t) * Heaviside(t)
        elif expr.is_Pow and expr.args[1] == -1 and expr.args[0].has(t):
            foo = expr.args[0]

            if foo.is_Function and foo.func == cosh and foo.args[0] == t:
                return pi / cosh(pi**2 * sf)
            elif foo.is_Function and foo.func == sinh and foo.args[0] == t:
                return -I * pi * tanh(pi**2 * sf)
            elif foo.is_Function and foo.func == tanh and expr.args[0] == t:
                return -I * pi / sinh(pi**2 * sf)

        elif expr.is_Function and expr.func == conjugate:
            result1 = self.term(expr.args[0], t, -f)
            result2 = conjugate(result1)
            return result2

        # Have this last otherwise won't handle sgn(f) etc.
        if expr.is_Function and expr.args[0] == t:
            return self.function(expr, t, f)

        return None

    def simple(self, expr, t, f):

        if isinstance(expr, AppliedUndef) and expr.args[0] == t:
            # Handle simple functions like v(t)
            return self.func(expr, t, f)

        # Handle common expressions
        result = self.common(expr, t, f)
        if result is not None:
            return result

        # Handle sums
        if isinstance(expr, Sum):
            result = self.sum(expr, t, f)
            if result is not None:
                return result

        # Handle derivatives
        if isinstance(expr, Derivative) and expr.args[1][0] == t:
            result = self.simple(expr.args[0], t, f)
            if result is not None:
                sf = -f if self.is_inverse else f
                n = expr.args[1][1]
                result = result * (j * 2 * pi * sf)**n
                return result

    def single(self, expr, t, f, use_sympy=True):

        result = self.rational_function(expr, t, f)
        if result is not None:
            return result

        result = self.simple(expr, t, f)
        if result is not None:
            return result

        # Apply similarity and shift theorems.
        expr2, scale, shift = similarity_shift(expr, t)
        if scale != 1 or shift != 0:
            result = self.simple(expr2, t, f / scale)

        if result is None:
            if expr.is_Function and expr.args[0] == t:
                # Try to handle functions such as ramp, rampstep.
                expr2 = expand_functions(expr, t)
                if expr != expr2:
                    terms = expr2.as_ordered_terms()
                    result = 0
                    for term in terms:
                        result += self.term(term, t, f)

            if result is None and use_sympy:
                # Punt and use SymPy.  Should check for t**n, t**n *
                # exp(-a * t), etc.
                result = self.sympy(expr, t, f / scale)

        if result is None:
            return None

        if abs(scale) != 1:
            result = result / abs(scale)

        if shift != 0:
            sf = -f if self.is_inverse else f
            result *= exp(I * 2 * pi * sf / scale * shift)

        return result

    def term(self, expr, t, f):

        # For an inverse transform we need the mapping
        #
        # t' = -f
        # f' = t
        #
        # When this function is called f and t are swapped,
        # so only f needs to be negated, except for even functions.

        const, expr = factor_const(expr, t)
        if expr == 1:
            # Handle constant to simplify tests below
            return const * self.single(expr, t, f, use_sympy=False)

        if expr.has(Integral):
            # Handle convolution integrals
            result = self.integral(expr, t, f)
            if result is not None:
                return result * const

        one = S.One
        other = one
        exps = one

        # Take out exp(I * k * t + c) before expanding, since expand()
        # can move it into a denominator, for example,
        # exp(-I * t) / (I * t + 1) -> 1 / (I * t * exp(I * t) + exp(I * t))
        rest = one
        for factor in Mul.make_args(expr):
            if factor.func == exp:
                c, arg = factor.args[0].expand().as_independent(t, as_Add=True)
                if twiddle(exp(arg), t) is not None:
                    exps *= exp(arg)
                    rest *= exp(c)
                    continue
            rest *= factor
        expr = rest

        factors = expr.expand().as_ordered_factors()

        num = 0
        for factor in factors:
            # Look for exp(I * k * t)
            foo = twiddle(factor, t)
            if foo is not None:
                exps *= foo
            else:
                other *= factor
                num += 1

        result = None
        if num > 1 and expr.has(AppliedUndef):
            result = self.product(other, factors, t, f)

        if result is None:
            const2, other = factor_const(other, t)
            result = self.single(other, t, f, use_sympy=False)
            const *= const2

        if result is None:
            result = self.power(other, t, f)

        if result is None:
            result = self.steps(other, t, f)

        if result is None and num > 1:
            # Look for a product of functions and convert to convolution
            result = self.product(other, factors, t, f)

        if result is None:
            result = self.sympy(other, t, f)

        result = const * result

        if exps != 1:
            # Apply frequency shift theorem
            args = exps.args[0]
            st = -t if self.is_inverse else t
            foo = args / st
            result = result.subs(f, (f - foo / (I * 2 * pi)))

        return result

    def noevaluate(self, expr, t, f):

        return Integral(expr * exp(-j * 2 * pi * f * t), (t, -oo, oo))

    def check(self, expr, t, f):

        if expr.has(f):
            self.error('Expression depends on f')

        if expr.is_Piecewise and expr.args[0].args[1].has(t >= 0):
            self.error('Expression is unknown for t < 0 (use causal=True)')

    def rewrite(self, expr, var):

        # sym.rewrite(exp) can create exp(log...)
        if expr.has(sin):
            expr = expr.replace(lambda expr: expr.is_Function and expr.func == sin,
                                lambda expr: expr.rewrite(exp))
        if expr.has(cos):
            expr = expr.replace(lambda expr: expr.is_Function and expr.func == cos,
                                lambda expr: expr.rewrite(exp))

        expr = expr.expand()
        return expr


fourier_transformer = FourierTransformer()


def FT(expr, t, f, **kwargs):
    """Compute bilateral Fourier transform of expr.

    Undefined functions such as v(t) are converted to V(f)

    This also handles some expressions that do not really have a Fourier
    transform, such as a, cos(a * t), sin(a * t), exp(I * a * t)."""

    return fourier_transformer.transform(expr, t, f, **kwargs)


def fourier_transform(expr, t, f, **kwargs):
    """Compute bilateral Fourier transform of expr.

    Undefined functions such as v(t) are converted to V(f)

    This also handles some expressions that do not really have a Fourier
    transform, such as a, cos(a * t), sin(a * t), exp(I * a * t)."""

    return fourier_transformer.transform(expr, t, f, **kwargs)
