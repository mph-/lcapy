"""This module provides discrete-time filter support.

Copyright 2021--2023 Michael Hayes, UCECE

"""

from .expr import expr, equation, ExprTuple, ExprList
from .functions import Function, Derivative, sin, exp
from .nexpr import DiscreteTimeDomainExpression
from .differenceequation import DifferenceEquation
from .discretetime import n, z, seq
from .sequence import Sequence
from .symbols import f
from .transfer import transfer
from .utils import isiterable
from .sym import oo, j, pi, dt
import sympy as sym
from warnings import warn


# TODO: convert lowpass form to highpass with H(-z)


class DLTIFilter(object):

    def __init__(self, b, a):
        """Create discrete-time filter where `b` is a list or array of
        numerator coefficients and `a` is a list or array of
        denominator coefficients.
        The order in a and b is according to z^0, z^(-1), ...

        Note, a recursive (IIR) filter with more than 3 coefficients
        for `a` is sensitive to truncation of the cofficients and can
        easily become unstable.  It is better to use a sequence
        of biquadratic filters.

        """

        if not isiterable(b):
            b = (b, )
        if not isiterable(a):
            a = (a, )

        self.a = ExprTuple(a)
        self.b = ExprTuple(b)

    def __repr__(self):
        """This is called by repr(expr).  It is used, e.g., when printing
        in the debugger."""

        return '%s(%s, %s)' % (self.__class__.__name__, self.b, self.a)

    @classmethod
    def from_ZPK(cls, Z, P, K=1):
        """Create DLTIFilter given transfer function in zero-pole-gain form
        where `Z` is a list of zeroes, `P` is a list of poles, and `K`
        is a constant."""

        if not isiterable(Z):
            Z = (Z, )
        if not isiterable(P):
            P = (P, )

        N = expr(K)
        for z1 in Z:
            N *= (z - z1)
        b = N.coeffs()

        D = expr(1)
        for p in P:
            D *= (z - p)
        a = D.coeffs()

        # Divide both polynomials by the same power of z.
        size = max(len(a), len(b))
        a = [0] * (size - len(a)) + list(a)
        b = [0] * (size - len(b)) + list(b)
        return cls(b, a)

    @classmethod
    def from_transfer_function(cls, H, normalize=True):
        """Create LTIFilter given a transfer function.

        If `normalize` is True then normalize all the
        numerator and denominator coefficients by the first non-zero
        denominator coefficient.
        """

        H = transfer(H)
        if not H.is_rational_function:
            raise ValueError("Transfer function is not a rational function")

        N, D = H.as_N_D()

        nn = N.coeffs()
        dn = D.coeffs()

        if len(nn) > len(dn):
            # Have improper transfer function
            warn("System not causal")
            an = ExprList((len(nn) - len(dn)) * [0] + dn)
            bn = nn
        else:
            bn = ExprList((len(dn) - len(nn)) * [0] + nn)
            an = dn

        # Remove trailing zero coefficients.  This is equivalent
        # to calling cancel on the transfer function.
        while an[-1] == 0 and bn[-1] == 0:
            an = an[0:-1]
            bn = bn[0:-1]

        if normalize:

            # Use first non-zero coeff as normalizer to handle cases
            # where a[0] = 0.
            for norm in an:
                if norm != 0:
                    break
            bn = [bx / norm for bx in bn]
            an = [ax / norm for ax in an]

        return cls(bn, an)

    def transfer_function(self):
        """Return discrete-time transfer function:

                                    -1              -M
                Y(z)    b[0] + b[1]z  + ... + b[M] z
         H(z) = ---- = --------------------------------
                X(z)                -1              -N
                        a[0] + a[1]z  + ... + a[N] z

        where `M` is the degree of the numerator and `N` is the degree of
        the denominator.
        """

        from .sym import zsym

        a = self.a.sympy
        b = self.b.sympy

        N = len(a)
        M = len(b)

        # Numerator of H(z)
        numer = sym.S.Zero
        for i in range(M):
            numer += b[i] * zsym**(-i)

        # Denominator for H(z)
        denom = sym.S.Zero
        for k in range(N):
            denom += a[k] * zsym**(-k)

        Hz = transfer(numer, denom)
        Hz.is_causal = True
        return Hz

    def impulse_response(self):
        """Return discrete-time impulse response (transfer function) in time domain."""

        H = self.transfer_function()
        return H(n)

    def step_response(self):
        """Return discrete-time step response in time domain."""

        H = self.transfer_function()
        G = (H * z) / (z - 1)
        G.is_causal = H.is_causal

        return G(n)

    @property
    def is_moving_average(self):

        if len(self.a) != 1 or len(self.b) < 2:
            return False

        for m in range(len(self.b) - 1):
            if self.b[m + 1] != self.b[0]:
                return False
        return True

    def frequency_response(self, var=None, images=oo, **assumptions):
        """Return frequency response."""

        if self.is_moving_average:
            N = len(self.b)
            return sin(N * pi * f * dt) / sin(pi * f * dt) \
                * exp(-j * pi * f * (N - 1) * dt) * self.b[0] / self.a[0]

        return self.transfer_function().DTFT(var, images, **assumptions)

    def phase_response(self):

        if self.is_moving_average:
            N = len(self.b)
            return -pi * f * (N - 1) * dt

        H = self.frequency_response()
        return H.phase

    def group_delay(self):

        phi = self.phase_response()
        tau = -Derivative(phi, f) / (2 * pi)
        return tau.simplify().general()

    def phase_delay(self):

        phi = self.phase_response()
        tau = -phi / (2 * pi * f)
        return tau.simplify().general()

    def difference_equation(self, inputsym='x', outputsym='y'):
        """Return difference equation in the form:

         a[0]*y[n] = b[0]*x[n] + b[1]*x[n-1] + ... + b[M]*x[n-M]
                               - a[1]*y[n-1] - ... - a[N]*y[n-N]

        where `M` is the degree of the transfer function numerator and
        `N` is the degree of the transfer function denominator.

        """

        lhs = 0 * n
        rhs = 0 * n

        for m, bn in enumerate(self.b):
            rhs += bn * Function(inputsym)(n - m)

        use_lhs = True
        for m, an in enumerate(self.a):
            x = an * Function(outputsym)(n - m)
            if use_lhs:
                lhs += x
            else:
                rhs -= x
            if an != 0:
                use_lhs = False

        return DifferenceEquation(lhs, rhs, inputsym, outputsym)

    def zdomain_initial_response(self, ic=None, xic=None, left=True,
                                 inputsym='x', outputsym='y'):
        """
           Return z-domain response due to initial conditions.
           zdomain_initial_response(ic=None, xic=None, left=True, inputsym='x', outputsym='y')
           left=True (default)
              ic : list with initial values y[-1], y[-2], ...,
              xic : list with initial values x[-1], x[-2], ...,
           left=False
              ic : list with initial values y[0], y[1], ...
              xic : list with initial values x[0], x[1], ...
           If no ic or xic are given symbolic expressions are used
        """

        from .sym import zsym

        Nl = len(self.a)

        # default values for ic
        if ic is None:
            ic = []
            n_pos = range(-1, -Nl, -1)
            if not left:
                n_pos = range(0, Nl - 1)
            for k in n_pos:
                ic += [sym.Symbol('%s[%i]' % (outputsym, k))]
            ic = tuple(ic)

        # default values for xic
        if xic is None:
            xic = []
            n_pos = range(-1, -Nl, -1)
            if not left:
                n_pos = range(0, Nl - 1)
            for k in n_pos:
                xic += [sym.Symbol('%s[%i]' % (inputsym, k))]
            xic = tuple(xic)

        if not isiterable(ic):
            ic = (ic, )
        if not isiterable(xic):
            xic = (xic, )

        Nl = len(self.a)
        if len(ic) != Nl - 1:
            raise ValueError('Expecting %d initial conditions for ic, got %d'
                             % (Nl - 1, len(ic)))
        if len(xic) != Nl - 1:
            raise ValueError('Expecting %d initial conditions for xic, got %d'
                             % (Nl - 1, len(ic)))

        # Initial condition y[-1], y[-2], .....
        if left:
            # Denominator for Yi(z)
            denom = self.a[0] * z**0
            num = 0 * z
            for k in range(1, Nl):
                az = self.a[k] * z**(-k)
                denom += az
                # Numerator for Yi(z)
                y0 = 0 * z
                x0 = 0 * z
                for i in range(0, k):
                    y0 += ic[i] * z**(i + 1)
                    x0 += xic[i] * z**(i + 1)
                # ic conditions
                num -= az * y0
                # xic conditions
                if len(self.b) >= k + 1:
                    num += x0 * self.b[k] * z**(-k)

            # Collect with respect to positive powers of the variable z
            num = num.sympy * zsym**(Nl - 1)
            denom = denom.sympy * zsym**(Nl - 1)

        # Initial condition y[0], y[1], .....
        else:
            # Denominator for Yi(z)
            denom = self.a[Nl - 1]
            num = 0 * z
            for k in range(0, Nl - 1):
                az = self.a[k] * z**(Nl - 1 - k)
                denom += az
                # Numerator for Yi(z)
                y0 = 0 * z
                x0 = 0 * z
                for i in range(0, Nl - 1 - k):
                    y0 += ic[i] * z ** (-i)
                    x0 -= xic[i] * z ** (-i)
                # ic conditions
                num += az * y0
                # xic conditions
                if len(self.b) >= k + 1:
                    num += x0 * self.b[k] * z**(Nl - 1 - k)

        num = sym.collect(sym.expand(num), zsym)
        denom = sym.collect(sym.expand(denom), zsym)

        Yzi = expr(num / denom)
        Yzi.is_causal = True

        return Yzi

    def initial_response(self, ic=None, xic=None, left=True, inputsym='x', outputsym='y'):
        """
           initial_response(ic=None, xic=None, left=True, inputsym='x', outputsym='y')
           Return response due to initial conditions in the time domain.
           left=True (default)
              ic : list with initial values y[-1], y[-2], ...
              xic : list with initial values x[-1], x[-2], ...
           left=False
              ic : list with initial values y[0], y[1], ...
              xic : list with initial values x[0], x[1], ...
           If no ic or xic are given symbolic expressions are used
        """

        Yzi = self.zdomain_initial_response(
            ic=ic, xic=xic, left=left, inputsym=inputsym, outputsym=outputsym)
        return Yzi(n)

    def response(self, x, ic=None, ni=None):
        """
        response(x, ic=None, ni=None)
        Calculate response of filter to input `x` at time indexes specified by `ni`,
        given a list of initial conditions `ic`.

        - `x` can be an expression, a sequence, or a list/array of values.
        - If `ni` is a tuple, this specifies the first and last (inclusive) time index.
          Otherwise, it should be list of integers, monotonically increasing by 1.
          If `ni` is `None`, or unspecified, it defaults to `(-len(ic), 10)`.
        - `ic` specifies the initial conditions, `[y[-1], y[-2], ...]`.
        - If `ic` is `None` the initial conditions are assumed to be zero.
        """

        from numpy import arange, ndarray

        if (ic is None and ni is None and isinstance(x, ndarray)
                and self.a.symbols == {} and self.b.symbols == {}):

            from scipy.signal import lfilter

            # Calculate numerical response
            b = self.b.fval
            a = self.a.fval
            return lfilter(b, a, x)

        if ic is None:
            ic = [0] * (len(self.a) - 1)

        if not isiterable(x) and not isinstance(x, DiscreteTimeDomainExpression):
            x = (x, )

        if not isiterable(ic):
            ic = (ic, )

        if isinstance(x, (tuple, list, ndarray)):
            x = seq(x)
        elif not isinstance(x, (Sequence, DiscreteTimeDomainExpression)):
            raise ValueError(
                'The input x must be a scalar, tuple, sequence, nexpr, list, or array')

        Ni = len(ic)

        if Ni != len(self.a) - 1:
            raise ValueError(
                "Expected %d initial conditions, got %d" % (len(self.a) - 1, Ni))

        if ni is None:
            ni = (-Ni, 10)

        if isinstance(ni, tuple):
            ni = arange(ni[0], ni[1] + 1)

        Nn = ni[-1] + 1

        # Order right hand side
        Nr = len(self.b)

        y_tot = list(ic[-1::-1]) + [0] * Nn

        a_r = self.a[-1:-1 - Ni:-1]
        for i in range(Nn):
            # Get previous y vals (sliding window)
            pre_y = y_tot[i:i + Ni]

            # Calculate rhs of new value
            if isinstance(x, Sequence):
                rhs = sum(self.b[l] * x[i - l] for l in range(Nr))
            else:
                rhs = sum(self.b[l] * x(i - l) for l in range(Nr))

            # Add lhs
            y_tot[i + Ni] = -1 / self.a[0] * \
                sum(csi * ysi for csi, ysi in zip(a_r, pre_y)) + \
                rhs / self.a[0]

        # Number of zeros to prepend
        Nz = 0
        if ni[0] < -Ni:
            Nz = -(Ni + ni[0])
            y_tot = Nz * [0] + y_tot

        ret_seq = seq(y_tot[ni[0] + Ni + Nz:], tuple(ni))

        return ret_seq

    def subs(self, *args, **kwargs):

        a = self.a.subs(*args, **kwargs)
        b = self.b.subs(*args, **kwargs)

        return self.__class__(b, a)

    def pdb(self):
        """Enter the python debugger."""

        import pdb
        pdb.set_trace()
        return self

    @property
    def is_stable(self):
        """Return True if all the poles of the filters transfer function
        are within the unit circle.

        See also is_marginally_stable."""

        return self.transfer_function().is_stable

    @property
    def is_marginally_stable(self):
        """Return True if all the poles of the filters transfer function
        are within or on the unit circle.

        See also is_stable."""

        return self.transfer_function().is_marginally_stable

    def inverse(self):
        """Create inverse filter.  Note, in practice, an inverse filter
        is sensitive to noise.  It is better to use a Wiener filter."""

        return self.__class__(self.a, self.b)
