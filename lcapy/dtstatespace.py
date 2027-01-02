"""This module defines the StateSpace class for representing a linear
discrete time-invariant system as a state-space model.

Copyright 2021--2026 Michael Hayes, UCECE

"""

from .cache import cached_property
from .matrix import Matrix
from .zmatrix import ZDomainMatrix
from .nmatrix import DiscreteTimeDomainMatrix
from .statespacebase import StateSpaceBase
from .nexpr import n, nexpr
from .equation import Equation
from .sym import zsym
import sympy as sym

# TODO: reachability implies controllability but controllability only
# implies reachability if A matrix is full rank.


class DTStateSpace(StateSpaceBase):
    """Discrete-time linear time-invariant state space model."""

    # Value of z at dc.
    _dc = 1

    @property
    def u(self):
        """Input vector."""
        if self._u is None:
            self._u = DiscreteTimeDomainMatrix([nexpr('u_%d(n)' % i) for i in
                                                range(self.Nu)])
        return self._u

    @property
    def x(self):
        """State variable vector."""
        if self._x is None:
            self._x = DiscreteTimeDomainMatrix([nexpr('x_%d(n)' % i) for i in
                                                range(self.Nx)])
        return self._x

    @cached_property
    def xnext(self):
        """State variable vector at the next time step, x[n + 1]."""
        return self.x.next_timestep()

    @property
    def x0(self):
        """State variable initial value vector."""
        if self._x0 is None:
            self._x0 = DiscreteTimeDomainMatrix([nexpr('x_0_%d(n)' % i) for i in
                                                 range(self.Nx)])
        return self._x0

    @property
    def y(self):
        """Output vector."""
        if self._y is None:
            self._y = DiscreteTimeDomainMatrix([nexpr('y_%d(n)' % i) for i in
                                                range(self.Ny)])
        return self._y

    @property
    def U(self):
        """Z transform of input vector."""
        return ZDomainMatrix(self.u.ZT())

    @property
    def X(self):
        """Z transform of state-variable vector."""
        return ZDomainMatrix(self.x.ZT())

    @property
    def Y(self):
        """Z transform of output vector."""
        return ZDomainMatrix(self.y.ZT())

    @cached_property
    def H(self):
        """X(z) / U(z)"""
        return ZDomainMatrix(self.Phi * self._B)

    @property
    def h(self):
        """IZT{X(z) / U(z)}"""
        return DiscreteTimeDomainMatrix(self.H.IZT(causal=True))

    @cached_property
    def G(self):
        """System transfer functions.
        For a SISO system, use G[0].
        """
        return ZDomainMatrix(self._C * self.H + self._D)

    def state_equations(self):
        """System of first-order differential state equations:

        x[n + 1] = A x[n] + B u[n]

        where x is the state vector and u is the input vector.
        """

        if len(self.u) == 0 and len(self.x) == 0:
            return Equation(None, None)

        if len(self.u) == 0:
            return Equation(self.xnext.sympy,
                            sym.MatMul(self._A.sympy, self.x.sympy))

        if len(self.x) == 0:
            return Equation(self.xnext.sympy,
                            sym.MatMul(self._B.sympy, self.u.sympy))

        return Equation(self.xnext.sympy,
                        sym.MatAdd(sym.MatMul(self._A.sympy, self.x.sympy),
                                   sym.MatMul(self._B.sympy, self.u.sympy)))

    def output_equations(self):
        """System of output equations:

        y[n] = C x[n] + D u[n]

        where y is the output vector, x is the state vector and u is
        the input vector.

        """
        if len(self.u) == 0:
            return Equation(self.y,
                            sym.MatMul(self._C.sympy, self.x.sympy))

        if len(self.x) == 0:
            return Equation(self.y,
                            sym.MatMul(self._D.sympy, self.u.sympy))

        return Equation(self.y,
                        sym.MatAdd(sym.MatMul(self._C.sympy, self.x.sympy),
                                   sym.MatMul(self._D.sympy, self.u.sympy)))

    @property
    def g(self):
        """System impulse responses."""
        return DiscreteTimeDomainMatrix(self.G.IZT(causal=True))

    @cached_property
    def Phi(self):
        """z-domain state transition matrix."""

        M = ZDomainMatrix(sym.eye(self.Nx) * zsym - self._A.sympy)
        return ZDomainMatrix(M.inv())

    @cached_property
    def phi(self):
        """State transition matrix, `A**n` for `n >= 0`.

        This is the inverse z-transform of `z * Phi(z)`, since
        `X(z) = Phi(z) * (z * x[0] + B * U(z))`."""

        zPhi = ZDomainMatrix(self.Phi * zsym)
        return DiscreteTimeDomainMatrix(zPhi.IZT(causal=True))

    def characteristic_polynomial(self):
        """Characteristic polynomial (aka system polynomial).

        `lambda(z) = |z * I - A|`"""

        M = ZDomainMatrix(sym.eye(self.Nx) * zsym - self._A.sympy)
        return ZDomainExpression(M.det()).simplify()

    @cached_property
    def P(self):
        """Characteristic polynomial (aka system polynomial).

        `lambda(z) = |z * I - A|`"""

        return self.characteristic_polynomial()

    @cached_property
    def Lambda(self):
        """Diagonal matrix of eigenvalues.

        The eigenvalues are in the same order as the eigenvectors in
        the modal matrix `M`, so `A = M * Lambda * M.inv()`."""

        A = self._A.sympy
        if not A.is_diagonalizable():
            # There is no modal matrix to match.
            return ZDomainMatrix(sym.diag(*self.eigenvalues))

        E, L = A.diagonalize()
        return ZDomainMatrix(L)

    @cached_property
    def M(self):
        """Modal matrix (eigenvectors of A)."""

        E, L = self._A.diagonalize()

        return ZDomainMatrix(E)

    @cached_property
    def is_stable(self):
        """True if system is stable, i.e., if all the eigenvalues are within
        the unit circle."""

        if self.is_symbolic:
            return None

        for e in self.eigenvalues:
            if abs(e).fval >= 1:
                return False
        return True

    @cached_property
    def controllability_gramian(self):
        """Controllability gramian matrix."""

        from scipy import linalg

        B = self.B.evaluate()
        Q = B @ B.T

        # Find Wc given A @ Wc @ A.T - Wc + Q = 0
        # Wc > o if (A, B) controllable
        Wc = linalg.solve_discrete_lyapunov(self.A.evaluate(), Q)

        # Wc should be symmetric positive semi-definite
        Wc = (Wc + Wc.T) / 2

        return Matrix(Wc)

    @property
    def Wc(self):
        """Controllability gramian matrix."""
        return self.controllability_gramian

    @property
    def reachability_gramian(self):
        """Reachability gramian matrix.  This is equivalent to the
        controllability gramian matrix for a linear time independent
        system provided A is not singular."""

        return self.controllability_gramian

    @property
    def Wr(self):
        """Reachability gramian matrix."""
        return self.reachability_gramian

    @cached_property
    def observability_gramian(self):
        """Observability gramian matrix."""

        from scipy import linalg

        C = self.C.evaluate()
        Q = C.T @ C

        # Find Wo given A.T @ Wo @ A - Wo + Q = 0
        # Wo > o if (C, A) observable
        Wo = linalg.solve_discrete_lyapunov(self.A.evaluate().T, Q)

        # Wo should be symmetric positive semi-definite
        Wo = (Wo + Wo.T) / 2

        return Matrix(Wo)

    @property
    def Wo(self):
        """Observability gramian matrix."""
        return self.observability_gramian

    def _state_from_input(self, steps, xfinal, x0):
        """Return the part of the state `xfinal` after `steps` time steps
        that is not due to the initial state `x0`."""

        if steps < 1:
            raise ValueError('steps must be positive')

        if not isinstance(xfinal, sym.MatrixBase):
            xfinal = Matrix(xfinal)
        return xfinal - self.A**steps * self._make_initial(x0)

    def minimum_energy_input(self, steps, xfinal, x0=None):
        """Determine minimum energy (least norm) input that results in state
        `xfinal` in `steps` time steps from initial state `x0`.

        The result has a row for each time step and a column for each
        input."""

        xdiff = self._state_from_input(steps, xfinal, x0)
        C = self.controllability_matrix_steps(steps)

        # This starts with the inputs of the last time step.
        uflip = C.T * (C * C.T).inv() * xdiff
        return uflip.reshape(steps, self.Nu)[::-1, :]

    def minimum_energy(self, steps, xfinal, x0=None):
        """Determine minimum energy that results in state `xfinal` in `steps`
        time steps from initial state `x0`."""

        xdiff = self._state_from_input(steps, xfinal, x0)
        C = self.controllability_matrix_steps(steps)

        return (xdiff.T * (C * C.T).inv() * xdiff)[0]

    def state_transfer(self, u, x0=None):
        """Return transitioned state given inputs `u` specified as a matrix
        with a row for each time step and a column for each input."""

        x0 = self._make_initial(x0)

        u = Matrix(u)
        steps = u.shape[0]

        C = self.controllability_matrix_steps(steps)

        uflip = u[::-1, :].reshape(len(u), 1)
        xfinal = self.A**steps * x0 + C * uflip
        return xfinal

    def zero_state_response(self, u=None):
        """Return zero state response for input u (this assumes
        the initial conditions are zero)."""

        u = self._make_input(u)
        U = u.ZT()

        return (self.G * U).IZT()


from .zexpr import ZDomainExpression  # nopep8
