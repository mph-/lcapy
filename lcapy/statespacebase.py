"""This module defines the StateSpace base class for representing a linear
time-invariant system as a state-space model.

Copyright 2019--2026 Michael Hayes, UCECE

"""

from .matrix import Matrix
from .vector import Vector
from .cmatrix import ConstantDomainMatrix
from .tmatrix import TimeDomainMatrix
from .expr import expr
from .cache import cached_property
import sympy as sym


class StateSpaceBase(object):

    def __init__(self, A, B, C, D, u=None, y=None, x=None, x0=None):
        """Create time-invariant state-space object where:

        A is Nx x Nx state matrix
        B is Nx x Nu input matrix
        C is Ny x Nx output matrix
        D is Ny x Nu feedthrough matrix

        u is Nu x 1 input vector
        x is Nx x 1 state vector
        x0 is Nx x 1 state initial vector
        y is Ny x 1 state output vector
        """

        A = Matrix(A)
        B = Matrix(B)
        C = Matrix(C)
        D = Matrix(D)

        # Number of state variables (the system order).
        Nx = A.shape[0]

        # Number of inputs
        Nu = B.shape[1]

        # Number of outputs
        Ny = C.shape[0]

        if A.shape[0] != A.shape[1]:
            raise ValueError('A matrix not square')
        if B.shape[0] != Nx:
            raise ValueError('B matrix has wrong dimension')
        if C.shape[1] != Nx:
            raise ValueError('C matrix has wrong dimension')
        if (D.shape[0] != Ny) or (D.shape[1] != Nu):
            raise ValueError('D matrix has wrong dimension')

        if x is not None:
            if x.shape[0] != Nx:
                raise ValueError('x vector has wrong dimension')
        if x0 is not None:
            if x0.shape[0] != Nx:
                raise ValueError('x0 vector has wrong dimension')
        if u is not None:
            if u.shape[0] != Nu:
                raise ValueError('u vector has wrong dimension')
        if y is not None:
            if y.shape[0] != Ny:
                raise ValueError('y vector has wrong dimension')

        self._A = A
        self._B = B
        self._C = C
        self._D = D

        self._u = u
        self._x = x
        self._x0 = x0
        self._y = y

    @classmethod
    def from_ba(cls, b, a, form='CCF'):
        """Create state-space representation from transfer function
        specified with numerator (b) and denominator (a) coefficients.

        State-space representations are not unique and are
        determined by the `form` argument.  Currently, this can be
        'CCF' for the controllable canonical form,
        'OCF' for the observable canonical form, and
        'DCF' for the diagonal canonical form.

        """
        return cls.from_transfer_function_coeffs(b, a, form)

    @classmethod
    def from_transfer_function_coeffs(cls, b, a, form='CCF'):
        """Create state-space representation from transfer function
        specified with numerator (b) and denominator (a) coefficients.

         State-space representations are not unique and are
         determined by the `form` argument.  Currently, this can be
        'CCF' for the controllable canonical form,
        'OCF' for the observable canonical form, and
        'DCF' for the diagonal canonical form.

        """

        if form == 'CCF':
            return cls.from_ba_CCF(b, a)
        elif form == 'OCF':
            return cls.from_ba_OCF(b, a)
        elif form == 'DCF':
            return cls.from_ba_DCF(b, a)
        else:
            raise ValueError(
                'Only CCF, DCF, and OCF forms are currently supported')
        # TODO, add Jordan and real Jordan forms.

    @classmethod
    def from_ba_CCF(cls, b, a):
        """Create state-space representation from transfer function
        specified with numerator (b) and denominator (a) coefficients
        using the controllable canonical form (CCF)."""

        b = list(b)
        a = list(a)
        Nb = len(b)
        Na = len(a)

        a0 = a[0]
        if a0 != 1:
            a = [ax / a0 for ax in a]
            b = [bx / a0 for bx in b]

        if Na > Nb:
            b = [0] * (Na - Nb) + b
        if Nb > Na:
            # Need extended state-space representation...
            raise ValueError(
                'Improper transfer function; require derivatives of input')

        Nx = len(a) - 1
        Nu = 1
        Ny = 1

        A = Matrix.zeros(Nx, Nx)
        B = Matrix.zeros(Nx, 1)
        C = Matrix.zeros(1, Nx)
        D = Matrix.zeros(1, 1)

        D[0, 0] = b[0]
        for n in range(Nx):
            C[0, n] = b[Nx - n] - a[Nx - n] * b[0]
        B[-1, 0] = sym.S.One

        for n in range(Nx - 1):
            A[n, n + 1] = sym.S.One
        for n in range(Nx):
            A[-1, n] = -a[Nx - n]
        return cls(A, B, C, D)

    @classmethod
    def from_ba_OCF(cls, b, a):
        """Create state-space representation from transfer function
        specified with numerator (b) and denominator (a) coefficients
        using the observable canonical form (OCF)."""

        # Aobs = Acon.T
        # Bobs = Ccon.T
        # Cobs = Bcon.T
        # Dobs = Dcon

        b = list(b)
        a = list(a)
        Nb = len(b)
        Na = len(a)

        a0 = a[0]
        if a0 != 1:
            a = [ax / a0 for ax in a]
            b = [bx / a0 for bx in b]

        if Na > Nb:
            b = [0] * (Na - Nb) + b
        if Nb > Na:
            # Need extended state-space representation...
            raise ValueError(
                'Improper transfer function; require derivatives of input')

        Nx = len(a) - 1
        Nu = 1
        Ny = 1

        A = Matrix.zeros(Nx, Nx)
        B = Matrix.zeros(Nx, 1)
        C = Matrix.zeros(1, Nx)
        D = Matrix.zeros(1, 1)

        D[0, 0] = b[0]
        for n in range(Nx):
            B[n, 0] = b[n + 1] - a[n + 1] * b[0]
        C[0, 0] = sym.S.One

        for n in range(Nx - 1):
            A[n, n + 1] = sym.S.One
        for n in range(Nx):
            A[n, 0] = -a[n + 1]
        return cls(A, B, C, D)

    @classmethod
    def from_ba_DCF(cls, b, a):
        """Create state-space representation from transfer function
        specified with numerator (b) and denominator (a) coefficients
        using the diagaonal canonical form (DCF)."""

        from .sexpr import tf

        b = list(b)
        a = list(a)
        Nb = len(b)
        Na = len(a)

        if Nb > Na:
            # Need extended state-space representation...
            raise ValueError(
                'Improper transfer function; require derivatives of input')

        H = tf(b, a)

        poles = H._ratfun.poles()
        for p in poles:
            if p.n != 1:
                raise ValueError('Require unique poles')

        Nx = len(a) - 1
        Nu = 1
        Ny = 1

        A = Matrix.zeros(Nx, Nx)
        B = Matrix.ones(Nx, 1)
        C = Matrix.zeros(1, Nx)
        D = Matrix.zeros(1, 1)

        # FIXME
        if Na == Nb:
            D[0, 0] = b[0]
        else:
            D[0, 0] = 0

        for n, p in enumerate(poles):
            A[n, n] = p.expr
            C[n] = H._ratfun.residue(p.expr, poles)

        return cls(A, B, C, D)

    def pdb(self):
        """Enter the python debugger."""

        import pdb
        pdb.set_trace()
        return self

    @property
    def A(self):
        """State matrix."""
        return self._A

    @property
    def state_matrix(self):
        """State matrix."""
        return self._A

    @property
    def B(self):
        """Input matrix."""
        return self._B

    @property
    def input_matrix(self):
        """Input matrix."""
        return self._B

    @property
    def C(self):
        """Output matrix."""
        return self._C

    @property
    def output_matrix(self):
        """Output matrix."""
        return self._C

    @property
    def D(self):
        """Feed-through matrix."""
        return self._D

    @property
    def feedthrough_matrix(self):
        """Feed-through matrix."""
        return self._D

    @property
    def state_transition_matrix(self):
        """State transition matrix."""
        return self.phi

    @property
    def transfer_functions(self):
        """System transfer functions.  See also `transfer_function`"""
        return self.G

    @property
    def transfer_function(self):
        """System transfer function for a SISO system.  See also
        `transfer_functions`"""
        return self.G[0]

    @cached_property
    def eigenvalues_dict(self):
        """Dictionary of eigenvalues, the roots of the characteristic
        polynomial (equivalent to the poles of Phi(s)).  The
        dictionary values are the multiplicity of the eigenvalues.

        For a list of eigenvalues use eigenvalues."""

        # Equivalent to _A.sympy.eigenvals()

        return self.characteristic_polynomial().roots()

    @cached_property
    def eigenvalues(self):
        """List of eigenvalues, the roots of the characteristic polynomial
        (equivalent to the poles of Phi(s))."""

        roots = self.eigenvalues_dict
        e = []

        # Replicate duplicated eigenvalues and return as a list.
        for v, n in roots.items():
            for m in range(n.sympy):
                e.append(v)
        return ExprList(e)

    @cached_property
    def eigenvectors(self):
        """List of tuples (eigenvalue, multiplicity of eigenvalue,
        basis of the eigenspace) of A."""

        return self._A.eigenvects()

    @cached_property
    def singular_values(self):
        """Vector of singular_values."""

        return Vector(self._A.sympy.singular_values(), rational=False)

    @property
    def Nx(self):
        """Number of state variables (the system order)."""
        return self._A.shape[0]

    @property
    def Nu(self):
        """Number of inputs."""
        return self._B.shape[1]

    @property
    def Ny(self):
        """Number of outputs."""
        return self._C.shape[0]

    @cached_property
    def is_symbolic(self):
        """True if system is symbolic."""

        return ((self.A.symbols != {}) or (self.B.symbols != {}) or
                (self.C.symbols != {}) or (self.D.symbols != {}))

    @cached_property
    def is_stable(self):
        """True if system is stable."""

        if self.is_symbolic:
            return None

        for e in self.eigenvalues:
            if e.real > 0:
                return False
        return True

    def controllability_matrix_steps(self, steps=None):
        """Return controllability matrix for specified number of time
        steps."""

        if steps is None:
            steps = self.Nx
        if steps < 0:
            raise ValueError('steps must be positive')

        B = self.B
        A = self.A

        R = B
        Q = B
        for n in range(steps - 1):
            Q = A * Q
            R = R.hstack(R, Q)
        return R

    @cached_property
    def controllability_matrix(self):
        """Return controllability matrix."""

        return self.controllability_matrix_steps()

    @property
    def R(self):
        """Return controllability matrix."""

        return self.controllability_matrix

    @cached_property
    def is_controllable(self):
        """True if system is controllable."""

        R = self.controllability_matrix
        return R.rank() == R.shape[0]

    @cached_property
    def observability_matrix(self):
        """Return observability matrix."""

        C = self.C
        A = self.A

        O = C
        Q = C
        for n in range(self.Nx - 1):
            Q *= A
            O = O.vstack(O, Q)
        return O

    @property
    def O(self):
        """Return observability matrix."""

        return self.observability_matrix

    @cached_property
    def is_observable(self):
        """True if system is observable."""

        O = self.observability_matrix
        return O.rank() == O.shape[1]

    @cached_property
    def reachability_range(self):
        """Return reachability range (image, column space)
        as a list of vectors that span the columnspace
        of the controllability matrix."""

        return self.controllability_matrix.columnspace()

    @cached_property
    def hankel_singular_values(self):

        from numpy import sqrt
        from numpy.linalg import eig

        if not self.is_stable:
            raise ValueError('System not stable')

        Wc = self.controllability_gramian.evaluate()
        Wo = self.observability_gramian.evaluate()

        e, UT = eig(Wc @ Wo)

        # CHECKME for abs
        h = sqrt(abs(e))
        return expr(h, rational=False)

    @cached_property
    def balanced_transformation(self):
        """Return the transformation matrix `T` required to balance the
        controllability and observability gramians.

        `Wob = Tinv.T * Wo * Tinv
        Wcb = T * Wc * T.T`

        where `Tinv = T.inv()`

        """

        from scipy import linalg
        from numpy import sqrt, diag

        if not self.is_stable:
            raise ValueError('System not stable')

        Wc = self.controllability_gramian.evaluate()
        Wo = self.observability_gramian.evaluate()

        # Wc = R.T @ R
        R = linalg.cholesky(Wc)

        Y = R @ Wo @ R.T
        # Y = U @ diag(e) @ U.T
        e, U = linalg.eig(Y, left=True, right=False)

        # e is a vector of squared Hankel singular values
        Einv = diag(e ** -0.25)

        Tinv = R.T @ U @ Einv
        return Matrix(Tinv).inv()

    def balance(self):
        """Return new StateSpace object that has the controllability and
        observability gramians equal to the diagonal matrix with the
        Hankel singular values on the diagonal."""

        T = self.balanced_transformation
        return self.transform(T)

    def transform(self, T):

        Tinv = T.inv()
        Ap = T * self.A * Tinv
        Bp = T * self.B
        Cp = self.C * Tinv

        return self.__class__(Ap, Bp, Cp, self.D,
                              self._u, self._y, self._x, self._x0)

    def reduce(self, elim_states, method='truncate'):
        """Perform model reduction given array `elim_states` of
        states to remove.

        `method` can be `'truncate'` or `'matchdc'`.
        """

        from numpy import arange, array, bool_, hstack, linalg

        if isinstance(elim_states[0], (bool, bool_)):
            elim_states = arange(self.Nx)[elim_states]

        # SymPy fancy indexing requires lists not ndarrays.
        melim = sorted(list(elim_states))
        mkeep = []

        for i in range(0, self.Nx):
            if i not in melim:
                mkeep.append(i)

        # A1 is a matrix of all columns of A to keep
        A1 = self.A[:, mkeep[0]]
        for i in mkeep[1:]:
            A1 = hstack((A1, self.A[:, i]))
        A11 = A1[mkeep, :]
        A21 = A1[melim, :]

        # A2 is a matrix of all columns of A to eliminate
        A2 = self.A[:, melim[0]]
        for i in melim[1:]:
            A2 = hstack((A2, self.A[:, i]))
        A12 = A2[mkeep, :]
        A22 = A2[melim, :]

        C1 = self.C[:, mkeep]
        C2 = self.C[:, melim]
        B1 = self.B[mkeep, :]
        B2 = self.B[melim, :]
        D = self.D

        if method == 'truncate':
            Ar = A11
            Br = B1
            Cr = C1
            Dr = D
        elif method == 'matchdc':
            A22I = linalg.inv(A22)

            Ar = A11 - A12 * A22I * A21
            Br = B1 - A12 * A22I * B2
            Cr = C1 - C2 * A22I * A21
            Dr = D - C2 * A22I * B2
        else:
            raise ValueError(
                "Reduction method %s is not supported.  Try 'matchdc' or 'truncate'" % method)

        x = self._x
        x0 = self._x0
        u = self._u
        y = self._y
        if x is not None:
            x = array(x)[mkeep]
        if x0 is not None:
            x0 = array(x0)[mkeep]
        if u is not None:
            u = array(u)[mkeep]
        if y is not None:
            y = array(y)[mkeep]

        return self.__class__(Ar, Br, Cr, Dr, u, y, x, x0)

    def balance_reduce(self, threshold, method='truncate'):
        """Perform balanced model reduction where the states with hankel
        singular values smaller than `threshold` are removed."""

        hsv = self.hankel_singular_values

        elim_states = hsv.numpy.squeeze() < threshold
        return self.reduce(elim_states, method)

    def remove_outputs(self, elim_outputs):
        """Return new state-space object with specified outputs removed.

        `elim_outputs` can be a sequence of boolean flags (with length
        equal to `self.Ny`), integer output indices, or output names or
        expressions matching `self.y`."""

        from numpy import bool_, integer

        if isinstance(elim_outputs, (str, bytes)):
            raise TypeError(
                'elim_outputs must be a sequence of output names, indices, or booleans')

        elim_outputs = list(elim_outputs)
        melim = set()

        if elim_outputs and all(isinstance(item, (bool, bool_))
                                for item in elim_outputs):
            if len(elim_outputs) != self.Ny:
                raise ValueError(
                    'Expected %d boolean flags, got %d' % (self.Ny, len(elim_outputs)))
            for i, flag in enumerate(elim_outputs):
                if flag:
                    melim.add(i)
            y = self._y
        else:
            y = self._y
            y_names = None
            for item in elim_outputs:
                if isinstance(item, (bool, bool_)):
                    raise ValueError(
                        'Cannot mix boolean flags with output indices or names')
                elif isinstance(item, (int, integer)):
                    idx = int(item)
                    if idx < 0:
                        idx += self.Ny
                    if idx < 0 or idx >= self.Ny:
                        raise IndexError('Output index %d out of range' % item)
                    melim.add(idx)
                else:
                    if y_names is None:
                        y = self.y
                        y_names = [str(y[i]) for i in range(self.Ny)]
                    matches = []
                    if isinstance(item, str):
                        matches = [i for i, name in enumerate(y_names)
                                   if name == item]
                    if not matches:
                        try:
                            target = expr(item)
                        except Exception:
                            raise ValueError('Unknown output %r' % (item, ))
                        matches = [i for i in range(self.Ny)
                                   if y[i] == target]
                    if not matches:
                        raise ValueError('Unknown output %r' % (item, ))
                    melim.update(matches)

        # SymPy fancy indexing requires lists not ndarrays.
        mkeep = [i for i in range(self.Ny) if i not in melim]

        C = self.C[mkeep, :]
        D = self.D[mkeep, :]
        if y is not None:
            y = y[mkeep, :]

        return self.__class__(self.A, self.B, C, D,
                              self._u, y, self._x, self._x0)

    def subs(self, *args, **kwargs):
        """Return new state space object after substituting variables in A, B,
        C, D matrices and in u and x0 vectors, see sympy.subs for usage.

        """

        Anew = self.A.subs(*args, **kwargs)
        Bnew = self.B.subs(*args, **kwargs)
        Cnew = self.C.subs(*args, **kwargs)
        Dnew = self.D.subs(*args, **kwargs)

        if self._u is not None:
            unew = self._u.subs(*args, **kwargs)
        else:
            unew = None
        if self._x0 is not None:
            x0new = self._x0.subs(*args, **kwargs)
        else:
            x0new = None

        return self.__class__(Anew, Bnew, Cnew, Dnew,
                              unew, self._y, self._x, x0new)

    def _make_initial(self, x0):

        if x0 is None:
            x0 = self.x0
        else:
            x0 = ConstantDomainMatrix(x0)
        return x0

    def _make_input(self, u):

        if u is None:
            u = self.u
        else:
            u = TimeDomainMatrix(u)
        return u

    def zero_input_response(self, x0=None):
        """Return zero input response."""

        x0 = self._make_initial(x0)

        return self.C * self.phi * x0

    def response(self, u=None, x0=None):
        """Return complete response for input u and initial state x0.
        This is the sum of the zero input response and the zero state
        response."""

        return self.zero_state_response(u) + self.zero_input_response(x0)

from .symbols import t, s  # nopep8
from .expr import ExprList  # nopep8
