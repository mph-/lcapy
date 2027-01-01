from sympy import eye
from lcapy import *
import numpy as np
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy state space analysis
    """

    def assertEqual2(self, ans1, ans2, comment):

        ans1 = ans1.canonical()
        ans2 = ans2.canonical()

        try:
            self.assertEqual(ans1, ans2, comment)
        except AssertionError as e:
            ans1.pprint()
            ans2.pprint()
            raise AssertionError(e)

    def test_VRC1(self):
        """Check VRC circuit

        """
        a = Circuit("""
        V1 1 0
        R1 1 2
        C1 2 0""")

        ss = a.ss

        self.assertEqual2(expr(ss.x[0]), expr(
            'v_C1(t)'), "Incorrect state variable")
        self.assertEqual2(expr(ss.y[0]), expr(
            'v_1(t)'), "Incorrect output variable1")
        self.assertEqual2(expr(ss.y[1]), expr(
            'v_2(t)'), "Incorrect output variable2")
        self.assertEqual2(expr(ss.A[0]), expr(
            '-1/(R1 * C1)'), "Incorrect A matrix")
        self.assertEqual2(expr(ss.B[0]), expr(
            '1/(R1 * C1)'), "Incorrect B matrix")
        self.assertEqual2(expr(ss.C[0]), expr(
            0), "Incorrect C[0] matrix element")
        self.assertEqual2(expr(ss.C[1]), expr(
            1), "Incorrect C[1] matrix element")
        self.assertEqual2(expr(ss.D[0]), expr(
            1), "Incorrect D[0] matrix element")
        self.assertEqual2(expr(ss.D[1]), expr(
            0), "Incorrect D[1] matrix element")
        self.assertEqual2(expr(ss.eigenvalues[0]), expr(
            '-1/(R1 * C1)'), "Incorrect eigenvalues")

    def test_VRL1(self):
        """Check VRL circuit

        """
        a = Circuit("""
        V1 1 0
        R1 1 2
        L1 2 0""")

        ss = a.ss

        self.assertEqual2(expr(ss.x[0]), expr(
            'i_L1(t)'), "Incorrect state variable")
        self.assertEqual2(expr(ss.y[0]), expr(
            'v_1(t)'), "Incorrect output variable1")
        self.assertEqual2(expr(ss.y[1]), expr(
            'v_2(t)'), "Incorrect output variable2")
        self.assertEqual2(expr(ss.A[0]), expr(
            '-R1 / L1'), "Incorrect A matrix")
        self.assertEqual2(expr(ss.B[0]), expr('1 / L1'), "Incorrect B matrix")
        self.assertEqual2(expr(ss.C[0]), expr(
            0), "Incorrect C[0] matrix element")
        self.assertEqual2(expr(ss.C[1]), expr(
            '-R1'), "Incorrect C[1] matrix element")
        self.assertEqual2(expr(ss.D[0]), expr(
            1), "Incorrect D[0] matrix element")
        self.assertEqual2(expr(ss.D[1]), expr(
            1), "Incorrect D[1] matrix element")
        self.assertEqual2(expr(ss.eigenvalues[0]), expr(
            '-R1 / L1'), "Incorrect eigenvalues")

    def test_RLC(self):

        a = Circuit("""
        V 1 0 {v(t)}; down
        R1 1 2; right
        L 2 3; right=1.5, i={i_L}
        R2 3 0_3; down=1.5, i={i_{R2}}, v={v_{R2}}
        W 0 0_3; right
        W 3 3_a; right
        C 3_a 0_4; down, i={i_C}, v={v_C}
        W 0_3 0_4; right""")
        ss = a.ss

        self.assertEqual(ss.x[0], expr('i_L(t)'), "x[0]")
        self.assertEqual(ss.x[1], expr('v_C(t)'), "x[1]")

        self.assertEqual(ss.x0[0], 0, "x0[0]")
        self.assertEqual(ss.x0[1], 0, "x0[1]")

        self.assertEqual(ss.y[0], expr('v_1(t)'), "y[0]")

        self.assertEqual(ss.u[0], expr('v(t)'), "u[0]")

        self.assertEqual(ss.A[0, 0], expr('-R1/L'), "A[0, 0]")

    def test_transfer(self):
        Z = (s**2 + 3) / (s**3 + 2 * s + 10)

        ss = Z.state_space()

        self.assertEqual(ss.Nx, 3, "Nx")
        self.assertEqual(ss.Ny, 1, "Ny")
        self.assertEqual(ss.Nu, 1, "Nu")
        self.assertEqual(ss.is_stable, False, "is_stable")
        self.assertEqual(ss.is_controllable, True, "is_controllable")
        self.assertEqual(ss.is_observable, True, "is_observable")
        self.assertEqual(ss.is_symbolic, False, "is_symbolic")
        self.assertEqual(ss.G[0], Z, "G")

        sso = Z.state_space('OCF')
        self.assertEqual(sso.G[0], Z, "G")

        ssd = Z.state_space('DCF')
        #self.assertEqual(ssd.G[0], Z, "G")

    def test_balanced(self):

        A = [[1, -2], [3, -4]]
        B = [5, 7]
        C = [[6, 8]]
        D = [9]

        ss = StateSpace(A, B, C, D)

        ssb = ss.balance()

        h = ss.hankel_singular_values

        H = np.diag(h.numpy.squeeze())

        self.assertEqual(np.allclose(
            ssb.Wo.numpy, ssb.Wc.numpy), True, "Wo==Wc")
        self.assertEqual(np.allclose(ssb.Wo.numpy, H),
                         True, "Hankel singular values")
        self.assertEqual(ss.eigenvalues, [-1, -2], "eigen values")

    def test_reduce(self):
        """Check reduction of a state space model created from a circuit"""

        a = Circuit("""
        V1 1 0 {v(t)}
        R1 1 2
        C1 2 0 C1 v1
        R2 2 3
        C2 3 0 C2 v2""")

        ss = a.state_space(node_voltages=['2'], branch_currents=['R1'])

        ss1 = ss.reduce([1])
        self.assertEqual(ss1.A[0], expr('-1 / (C1 * R1) - 1 / (C1 * R2)'),
                         "truncate A")

        # With a constant voltage across C2, there is no current
        # through R2.  This leaves R1 and C1.
        ss2 = ss.reduce([1], method='matchdc')
        self.assertEqual(ss2.A[0], expr('-1 / (C1 * R1)'), "matchdc A")
        self.assertEqual(ss2.B[0], expr('1 / (C1 * R1)'), "matchdc B")

        for ssr in (ss1, ss2):
            self.assertEqual(ssr.x, ss.x[0:1, :], "x")
            self.assertEqual(ssr.x0, ss.x0[0:1, :], "x0")
            self.assertEqual(ssr.u, ss.u, "u")
            self.assertEqual(ssr.y, ss.y, "y")

    def test_reduce_matchdc(self):
        """Check matchdc reduction does not change the dc gain"""

        from lcapy.discretetime import z

        A = ((-3, 1, 2), (1, -4, 1), (0, 2, -5))
        B = ((1, 0), (2, 1), (0, 3))
        C = ((1, 2, 3), )
        D = ((0, 1), )

        for cls, var, dc in ((StateSpace, s, 0), (DTStateSpace, z, 1)):
            ss = cls(A, B, C, D)
            gain = ss.G.subs(var, dc)
            for elim_states in ([0], [2], [0, 1], [False, True, True]):
                ssr = ss.reduce(elim_states, method='matchdc')
                self.assertEqual(ssr.G.subs(var, dc), gain,
                                 '%s %s' % (cls.__name__, elim_states))

    def test_balance_reduce(self):
        """Check the error of a balanced reduction is within the bound"""

        def dc_gain(ss):
            A, B, C = [m.numpy.astype(float) for m in (ss.A, ss.B, ss.C)]
            return -(C @ np.linalg.solve(A, B))[0, 0]

        ss1 = StateSpace([[-1, 100], [0, -2]], [0, 1], [[1, 0]], [0])
        # The Hankel singular values are not in the order of the
        # balanced states for this model.
        ss2 = StateSpace([[-3, 1, 2], [1, -4, 1], [0, 2, -5]], [1, 2, 0],
                         [[1, 2, 3]], [0])

        for ss, threshold in ((ss1, 17), (ss2, 0.01)):
            ssr = ss.balance_reduce(threshold)
            self.assertEqual(ssr.Nx, ss.Nx - 1, "Nx")

            bound = 2 * min(ss.hankel_singular_values.numpy.squeeze())
            self.assertLess(abs(dc_gain(ss) - dc_gain(ssr)), bound * 1.001)

    def test_from_ba(self):
        """Check from_ba gives the same result as from_transfer_function_coeffs"""

        b = (1, 2)
        a = (1, 3, 4)

        for cls in (StateSpace, DTStateSpace):
            for form in ('CCF', 'OCF', 'DCF'):
                ss1 = cls.from_ba(b, a, form=form)
                ss2 = cls.from_transfer_function_coeffs(b, a, form=form)
                self.assertEqual(ss1.A, ss2.A, "A %s %s" % (cls.__name__, form))
                self.assertEqual(ss1.B, ss2.B, "B %s %s" % (cls.__name__, form))
                self.assertEqual(ss1.C, ss2.C, "C %s %s" % (cls.__name__, form))
                self.assertEqual(ss1.D, ss2.D, "D %s %s" % (cls.__name__, form))

    def test_modal_matrix(self):
        """Check eigenvalues in Lambda match eigenvectors in M"""

        for cls in (StateSpace, DTStateSpace):
            for A in (((0, 1), (-6, -5)),
                      ((2, 0, 0), (0, 3, 4), (0, 4, 9))):
                N = len(A)
                ss = cls(A, ((1, ), ) * N, ((1, ) * N, ), ((0, ), ))
                M = ss.M.sympy
                self.assertEqual(M * ss.Lambda.sympy * M.inv(), ss.A.sympy,
                                 "A = M * Lambda * M.inv() for %s" % cls.__name__)

            # This matrix has no modal matrix.
            ss = cls(((1, 1), (0, 1)), ((0, ), (1, )), ((1, 0), ), ((0, ), ))
            self.assertEqual(ss.Lambda.sympy, eye(2), "Lambda")

    def test_remove_outputs(self):
        """Check remove_outputs with names, expressions, indices, and masks"""

        cct = Circuit("""
        V1 1 0
        R1 1 2
        C1 2 0""")
        ss = cct.ss

        # Original outputs are v_1(t), v_2(t), i_V1(t), i_R1(t), i_C1(t).
        ss_names = ss.remove_outputs(['v_1(t)', 'i_V1(t)', 'i_C1(t)'])
        self.assertEqual(ss_names.Ny, 2, "Ny after removing by name")
        self.assertEqual(ss_names.A, ss.A, "A preserved")
        self.assertEqual(ss_names.B, ss.B, "B preserved")
        self.assertEqual(ss_names.C, ss.C[[1, 3], :], "C sliced")
        self.assertEqual(ss_names.D, ss.D[[1, 3], :], "D sliced")
        self.assertEqual2(expr(ss_names.y[0]), expr('v_2(t)'), "y[0]")
        self.assertEqual2(expr(ss_names.y[1]), expr('i_R1(t)'), "y[1]")
        # Confirm y remains a TimeDomainMatrix supporting Laplace transforms.
        self.assertEqual(ss_names.Y.shape, (2, 1), "Y shape")
        # Confirm original StateSpace is unchanged.
        self.assertEqual(ss.Ny, 5, "original Ny unchanged")

        ss_exprs = ss.remove_outputs([expr('v_1(t)'), expr('i_V1(t)'), expr('i_C1(t)')])
        self.assertEqual(ss_exprs.C, ss_names.C, "C matches for expr input")
        self.assertEqual(ss_exprs.D, ss_names.D, "D matches for expr input")
        self.assertEqual(ss_exprs.y, ss_names.y, "y matches for expr input")

        ss_idx = ss.remove_outputs([0, 2, -1])
        self.assertEqual(ss_idx.C, ss_names.C, "C matches for index input")
        self.assertEqual(ss_idx.D, ss_names.D, "D matches for index input")
        self.assertEqual(ss_idx.y, ss_names.y, "y matches for index input")

        mask = np.array([True, False, True, False, True])
        ss_mask = ss.remove_outputs(mask)
        self.assertEqual(ss_mask.C, ss_names.C, "C matches for bool mask")
        self.assertEqual(ss_mask.D, ss_names.D, "D matches for bool mask")
        self.assertEqual(ss_mask.y, ss_names.y, "y matches for bool mask")

        ss_empty = ss.remove_outputs([])
        self.assertEqual(ss_empty.Ny, 5, "empty removal keeps all outputs")
        self.assertEqual(ss_empty.y, ss.y, "empty removal keeps y")

        ss_none = ss.remove_outputs([True] * ss.Ny)
        self.assertEqual(ss_none.Ny, 0, "all outputs removed")
        self.assertEqual(ss_none.C.shape, (0, ss.Nx), "empty C shape")
        self.assertEqual(ss_none.D.shape, (0, ss.Nu), "empty D shape")
        self.assertEqual(ss_none.y.shape, (0, 1), "empty y shape")

        # Also works when _y is None and for DTStateSpace.
        dtss = DTStateSpace([[0, 1], [1, 1]], [[1], [1]],
                            [[1, 2], [3, 4], [5, 6]], [[1], [2], [3]])
        dtss_idx = dtss.remove_outputs([0, 2])
        self.assertIsInstance(dtss_idx, DTStateSpace, "preserves subclass")
        self.assertIsNone(dtss_idx._y, "keeps _y None for index removal")
        self.assertEqual(dtss_idx.C, dtss.C[[1], :], "DT C sliced")
        self.assertEqual(dtss_idx.D, dtss.D[[1], :], "DT D sliced")
        dtss_named = dtss.remove_outputs(['y_0(n)', 'y_2(n)'])
        self.assertEqual2(expr(dtss_named.y[0]), expr('y_1(n)'), "DT named y[0]")
        self.assertEqual(dtss_named.Y.shape, (1, 1), "DT Y shape")

        with self.assertRaises(TypeError):
            ss.remove_outputs('v_1(t)')
        with self.assertRaises(ValueError):
            ss.remove_outputs(['no_such_output(t)'])
        with self.assertRaises(ValueError):
            ss.remove_outputs([True, False])
        with self.assertRaises(ValueError):
            ss.remove_outputs([True, 1])
        with self.assertRaises(IndexError):
            ss.remove_outputs([99])
        with self.assertRaises(IndexError):
            ss.remove_outputs([-99])
