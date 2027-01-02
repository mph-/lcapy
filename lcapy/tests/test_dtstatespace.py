from lcapy import *
import numpy as np
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy discrete-time state space analysis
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

    def test_state_transition_matrix(self):

        for A in ([['1/2']], [[0]], [[0, 1], ['-1/6', '5/6']],
                  [[1, 1], [0, 1]], [[0, 1], [0, 0]]):
            Nx = len(A)
            ss = DTStateSpace(A, [1] * Nx, [[1] * Nx], [0])

            # phi(n) = A**n
            for m in range(5):
                self.assertEqual(ss.phi.subs(n, m).sympy, ss.A.sympy**m,
                                 "phi(%d) for A=%s" % (m, A))

    def test_response(self):

        A = [[0, 1], ['-1/6', '5/6']]
        B = [0, 1]
        C = [[1, 2]]
        D = [3]
        x0 = [2, -1]

        ss = DTStateSpace(A, B, C, D, u=DiscreteTimeDomainMatrix([u(n)]))

        yi = ss.zero_input_response(x0)[0]
        y = ss.response(x0=x0)[0]

        # Compare with x[n + 1] = A x[n] + B u[n], y[n] = C x[n] + D u[n]
        xi = Matrix(x0)
        x = Matrix(x0)
        for m in range(5):
            self.assertEqual(yi.subs(n, m), (ss.C * xi)[0],
                             "zero input response at n=%d" % m)
            self.assertEqual(y.subs(n, m), (ss.C * x + ss.D)[0],
                             "response at n=%d" % m)
            xi = ss.A * xi
            x = ss.A * x + ss.B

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

    def test_is_stable(self):

        def is_stable(A):
            Nx = len(A)
            return DTStateSpace(A, [1] * Nx, [[1] * Nx], [0]).is_stable

        # The eigenvalues need to be inside the unit circle.
        self.assertEqual(is_stable([['1/2']]), True, "eigenvalue 1/2")
        self.assertEqual(is_stable([['-1/2']]), True, "eigenvalue -1/2")
        self.assertEqual(is_stable([[2]]), False, "eigenvalue 2")
        self.assertEqual(is_stable([[-2]]), False, "eigenvalue -2")
        self.assertEqual(is_stable([[1]]), False, "eigenvalue 1")
        self.assertEqual(is_stable([[-1]]), False, "eigenvalue -1")
        self.assertEqual(is_stable([[0, 1], ['-1/2', 1]]), True,
                         "eigenvalues (1 +/- j) / 2")
        self.assertEqual(is_stable([[0, 1], [-2, -2]]), False,
                         "eigenvalues -1 +/- j")
        self.assertEqual(is_stable([['a']]), None, "symbolic")

        # The bilinear transform maps the left half-plane to the
        # interior of the unit circle.
        ss = StateSpace([[-1]], [1], [[1]], [0]).discretize()
        self.assertEqual(ss.subs(dt, 0.1).is_stable, True, "discretize")

    def test_gramians(self):

        A = np.array([[0.5, 0.1], [0, -0.25]])
        B = np.array([[1], [2]])
        C = np.array([[1, 1]])

        ss = DTStateSpace(A.tolist(), B.tolist(), C.tolist(), [0])

        # Wc = sum_n A^n B B^T (A^T)^n, Wo = sum_n (A^T)^n C^T C A^n
        Wc = np.zeros((2, 2))
        Wo = np.zeros((2, 2))
        An = np.eye(2)
        for m in range(100):
            Wc += An @ B @ B.T @ An.T
            Wo += An.T @ C.T @ C @ An
            An = An @ A

        self.assertEqual(np.allclose(ss.Wc.numpy, Wc), True, "Wc")
        self.assertEqual(np.allclose(ss.Wo.numpy, Wo), True, "Wo")

        # The Hankel singular values are the square roots of the
        # eigenvalues of Wc @ Wo.
        h = np.sqrt(np.linalg.eigvals(Wc @ Wo))

        ssb = ss.balance()
        self.assertEqual(np.allclose(ssb.Wo.numpy, ssb.Wc.numpy), True,
                         "Wo==Wc")
        self.assertEqual(np.allclose(ssb.Wc.numpy,
                                     np.diag(np.diag(ssb.Wc.numpy))), True,
                         "Wc diagonal")
        self.assertEqual(np.allclose(sorted(np.diag(ssb.Wc.numpy)),
                                     sorted(h)), True,
                         "Hankel singular values")

    def test_state_transfer(self):

        ss = DTStateSpace(((0, 1), (1, 1)), (1, 1), ((1, 2),), [1])

        umin = ss.minimum_energy_input(2, [5, 7], [0, 0])
        self.assertEqual(umin, Matrix([2, 3]), "minimum_energy_input")

        umin = ss.minimum_energy(2, [5, 7], [0, 0])
        self.assertEqual(umin, 13, "minimum_energy")

        xfinal = ss.state_transfer([[2], [3]], x0=[0, 0])
        self.assertEqual(xfinal, Matrix([5, 7]), "state_transfer")

    def test_minimum_energy_reaches_state(self):

        x0 = [1, 0]
        xfinal = [5, 7]

        for B, D in (((1, 1), [1]), (((1, 0), (1, 2)), ((0, 0),))):
            ss = DTStateSpace(((0, 1), (1, 1)), B, ((1, 2),), D)

            for steps in (2, 3):
                u = ss.minimum_energy_input(steps, xfinal, x0)
                self.assertEqual(u.shape, (steps, ss.Nu), "shape")

                x = Matrix(x0)
                for m in range(steps):
                    x = ss.A * x + ss.B * u[m, :].T
                self.assertEqual(x, Matrix(xfinal), "minimum_energy_input")

                self.assertEqual(ss.state_transfer(u, x0), Matrix(xfinal),
                                 "state_transfer")
                self.assertEqual(ss.minimum_energy(steps, xfinal, x0),
                                 sum(v**2 for v in u), "minimum_energy")
