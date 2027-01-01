from lcapy import *
import unittest
import numpy as np


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_DFT(self):

        self.assertEqual(nexpr('delta(n)').DFT(), 1, "delta(n)")
        self.assertEqual(nexpr('2 * delta(n)').DFT(), 2, "2 * delta(n)")

        self.assertEqual(nexpr('1').DFT(), kexpr('N * delta(k)'), "1")
        self.assertEqual(nexpr('2').DFT(), kexpr('2 * N * delta(k)'), "2")

        self.assertEqual(nexpr('x(n)').DFT(), kexpr('X(k)'), "x(n)")
        self.assertEqual(nexpr('2 * x(n)').DFT(),
                         kexpr('2 * X(k)'), "2 * x(n)")
        self.assertEqual(nexpr('x(2 * n)').DFT(),
                         kexpr('X(k / 2) / 2'), "x(2 * n)")

        self.assertEqual(nexpr('delta(n - 1)').DFT(),
                         kexpr('exp(-j * 2 * pi * k / N)'), "delta(n - 1)")

        self.assertEqual(nexpr('2 * delta(n - 1)').DFT(),
                         kexpr('2 * exp(-j * 2 * pi * k / N)'), "2 * delta(n - 1)")

        self.assertEqual(nexpr('delta(n - 2)').DFT(),
                         kexpr('exp(-j * 2 * pi * 2 * k / N)'), "delta(n - 2)")

        # Temp. hack, ideally should get result 2 * N * delta(k + 1)
        self.assertEqual(nexpr('2 * exp(-j * 2 * pi * n / N)').DFT(),
                         kexpr('2 * N * delta(k + 1 - N)'), "2 * exp(-j * 2 * pi * n / N)")
        self.assertEqual(nexpr('x(n-1)').DFT(N=2),
                         kexpr('X(k)*exp(-j * pi * k)'), "x(n-1)")

    def test_IDFT(self):

        self.assertEqual(kexpr('X(k)').IDFT(), nexpr('x(n)'), "X(k)")
        self.assertEqual(kexpr(1).IDFT(), delta(n), "1")
        self.assertEqual(delta(k).IDFT(), nexpr('1 / N'), "delta(k)")

    def test_DFT_matrix(self):

        X1 = DFTmatrix(4)
        X2 = Matrix(((1, 1, 1, 1), (1, -j, -1, j),
                    (1, -1, 1, -1), (1, j, -1, -j)))
        X3 = IDFTmatrix(4).conj * 4

        self.assertEqual(X1, X2, "DFTmatrix(4)")
        self.assertEqual(X3, X2, "IDFTmatrix(4)")

    def test_DFT_root_of_unity(self):

        N = 8
        n = np.arange(N)
        bins = np.exp(-2j * np.pi * np.outer(n, n) / N)
        signals = (('(-1)**n', (-1.0)**n),
                   ('j**n', 1j**n),
                   ('(-j)**n', (-1j)**n),
                   ('(-2)**n', (-2.0)**n),
                   ('cos(pi * n)', np.cos(np.pi * n)),
                   ('3 + (-1)**n', 3 + (-1.0)**n),
                   ('(-1)**n * cos(pi * n / 2)',
                    (-1.0)**n * np.cos(np.pi * n / 2)))

        for string, x in signals:
            X = nexpr(string).DFT(N=N, evaluate=True)
            result = [complex(X.subs(k, i).expr) for i in range(N)]

            np.testing.assert_allclose(result, bins @ x, atol=1e-9,
                                       err_msg=string)

        x = kexpr('(-1)**k').IDFT(N=N, evaluate=True)
        result = [complex(x.subs(nexpr('n'), i).expr) for i in n]
        expected = bins.conj() @ (-1.0)**n / N
        np.testing.assert_allclose(result, expected, atol=1e-9)

    def test_DFT_root_of_unity_odd_N(self):

        N = 7
        n = np.arange(N)
        X = nexpr('(-1)**n').DFT(N=N, evaluate=True)
        result = [complex(X.subs(k, i).expr) for i in range(N)]
        expected = np.exp(-2j * np.pi * np.outer(n, n) / N) @ (-1.0)**n

        np.testing.assert_allclose(result, expected, atol=1e-9)

    def test_DFT_evaluate_impulse_bin(self):

        # Bin 0 has another value than the limit of the other bins.
        N = 8
        n = np.arange(N, dtype=float)

        for string, x in (('n', n), ('n**2', n**2), ('2 * n + 1', 2 * n + 1)):
            X = nexpr(string).DFT(N=N, evaluate=True)
            np.testing.assert_allclose(X.evaluate(n), np.fft.fft(x),
                                       atol=1e-9, err_msg=string)

        x = kexpr('k * exp(-j * 2 * pi * k / 8)').IDFT(N=N, evaluate=True)
        expected = np.fft.ifft(n * np.exp(-2j * np.pi * n / N))
        np.testing.assert_allclose(x.evaluate(n), expected, atol=1e-9)

    def test_DFT_negative_bins(self):
        """Check DFTs with a special case for a negative frequency"""

        N = symbol('N', integer=True, positive=True)
        n1 = np.arange(8)

        for string in ('n * exp(-j * 2 * pi * n / N)',
                       'n * exp(-j * 4 * pi * n / N)',
                       'n * cos(2 * pi * n / N)',
                       'n * sin(4 * pi * n / N)',
                       'n**2 * cos(2 * pi * n / N)'):
            x = nexpr(string)
            X = x.DFT(N=N).subs(N, 8)
            expected = np.fft.fft(x.subs(N, 8).evaluate(n1))
            np.testing.assert_allclose(X.evaluate(n1), expected, atol=1e-9,
                                       err_msg=string)

    def test_IDFT_excluded_bin(self):

        # The bin where the denominator is zero has its own value.
        N = 8
        n = np.arange(N, dtype=float)
        step = n >= 2
        q = np.exp(2j * np.pi * n / N)

        for string, x in (('n * u(n - 2)', n * step),
                          ('n**2 * u(n - 2)', n**2 * step),
                          ('n * exp(j * 2 * pi * n / 8) * u(n - 2)',
                           n * q * step)):
            y = nexpr(string).DFT(N=N).IDFT(N=N)
            np.testing.assert_allclose(y.evaluate(n), x, atol=1e-9,
                                       err_msg=string)

        X = kexpr('(3 + exp(-j * 2 * pi * k / 8))'
                  ' / (1 - exp(-j * 2 * pi * k / 8)) * (1 - delta(k))')
        expected = np.zeros(N, dtype=complex)
        expected[1:] = (3 + q[1:].conj()) / (1 - q[1:].conj())
        np.testing.assert_allclose(X.IDFT(N=N).evaluate(n),
                                   np.fft.ifft(expected), atol=1e-9)

        x = nexpr('(3 + exp(j * 2 * pi * n / 8))'
                  ' / (1 - exp(j * 2 * pi * n / 8)) * (1 - delta(n))')
        np.testing.assert_allclose(x.DFT(N=N).evaluate(n),
                                   np.fft.fft(expected.conj()), atol=1e-9)
