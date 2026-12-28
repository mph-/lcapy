from lcapy import *
from unittest.mock import patch
from numpy import arange, sqrt
from scipy.optimize import curve_fit
import unittest


class LcapyTester(unittest.TestCase):
    """Unit tests for lcapy"""

    def test_estimate1(self):

        e = expr('a * exp(-t  / tau) * u(t)')

        tv = arange(10)

        params = {'a': 1, 'tau': 10}

        vv = e.subs(params).evaluate(tv)

        eparams = e.estimate(tv, vv, method='trf',
                             ranges={'a': (0, 10), 'tau': (1, 20)}).params

        assert abs(params['a'] - eparams['a']) < 1e-6 and \
            abs(params['tau'] - eparams['tau']) < 1e-6

        eparams = e.estimate(tv, vv, method='Nelder-Mead',
                             ranges={'a': (0, 10), 'tau': (1, 20)}).params

        assert abs(params['a'] - eparams['a']) < 1e-5 and \
            abs(params['tau'] - eparams['tau']) < 1e-4

        eparams = e.estimate(tv, vv, method='brute',
                             ranges={'a': (0, 10), 'tau': (1, 20)}).params

        assert abs(params['a'] - eparams['a']) < 1e-5 and \
            abs(params['tau'] - eparams['tau']) < 1e-4

    def test_estimate_minimize_rmse(self):

        e = expr('a * exp(-t  / tau) * u(t)')

        tv = arange(10)

        vv = e.subs({'a': 1, 'tau': 10}).evaluate(tv)

        for method in ('Nelder-Mead', 'Powell'):
            result = e.estimate(tv, vv, method=method,
                                ranges={'a': (0, 10), 'tau': (1, 20)})

            assert abs(result.rmse) < 1e-4

    def test_estimate_minimize_complex(self):

        e = expr('a / (1 + j * 2 * pi * f * tau)')

        fv = arange(10) / 5

        params = {'a': 1, 'tau': 0.5}

        vv = e.subs(params).evaluate(fv)

        for method in ('Nelder-Mead', 'Powell'):
            result = e.estimate(fv, vv, method=method,
                                ranges={'a': (0, 5), 'tau': (0.1, 2)})

            assert abs(params['a'] - result.params['a']) < 1e-3
            assert abs(params['tau'] - result.params['tau']) < 1e-3
            assert abs(result.rmse) < 1e-4

    def test_estimate_rmse(self):

        t1 = expr('a * exp(-t  / tau) * u(t)')
        f1 = expr('a / (1 + j * 2 * pi * f * tau)')

        params = {'a': 1, 'tau': 5}
        error = arange(20) % 4 / 10

        for e, xv in ((t1, arange(20)), (f1, arange(20) / 100)):

            yv = e.subs(params).evaluate(xv) + error

            for method in ('trf', 'brute', 'Nelder-Mead', 'Powell'):
                result = e.estimate(xv, yv, method=method,
                                    ranges={'a': (0, 5), 'tau': (1, 20)})

                rmse = sqrt((abs(yv - result(xv))**2).mean())
                assert rmse > 0.05
                assert abs(result.rmse - rmse) < 1e-9

    def test_estimate_options(self):

        e = expr('(x - a)**2 + b', var='x')
        xv = arange(10) / 10
        yv = e.subs({'a': 0.33, 'b': 1}).evaluate(xv)

        # Without the final search, these are points of the grid.
        for Ns, a in ((3, 0.5), (5, 0.25), (11, 0.3)):
            result = e.estimate(xv, yv, method='brute', Ns=Ns, finish=None,
                                ranges={'a': (0, 1), 'b': (0, 2)})
            assert abs(result.params['a'] - a) < 1e-9

        for method in ('trf', 'dogbox'):
            with patch('lcapy.fitter.curve_fit', wraps=curve_fit) as mock:
                result = e.estimate(xv, yv, method=method,
                                    ranges={'a': (0, 1), 'b': (0, 2)})
            assert mock.call_args.kwargs['method'] == method
            assert abs(result.params['a'] - 0.33) < 1e-4
