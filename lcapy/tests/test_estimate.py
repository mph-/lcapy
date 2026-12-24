from lcapy import *
from numpy import arange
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

            assert abs(result.rmse) < 1e-6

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
            assert abs(result.rmse) < 1e-6
