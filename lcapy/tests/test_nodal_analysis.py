from lcapy import *
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_nodal(self):

        a = Circuit("""
        V 1 0 {v(t)}
        R1 1 2
        L 2 3
        R2 3 0_3
        W 0 0_3
        W 3 3_a
        C 3_a 0_4
        W 0_3 0_4""")

        na = a.nodal_analysis()

        na_eqs = na.nodal_equations()

        self.assertEqual(na_eqs[1].lhs, expr('v1(t)'),
                         'nodal_equations()[1].lhs')
        self.assertEqual(na_eqs[1].rhs, expr('v(t)'),
                         'nodal_equations()[1].rhs')

    def check_solution(self, na, expected):
        """Check node voltages that satisfy the nodal equations."""

        result = na.A.inv() * na.b
        for m, voltage in enumerate(expected):
            self.assertEqual(expr(result[m]), expr(voltage),
                             'V%d for %s' % (m + 1, na.cct))

    def test_nodal_current_source(self):

        # The current is injected into the positive node.
        a = Circuit("""
        I1 1 0 {i(t)}
        R1 1 0 R1""")

        na_eqs = a.nodal_analysis().nodal_equations()
        self.assertEqual(na_eqs[1].lhs, current('v1(t) / R1 - i(t)'),
                         'positive node')

        a = Circuit("""
        I1 0 1 {i(t)}
        R1 1 0 R1""")

        na_eqs = a.nodal_analysis().nodal_equations()
        self.assertEqual(na_eqs[1].lhs, current('v1(t) / R1 + i(t)'),
                         'negative node')

        # 3 A flows through R1 to ground and back through R2.
        a = Circuit("""
        I1 1 2 dc 3
        R1 1 0 2
        R2 2 0 5""")
        self.check_solution(a.dc().nodal_analysis(), (6, -15))

        # With V1 = 1 / s and KCL: 2 * V2 - V1 = 1 / s; V3 = -1 / s
        a = Circuit("""
        V1 1 0 {u(t)}
        R1 1 2 1
        R2 2 0 1
        R3 3 0 1
        I1 2 3 {u(t)}""")
        self.check_solution(a.laplace().nodal_analysis(),
                            ('1 / s', '1 / s', '-1 / s'))

    def test_nodal_initial_conditions(self):

        # The component orientation determines the polarity of the
        # initial condition.

        # v2(t) = 1 + (v2(0) - 1) * exp(-t)
        for cpt, v0 in (('C1 2 0 1 5', 5), ('C1 0 2 1 5', -5)):
            a = Circuit("""
            V1 1 0 {u(t)}
            R1 1 2 1
            %s""" % cpt)
            self.check_solution(a.laplace().nodal_analysis(),
                                ('1 / s',
                                 '1 / s + (%d - 1) / (s + 1)' % v0))

        # v2(t) = 1 + (i(0) - 1) * exp(-t / 3) where i flows from 1 to 2
        for cpt, i0 in (('L1 1 2 3 5', 5), ('L1 2 1 3 5', -5)):
            a = Circuit("""
            V1 1 0 {u(t)}
            %s
            R1 2 0 1""" % cpt)
            self.check_solution(a.laplace().nodal_analysis(),
                                ('1 / s',
                                 '1 / s + (%d - 1) / (s + 1 / 3)' % i0))

    def test_nodal_changed_circuit(self):

        a = Circuit("""
        V1 1 0 5
        R1 1 2 1""")
        self.assertEqual(a.kind, 'dc')
        self.assertEqual(a.capacitors, [])

        # Now have an initial value problem.
        # v2(t) = 5 + (2 - 5) * exp(-t)
        a.add('C1 2 0 1 2')
        self.assertEqual(a.kind, 'laplace')
        self.assertEqual(a.capacitors, ['C1'])
        self.check_solution(a.nodal_analysis(),
                            ('5 / s', '5 / s - 3 / (s + 1)'))

        a.remove('C1')
        a.add('I1 2 0 {u(t)}')
        self.assertEqual(a.kind, 'time')
        na_eqs = a.nodal_analysis().nodal_equations()
        self.assertEqual(na_eqs[2].lhs, expr('v2(t) - v1(t) - u(t)'))

        # An explicit kind is kept.
        b = a.laplace()
        b.add('R2 2 0 1')
        self.assertEqual(b.kind, 'laplace')
