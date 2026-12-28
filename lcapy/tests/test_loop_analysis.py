from lcapy import *
import unittest

# Note, different invocations can produce different results.  Networkx
# uses unordered sets to find loops and thus the basis loops are not
# deterministic.  The workaround is to consider all possible
# solutions.


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_loop1(self):

        a = Circuit("""
        V 1 0 {v(t)}
        R 1 0""")

        la = a.loop_analysis()

        la_eqs = la.mesh_equations()
        loops = la.loops_by_cpt_name()

        key = list(la_eqs.keys())[0]
        eq = la_eqs[key]

        self.assertEqual(len(loops), 1, 'num loops')
        self.assertEqual(la.num_loops, 1, 'num loops')

        loop = loops[0]

        ans1 = voltage('v(t) - R * i_1(t)')
        ans2 = voltage('-v(t) - R * i_1(t)')

        if eq.lhs != ans1 and eq.lhs != ans2:
            self.assertEqual(eq.lhs, ans1,
                             'mesh_equations()[0].lhs ' + str(loop))

        self.assertEqual(eq.rhs, voltage(0),
                         'mesh_equations()[0].rhs ' + str(loop))

    def test_loop2(self):

        a = Circuit("""
        V1 1 0 {v1(t)}
        V2 1 2 {v2(t)}
        R 2 0""")

        la = a.loop_analysis()

        la_eqs = la.mesh_equations()
        loops = la.loops_by_cpt_name()

        key = list(la_eqs.keys())[0]
        eq = la_eqs[key]

        self.assertEqual(len(loops), 1, 'num loops')

        loop = loops[0]

        ans1 = voltage('-v1(t) + v2(t) - R * i_1(t)')
        ans2 = voltage('v1(t) - v2(t) - R * i_1(t)')

        if eq.lhs != ans1 and eq.lhs != ans2:
            self.assertEqual(eq.lhs, ans1,
                             'mesh_equations()[0].lhs')

        self.assertEqual(eq.rhs, voltage(0), 'mesh_equations()[0].rhs')

    def test_loop3(self):

        a = Circuit("""
        V 1 0 {v(t)}; down
        R1 1 2; right
        R2 2 3; right
        R3 3 0_3; down
        W 0 0_3; right
        W 3 3_a; right
        R4 3_a 0_4; down
        W 0_3 0_4; right""")

        la = a.loop_analysis()

        la_eqs = la.mesh_equations()
        la_currents = la.mesh_currents()
        loops = la.loops_by_cpt_name()

        self.assertEqual(len(loops), 2, 'num_loops')

        for loop, current in zip(loops, la_currents):
            eq = la_eqs[current]

            if loop == ['R2', 'R1', 'V', 'R3']:

                # The currents may be swapped and their directions may
                # be swapped.

                ans1 = voltage('-R1*i_1(t) - R2*i_1(t) - R3*(i_1(t) - i_2(t)) + v(t)')
                ans2 = voltage('-R1*i_2(t) - R2*i_2(t) - R3*(i_2(t) - i_1(t)) - v(t)')
                if eq.lhs != ans1 and eq.lhs != ans2:
                    self.assertEqual(eq.lhs, ans1,
                                     'mesh_equations()[0].lhs')

            elif loop == ['R3', 'V', 'R1', 'R2']:

                # The currents may be swapped and their directions may
                # be swapped.

                ans1 = voltage('-R1*i_1(t) - R2*i_1(t) - R3*(i_1(t) - i_2(t)) - v(t)')
                ans2 = voltage('-R1*i_2(t) - R2*i_2(t) - R3*(i_2(t) - i_1(t)) + v(t)')
                if eq.lhs != ans1 and eq.lhs != ans2:
                    self.assertEqual(eq.lhs, ans1,
                                     'mesh_equations()[0].lhs')
            elif loop == ['R2', 'R1', 'V', 'R4']:

                ans1 = voltage('-R1*i_2(t) - R2*i_2(t) - R4*(-i_1(t) + i_2(t)) - v(t)')
                ans2 = voltage('-R1*i_2(t) - R2*i_2(t) - R4*(-i_1(t) + i_2(t)) + v(t)')
                if eq.lhs != ans1 and eq.lhs != -ans2:
                    self.assertEqual(eq.lhs, ans1,
                                     'mesh_equations()[0].lhs')

            elif loop == ['R3', 'R4']:
                ans1 = voltage('-R3*(-i_1(t) + i_2(t)) - R4*(i_2(t))')
                ans2 = -ans1
                if eq.lhs != ans1 and eq.lhs != ans2:
                    self.assertEqual(eq.lhs, ans1,
                                     'mesh_equations()[0].lhs')

            else:
                raise ValueError('Unexpected loop %s' % loop)

        self.assertEqual(eq.rhs, voltage(0), 'mesh_equations()[0].rhs')

    def branch_current(self, la, name):
        """Return current for the named branch by solving the matrix
        equations."""

        result = 0
        for loop, mesh_current in zip(la.loops(), la.A.LUsolve(la.b)):
            if not loop.has_cpt_name(name):
                continue
            # The mesh currents flow against the direction of the loops.
            if loop.edge_by_cpt_name(name).is_flipped:
                result += mesh_current
            else:
                result -= mesh_current
        return current(result)

    def test_loop_dummy_wire(self):
        """The last branch of a loop can be a dummy wire."""

        a = Circuit("""
        V1 0 1 10
        R1 0 1 2
        R2 0 1 5""")

        la = a.loop_analysis()

        self.assertEqual(la.num_loops, 2, 'num loops')
        self.assertEqual(self.branch_current(la, 'V1'), current(-7), 'V1.I')
        self.assertEqual(self.branch_current(la, 'R1'), current(5), 'R1.I')
        self.assertEqual(self.branch_current(la, 'R2'), current(2), 'R2.I')

    def test_loop_shorted(self):
        """Each shorted component has its own loop."""

        a = Circuit("""
        V1 1 0 10
        R1 1 2 5
        R2 2 0 1
        R3 2 0 2
        R4 0 2 3
        W 2 0""")

        la = a.loop_analysis()

        self.assertEqual(la.num_loops, 4, 'num loops')
        self.assertEqual(self.branch_current(la, 'R1'), current(2), 'R1.I')
        for name in ('R2', 'R3', 'R4'):
            self.assertEqual(len(la.loops_with_cpt_name(name)), 1, name)
            self.assertEqual(self.branch_current(la, name), current(0),
                             name + '.I')

    def test_loop_signs(self):
        """An equation should not be replaced by False if all its terms have
        the same sign."""

        for nodes in ('1 0', '0 1'):

            a = Circuit("""
            V1 %s 10
            R1 1 0 2""" % nodes)

            eqs = a.loop_analysis().mesh_equations()
            self.assertNotIn('False', str(eqs), 'V1 ' + nodes)

    def test_loop_transformer(self):

        a = Circuit("""
        V1 1 0 10
        R1 1 2 5
        TF1 3 0 2 0 2
        R2 3 0 8""")

        la = a.loop_analysis()

        self.assertEqual(la.num_loops, 2, 'num loops')
        self.assertEqual(len(la.mesh_equations()), 3, 'num equations')
        self.assertEqual(la.unknowns[2], voltage('V_TF1p'), 'unknowns[2]')

        # From the primary, R2 looks like 8 / 2**2 = 2 ohms.
        Ip = current('10 / 7')
        self.assertEqual(self.branch_current(la, 'R1'), Ip, 'R1.I')
        self.assertEqual(self.branch_current(la, 'TF1_in_'), Ip, 'TF1 Ip')
        self.assertEqual(self.branch_current(la, 'TF1_out_'), -Ip / 2, 'TF1 Is')
        self.assertEqual(self.branch_current(la, 'R2'), Ip / 2, 'R2.I')
        self.assertEqual(voltage(la.A.LUsolve(la.b)[2]), voltage('20 / 7'),
                         'TF1 Vp')

    def test_loop_transformers(self):
        """Compare with modified nodal analysis."""

        # TF1 is an autotransformer with a negative number of turns.
        a = Circuit("""
        V1 1 0 10
        R1 1 2 5
        TF1 3 0 2 3 -2 3
        R2 0 3 8
        TF2 4 0 3 0 4
        R3 4 0 3
        R4 0 4 6""")

        la = a.loop_analysis()

        self.assertEqual(la.num_loops, 5, 'num loops')
        self.assertEqual(len(la.unknowns), 7, 'num unknowns')

        for name in ('V1', 'R1', 'R2', 'R3', 'R4'):
            self.assertEqual(self.branch_current(la, name), a[name].I.dc,
                             name + '.I')

    def test_loop_transformer_shorted(self):
        """The primary is a short if there is a wire across the secondary.
        The order of the components should not matter."""

        for cpts in (('R2 3 0 8', 'TF1 3 0 2 0 2'),
                     ('TF1 3 0 2 0 2', 'R2 3 0 8'),
                     ('TF2 0 3 4 0 5', 'TF1 3 0 2 4 2', 'R2 2 4 8')):

            a = Circuit("""
            V1 1 0 10
            R1 1 2 5
            W 3 0
            """ + '\n'.join(cpts))

            la = a.loop_analysis()

            self.assertEqual(self.branch_current(la, 'R1'), current(2),
                             'R1.I ' + str(cpts))
            self.assertEqual(self.branch_current(la, 'R2'), current(0),
                             'R2.I ' + str(cpts))
            self.assertEqual(self.branch_current(la, 'TF1_out_'), current(-1),
                             'TF1 Is ' + str(cpts))

    def test_loop_transformer_laplace(self):
        """This has an isolated secondary, see issue #154."""

        a = Circuit("""
        Vs 0 1
        TF1 0 1 2 3 {1}
        R1 2 3 1""")

        la = a.laplace().mesh_analysis()

        Vp = voltage('V_TF1p(s)')
        self.assertIn(Vp, la.mesh_equations(), 'TF1 equation')
        self.assertEqual(la.unknowns[2], Vp, 'unknowns[2]')
        self.assertEqual(voltage(la.A.LUsolve(la.b)[2]), voltage('Vs / s'),
                         'TF1 Vp')
        self.assertEqual(self.branch_current(la, 'R1'), current('Vs / s'),
                         'R1.I')

    def test_loop_twoport(self):

        a = Circuit("""
        V1 1 0 10
        TP1 2 0 1 0 Z 1 2 3 4
        R1 2 0 5""")

        self.assertRaises(ValueError, a.loop_analysis)
