from lcapy import *
from lcapy.current import current_sign

import unittest
import sympy as sym
import os


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy circuits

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

    def test_RC1(self):
        """Check RC network

        """
        a = Circuit()
        a.add('R1 1 2')
        a.add('C1 2 0')

        self.assertEqual(a.is_time_domain, False, "is_time_domain")
        self.assertEqual2(a.impedance(1, 2), R(
            'R1').impedance, "Z incorrect for R1.")
        self.assertEqual2(a.impedance(2, 0), C(
            'C1').impedance, "Z incorrect for C1.")
        self.assertEqual2(
            a.impedance(1, 0), (R('R1') + C('C1')).impedance, "Z incorrect for R1 + C1.")

        self.assertEqual2(a.admittance(1, 2), R('R1').Y, "Y incorrect for R1.")
        self.assertEqual2(a.admittance(2, 0), C('C1').Y, "Y incorrect for C1.")
        self.assertEqual2(
            a.admittance(1, 0), (R('R1') + C('C1')).Y, "Y incorrect for R1 + C1.")
        self.assertEqual2(a.Isc(1, 0), I(0).Isc, "Isc incorrect")

        self.assertEqual(a.R1.Z, impedance('R1'), "Z incorrect")
        self.assertEqual(a.R1.R, impedance('R1'), "R incorrect")
        self.assertEqual(a.R1.X, 0, "X incorrect")
        self.assertEqual(a.C1.Y, admittance('s * C1'), "Y incorrect")
        self.assertEqual(a.C1.G, 0, "G incorrect")
        # Since there are no sources, the admittance is in the s-domain
        # self.assertEqual(a.ac().C1.B, admittance('-omega * C1'), "B incorrect")

    def test_voltage_divider(self):
        """Check voltage divider

        """
        a = Circuit("""
V 1 0
R1 1 2
R2 2 0""")

        self.assertEqual2(a.V.v, voltage('V'), "Voltage across V")
        self.assertEqual2(a.R1.v, voltage('V * R1 / (R1 + R2)'), "Voltage across R1")
        self.assertEqual2(a.R2.v, voltage('V * R2 / (R1 + R2)'), "Voltage across R2")
        self.assertEqual2(a.V.i, current('-V / (R1 + R2)'), "Current through V")
        self.assertEqual2(a.R1.i, current('V / (R1 + R2)'), "Current through R1V")
        self.assertEqual2(a.R2.i, current('V / (R1 + R2)'), "Current through R2V")
        self.assertEqual2(a.V.p, expr('-V ** 2 / (R1 + R2)'), "Power for V")
        self.assertEqual2(a.R1.p + a.R2.p, expr('V ** 2 / (R1 + R2)'), "Power for R1 and R2")


    def test_VRC1(self):
        """Check VRC circuit

        """
        a = Circuit()
        a.add('V1 1 0 {V1 / s}')
        a.add('R1 1 2')
        a.add('C1 2 0')

        # Note, V1 acts as a short-circuit for the impedance/admittance
        self.assertEqual2(
            a.impedance(1, 2), (R('R1') | C('C1')).Z, "Z incorrect across R1")
        self.assertEqual2(
            a.impedance(2, 0), (R('R1') | C('C1')).Z, "Z incorrect across C1")
        self.assertEqual2(a.impedance(1, 0), R(0).Z, "Z incorrect across V1")

        self.assertEqual2(
            a.admittance(1, 2), (R('R1') | C('C1')).Y, "Y incorrect across R1")
        self.assertEqual2(
            a.admittance(2, 0), (R('R1') | C('C1')).Y, "Y incorrect across C1")
        # This has a non-invertible A matrix.
        # self.assertEqual2(a.admittance(1, 0), R(0).Y, "Y incorrect across V1")

        self.assertEqual2(a.Voc(1, 0).transient_laplace, V('V1 / s').Voc.transient_laplace,
                          "Voc incorrect across V1")
        self.assertEqual(a.is_IVP, False, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, False, "AC incorrect")

    def test_VRL1(self):
        """Check VRL circuit

        """
        a = Circuit()
        a.add('V1 1 0 {V1 / s}')
        a.add('R1 1 2')
        a.add('L1 2 0 L1 0')

        # This currently fails due to two symbols of the same name
        # having different assumptions.

        # Note, V1 acts as a short-circuit for the impedance/admittance
        self.assertEqual2(
            a.thevenin(1, 2).Voc, a.Voc(1, 2), "incorrect thevenin voltage")
        self.assertEqual2(
            a.thevenin(1, 2).Z, a.impedance(1, 2), "incorrect thevenin impedance")
        self.assertEqual2(
            a.norton(1, 2).Isc, a.Isc(1, 2), "incorrect norton current")
        self.assertEqual2(
            a.norton(1, 2).Y, a.admittance(1, 2), "incorrect norton admittance")
        self.assertEqual2(
            a.impedance(1, 2), (R('R1') | L('L1')).Z, "Z incorrect across R1")
        self.assertEqual2(
            a.impedance(2, 0), (R('R1') | L('L1')).Z, "Z incorrect across L1")
        self.assertEqual2(a.impedance(1, 0), R(0).Z, "Z incorrect across V1")

        self.assertEqual2(
            a.admittance(1, 2), (R('R1') | L('L1')).Y, "Y incorrect across R1")
        self.assertEqual2(
            a.admittance(2, 0), (R('R1') | L('L1')).Y, "Y incorrect across L1")
        # This has a non-invertible A matrix.
        # self.assertEqual2(a.admittance(1, 0), R(0).Y, "Y incorrect across V1")

        self.assertEqual2(a.Voc(1, 0), V('V1' / s).Voc,
                          "Voc incorrect across V1")
        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, False, "AC incorrect")

    def test_IR1(self):
        """Check IR circuit

        """
        a = Circuit()
        a.add('I1 1 0 2')
        a.add('R1 1 0 1')

        self.assertEqual2(a.R1.V, V(2).Voc, "Incorrect voltage")

        self.assertEqual2(a[1].V, V(2).Voc, "Incorrect node voltage")

    def test_VCVS1(self):
        """Check VCVS

        """
        a = Circuit()
        a.add('V1 1 0 2')
        a.add('R1 1 0 1')
        a.add('E1 2 0 1 0 3')
        a.add('R2 2 0 1')

        self.assertEqual(a.is_time_domain, True, "is_time_domain")
        self.assertEqual2(a.R2.V, V(6).Voc, "Incorrect voltage")

    def test_VCCS1(self):
        """Check VCCS

        """
        a = Circuit()
        a.add('V1 1 0 2')
        a.add('R1 1 0 1')
        a.add('G1 2 0 1 0 3')
        a.add('R2 2 0 1')

        self.assertEqual2(a.R2.V, V(6).Voc, "Incorrect voltage")

    def test_CCCS1(self):
        """Check CCCS

        """
        a = Circuit()
        a.add('V1 1 0 10')
        a.add('R1 1 2 2')
        a.add('V2 2 0 0')
        a.add('F1 3 0 V2 2')
        a.add('R2 3 0 1')

        self.assertEqual2(a.R2.V, V(-10).Voc, "Incorrect voltage")

    def test_CCVS1(self):
        """Check CCVS

        """
        a = Circuit()
        a.add('V1 1 0 10')
        a.add('R1 1 2 2')
        a.add('V2 2 0 0')
        a.add('H1 3 0 V2 2')
        a.add('R2 3 0 1')

        self.assertEqual2(a.R2.V, V(10).Voc, "Incorrect voltage")

    def test_CCVS2(self):
        """Check CCVS

        """
        a = Circuit()
        a.add('H1 1 0 H1 -4')
        t = a.thevenin(1, 0)
        self.assertEqual(t.V, 0, "Incorrect Thevenin voltage")
        self.assertEqual(t.Z, impedance(-4), "Incorrect Thevenin impedance")
        self.assertEqual(a.H1.Voc, 0, "Incorrect cpt voltage")
        self.assertEqual(a.H1.Z, 0, "Incorrect cpt impedance")

    def test_V1(self):
        """Test V1"""

        a = Circuit()
        a.add('V1 1 0 10')

        self.assertEqual(a.V1.V.dc, voltage(10), "Incorrect voltage")

    def test_VRL1_dc(self):
        """Check VRL circuit at dc

        """

        a = Circuit()
        a.add('V1 1 0 dc')
        a.add('R1 1 2')
        a.add('L1 2 0')
        self.assertEqual(a.is_IVP, False, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, True, "DC incorrect")
        self.assertEqual(a.is_ac, False, "AC incorrect")

    def test_VRL1_dc2(self):
        """Check VRL circuit at dc but with initial conditions

        """

        # TODO: This currently fails due to two symbols of the same name
        # having different assumptions.

        a = Circuit()
        a.add('V1 1 0 {V1 + 1}')
        a.add('R1 1 2')
        a.add('L1 2 0 L1 {(V1 + 1) / R1}')
        # This tests if symbols are converted to the defined ones.
        self.assertEqual2(a.L1.v, V(0).Voc.transient_laplace.inverse_laplace(),
                          "Incorrect time domain voltage")
        v = LaplaceDomainVoltage('(V1+1)/s', dc=False).inverse_laplace()
        self.assertEqual2(a.R1.v, v,
                          "Incorrect time domain voltage")
        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, False, "AC incorrect")

    def test_VRL1_dc3(self):
        """Check VRL circuit at dc but with initial conditions

        """

        # TODO: This currently fails due to two symbols of the same name
        # having different assumptions.

        a = Circuit()
        a.add('V1 1 0 V1')
        a.add('R1 1 2')
        a.add('L1 2 0 L1 0')
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, False, "AC incorrect")

    def test_VRL1_ac(self):
        """Check VRL circuit at ac

        """

        a = Circuit()
        a.add('V1 1 0 ac')
        a.add('R1 1 2')
        a.add('L1 2 0')
        self.assertEqual(a.is_IVP, False, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, True, "AC incorrect")
        self.assertEqual(a.R1.I, a.L1.I, "currents different")
        I = current_sign(-a.V1.I, True)
        self.assertEqual(I, a.L1.I, "currents different")

    def test_VRC2(self):
        """Check VRC circuit with arbitrary s-domain source

        """

        a = Circuit()
        a.add('V1 1 0 {V(s)}')
        a.add('R1 1 2')
        a.add('C1 2 0 C1 0')
        H = a[2].V.transient_laplace / a[1].V.transient_laplace

        self.assertEqual2(H, 1 / (s * 'R1' * 'C1' + 1),  "Incorrect ratio")

    def test_VRC_delayed_step(self):
        """Check current in VRC circuit with delayed step source

        """

        a = Circuit()
        a.add('V1 1 0 {u(t - 2)}')
        a.add('R1 1 2 1')
        a.add('C1 2 0 1')

        self.assertEqual(a.R1.I(s), exp(-2 * s) / (s + 1), "s-domain current")
        self.assertEqual(a.R1.I(t), exp(2 - t) * u(t - 2),
                         "time-domain current")

    def test_causal1(self):
        """Test VRL circuit causality"""

        a = Circuit()
        a.add('V1 1 0 {4 + 2 * u(t)}; down')
        a.add('R1 1 2 2; right=2')
        a.add('L1 2 3 2; down')
        a.add('W 0 3; right')

        self.assertEqual(a.sub['s'].is_causal, True, "Causal incorrect")
        self.assertEqual2(a.L1.v, voltage(
            2 * exp(-t) * u(t)), "L current incorrect")

        b = a.transient()
        self.assertEqual2(b.V1.v, voltage(2 * u(t)), "Transient")

        c = a.laplace()
        self.assertEqual2(c.L1.cpt.i0, current(2), "Laplace")

        d = a.dc()
        self.assertEqual2(d.R1.v, voltage(4), "DC")

    def test_VR1_ac2(self):
        """Check VR circuit at ac for angular frequency 1

        """

        # This can be solved in the time-domain
        a = Circuit()
        a.add('V1 1 0 ac 5 0 1')
        a.add('R1 1 0 1')
        self.assertEqual(a.is_IVP, False, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, True, "AC incorrect")
        self.assertEqual(a.is_causal, False, "Causal incorrect")
        self.assertEqual(a.is_time_domain, True, "Time domain incorrect")
        self.assertEqual(a.V1.v, TimeDomainVoltage(
            '5*cos(t)'), "V1 voltage incorrect")
        self.assertEqual(a.R1.v, TimeDomainVoltage(
            '5*cos(t)'), "R1 voltage incorrect")
        i = current(-5 * cos(t))
        i = current_sign(i, True)
        self.assertEqual(a.V1.i, i, "V1 current incorrect")
        self.assertEqual(a.R1.i, TimeDomainCurrent(
            '5*cos(t)'), "R1 current incorrect")

    def test_VRL1_ac2(self):
        """Check VRL circuit at ac for angular frequency 1

        """

        a = Circuit()
        a.add('V1 1 0 ac 5 0 1')
        a.add('R1 1 2 3')
        a.add('L1 2 0 4')
        self.assertEqual(a.is_IVP, False, "Initial value problem incorrect")
        self.assertEqual(a.is_dc, False, "DC incorrect")
        self.assertEqual(a.is_ac, True, "AC incorrect")
        self.assertEqual(a.is_causal, False, "Causal incorrect")
        self.assertEqual(a.is_time_domain, False, "Time domain incorrect")
        self.assertEqual(a.V1.v, TimeDomainVoltage(
            '5*cos(t)'), "V1 voltage incorrect")
        self.assertEqual(a.R1.i, TimeDomainCurrent(
            '(4*sin(t)+3*cos(t))/5'), "R1 current incorrect")

    def test_VRC_ivp(self):
        """Check VRC IVP"""

        a = Circuit("""
        V 1 0 dc; down
        R 1 2; right
        C 2 3 C V0; down
        W 0 3; right""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.R.I, a.C.I, "R + C current different")
        I = current_sign(-a.V.I, True)
        self.assertEqual(I, a.C.I, "V + C current different")
        self.assertEqual(a.V.V,  a.R.V + a.C.V, "KVL fail")

        a = Circuit("""
        V 1 0 dc; down
        R 2 3; right
        C 1 2 C V0; down
        W 0 3; right""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.R.I, a.C.I, "R + C current different")
        I = current_sign(-a.V.I, True)
        self.assertEqual(I, a.C.I, "V + C current different")
        self.assertEqual(a.V.V,  a.R.V + a.C.V, "KVL fail")

    def test_VRL_ivp(self):
        """Check VRL IVP"""

        a = Circuit("""
        V 1 0 dc; down
        R 1 2; right
        L 2 3 L I0; down
        W 0 3; right""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.R.I, a.L.I, "R + L current different")
        I = current_sign(-a.V.I, True)
        self.assertEqual(I, a.L.I, "V + L current different")
        self.assertEqual(a.V.V,  a.R.V + a.L.V, "KVL fail")

        a = Circuit("""
        V 1 0 dc; down
        R 2 3; right
        L 1 2 L I0; down
        W 0 3; right""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.R.I, a.L.I, "R + L current different")
        I = current_sign(-a.V.I, True)
        self.assertEqual(I, a.L.I, "V + L current different")
        self.assertEqual(a.V.V,  a.R.V + a.L.V, "KVL fail")

    def test_RL_ivp(self):
        """Check RL IVP"""

        a = Circuit("""
        L 1 0 L i0
        R 1 0""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        # Note, a positive current through an inductor is from the
        # positive node to the negative node.
        self.assertEqual(a.R.I, -a.L.I, "R + L current different")
        self.assertEqual(a.R.V, a.L.V, "R + L voltage different")
        self.assertEqual(a.L.I(s), current(
            'i0 / (s + R / L)'), "L current wrong")

    def test_s_model_initial_condition_source_kind(self):
        """Check initial-condition voltage sources are Laplace sources."""

        circuits = {
            'VL1': Circuit('R1 1 0 1\nL1 1 0 1 2'),
            'VC1': Circuit('R1 1 0 1\nC1 1 0 1 2'),
        }

        for source_name, circuit in circuits.items():
            with self.subTest(source=source_name):
                self.assertEqual(
                    circuit.s_model().elements[source_name].keyword[1], 's')
                self.assertNotEqual(
                    circuit.ac_model().elements[source_name].keyword[1], 's')

    def test_matrix_equations_initial_conditions(self):
        """Check the matrix equations include initial voltages and currents."""

        for components in ('C1 2 0 4 7', 'C1 0 2 4 7', 'L1 2 0 4 7',
                           'L1 2 0 2 3\nL2 3 0 5 1\nK1 L1 L2 0.5\nR2 3 0 4'):
            with self.subTest(components=components):
                circuit = Circuit('V1 1 0 {5 * u(t)}\nR1 1 2 3\n' + components)

                node_voltage = circuit.matrix_equations(
                    invert=True).rhs.sympy.doit()[1]
                expected = circuit[2].V(s).sympy
                self.assertEqual(sym.simplify(node_voltage - expected), 0)

                currents = circuit.modified_nodal_analysis().Idict
                for name in ('R1', components[:2]):
                    expected = circuit[name].I(s).sympy
                    self.assertEqual(
                        sym.simplify(currents[name].sympy - expected), 0)

    def test_s_model_initial_conditions_with_source(self):
        """Check s_model response matches the original circuit."""

        for component in ('L1 2 0 1 2', 'C1 2 0 1 2'):
            with self.subTest(component=component):
                circuit = Circuit('V1 1 0 {u(t)}\nR1 1 2 1\n' + component)
                self.assertEqual(circuit.s_model()[2].V(s), circuit[2].V(s))

    def test_s_model_initial_inductor_current(self):
        """Check generated equations include the inductor initial current."""

        symbolic = Circuit('''
        R1 1 0 R1
        R2 1 2 R2
        L1 2 0 L i0
        ''').s_model()

        mesh_response = LoopAnalysis(symbolic).matrix_equations(
            invert=True).rhs.sympy.doit()[0]
        expected = current('L * i0 / (L * s + R1 + R2)').sympy
        self.assertEqual(sym.simplify(mesh_response - expected), 0)

        numeric = Circuit('''
        R1 1 0 1
        R2 1 2 2
        L1 2 0 1 2
        ''').s_model()
        expected = 2 / (s.sympy + 3)
        mesh_response = LoopAnalysis(numeric).matrix_equations(
            invert=True).rhs.sympy.doit()[0]
        self.assertEqual(sym.simplify(mesh_response - expected), 0)
        self.assertEqual(sym.simplify(mesh_response.subs(s.sympy, 1)),
                         sym.Rational(1, 2))

        nodal_response = NodalAnalysis(numeric).matrix_equations(
            invert=True).rhs.sympy.doit()
        mna_response = numeric.matrix_equations(
            invert=True).rhs.sympy.doit()
        for nodal, mna in zip(nodal_response, mna_response):
            self.assertEqual(sym.simplify(nodal - mna), 0)

        inductor_current = numeric.modified_nodal_analysis().Idict[
            'VL1'].sympy
        self.assertEqual(sym.simplify(inductor_current - expected), 0)

    def test_s_model_capacitor_initial_voltage(self):
        """Check generated capacitor source has its Laplace initial voltage."""

        model = Circuit('''
        R1 1 0 1
        C1 1 0 1 2
        ''').s_model()

        self.assertEqual(model.elements['VC1'].keyword[1], 's')
        node_voltage = model.modified_nodal_analysis().Vdict['1'].sympy
        expected = 2 / (s.sympy + 1)
        self.assertEqual(sym.simplify(node_voltage - expected), 0)

    def test_s_model_initial_conditions_with_mutual_inductance(self):
        """Check coupled inductors retain Laplace initial-condition sources."""

        model = Circuit('''
        R1 1 0 1
        L1 1 0 1 2
        R2 2 0 2
        L2 2 0 3 1
        K1 L1 L2 0.5
        ''').s_model()

        self.assertEqual(model.elements['VL1'].keyword[1], 's')
        self.assertEqual(model.elements['VL2'].keyword[1], 's')

    def test_s_model_zero_and_unspecified_initial_conditions(self):
        """Check zero and absent initial conditions do not add sources."""

        components = (
            ('L1 1 0 1', 'VL1'),
            ('L1 1 0 1 0', 'VL1'),
            ('C1 1 0 1', 'VC1'),
            ('C1 1 0 1 0', 'VC1'),
        )

        for component, source_name in components:
            with self.subTest(component=component):
                model = Circuit('R1 1 0 1\n' + component).s_model()
                self.assertNotIn(source_name, model.elements)

    def test_RC_ivp(self):
        """Check RC IVP"""

        a = Circuit("""
        C 1 0 C v0
        R 1 0""")

        self.assertEqual(a.is_IVP, True, "Initial value problem incorrect")
        self.assertEqual(a.R.I, -a.C.I, "R + C current different")
        self.assertEqual(a.R.V, a.C.V, "R + C voltage different")
        self.assertEqual(a.C.I(s), current(
            '-v0 / (s * R + 1 / C)'), "C current wrong")

    def test_sub(self):
        """Test sub-circuits"""

        a = Circuit("""
        V1 1 0 {u(t)}
        R1 1 2
        L1 2 0""")

        self.assertEqual(a.ac().R1.V, 0, "AC model incorrect")
        self.assertEqual(a.dc().R1.V, 0, "DC model incorrect")

    def test_IV_series(self):
        """Test IV series"""

        a = Circuit("""
        V 2 1 dc
        I 1 0 dc
        R 2 0""")

        self.assertEqual(a.R.v, voltage('I * R'), "R voltage incorrect")
        self.assertEqual(a.R.i, current('I'), "R current incorrect")

    def test_IV_parallel(self):
        """Test IV parallel"""

        a = Circuit("""
        V 1 0 dc
        I 1 0 dc
        R 1 0""")

        self.assertEqual(a.R.v, voltage('V'), "R voltage incorrect")
        self.assertEqual(a.R.i, current('V / R'), "R current incorrect")

    def test_oneport(self):
        """Test oneport"""

        a = Circuit("""
        V 2 0 s
        L 2 1
        R 1 0""")

        th = a[1].thevenin()
        no = a[1].norton()

        self.assertEqual(th.Voc, no.Voc, "Voc incorrect")
        self.assertEqual(th.Isc, no.Isc, "Isc incorrect")
        self.assertEqual(th.Z, no.Z, "Z incorrect")
        self.assertEqual(th.Y, no.Y, "Y incorrect")

        th = a[2].thevenin(1)
        no = a[2].norton(1)

        self.assertEqual(th.Voc, no.Voc, "Voc incorrect")
        self.assertEqual(th.Isc, no.Isc, "Isc incorrect")
        self.assertEqual(th.Z, no.Z, "Z incorrect")
        self.assertEqual(th.Y, no.Y, "Y incorrect")

        th = a.L.thevenin()
        no = a.L.norton()

        self.assertEqual(th.Voc, no.Voc, "Voc incorrect")
        self.assertEqual(th.Isc, no.Isc, "Isc incorrect")
        self.assertEqual(th.Z, no.Z, "Z incorrect")
        self.assertEqual(th.Y, no.Y, "Y incorrect")

        th = a.thevenin(2, 1)
        no = a.norton(2, 1)

        self.assertEqual(th.Voc, no.Voc, "Voc incorrect")
        self.assertEqual(th.Isc, no.Isc, "Isc incorrect")
        self.assertEqual(th.Z, no.Z, "Z incorrect")
        self.assertEqual(th.Y, no.Y, "Y incorrect")

    def test_directive(self):
        """Test directive"""

        # This has a deliberate empty line.
        a = Circuit("""
        V 2 0 10

        R 2 0 1""")

        self.assertEqual(a.R.i, current(10), "i incorrect")

    def test_K(self):
        """Test mutual inductances"""

        a = Circuit("""
        V1 1 0 ac; down
        W 1 1_1; right
        L1 1_1 0_1 L; down
        W 0 0_1; right
        W 0_1 0_2; right
        W 0_1 0_2; right
        L2 2 0_2 L; down
        W 2 2_1; right
        R1 2_1 0_3; down
        W 0_2 0_3; right
        K L1 L2 1; invisible""")

        self.assertEqual(a.R1.v, voltage('V1 * cos(omega_0 * t) * abs(omega_0) / omega_0'),
                         "coupling incorrect")

    def test_K_initial_currents(self):
        """Test mutual inductance with initial currents"""

        a = Circuit("""
        R1 1 0 1
        L1 1 0 2 3
        R2 2 0 4
        L2 2 0 8 5
        K1 L1 L2 1/4""")

        # Equivalent tee-model with M = 1.
        b = Circuit("""
        R1 1 0 1
        La 1 3 1 3
        R2 2 0 4
        Lb 2 3 7 5
        Lc 3 0 1 8""")

        self.assertEqual(a.L1.I(s), b.La.I(s), "L1 current")
        self.assertEqual(a.L2.I(s), b.Lb.I(s), "L2 current")
        self.assertEqual(a.L1.i.subs(t, 0), 3, "L1 initial current")
        self.assertEqual(a.L2.i.subs(t, 0), 5, "L2 initial current")

    def test_kill(self):
        """Test kill"""

        a = Circuit("""
        V1 1 2 6
        V2 2 0 4
        R 1 0 2""")

        self.assertEqual(a.R.V, voltage(10), "incorrect series voltage")

        b = a.kill('V1')

        self.assertEqual(b.R.V, voltage(4), "incorrect voltage with V1 killed")

        c = a.kill('V2')

        self.assertEqual(c.R.V, voltage(6), "incorrect voltage with V2 killed")

        d = a.kill_except('V1')

        self.assertEqual(d.R.V, voltage(
            6), "incorrect voltage with all killed except V1")

    def test_kill_initial_conditions(self):
        """Check that initial conditions are killed"""

        a = Circuit("""
V1 1 0 step 10
R1 1 2 2
C1 2 0 3 5
L1 2 3 4 6
R2 3 0 1""")

        for b in (a.kill(), a.kill('ICs'), a.kill_except('V1')):
            self.assertEqual(str(b.C1), 'C1 2 0 3')
            self.assertEqual(str(b.L1), 'L1 2 3 4')

        # These keep the initial conditions.
        for b in (a.kill('V1'), a.kill_except('ICs')):
            self.assertEqual(str(b.C1), 'C1 2 0 3 5')
            self.assertEqual(str(b.L1), 'L1 2 3 4 6')

        # The initial voltage has no effect on transfer functions
        # and on the impedance.
        a = Circuit('R1 1 2 2\nC1 2 0 3 5')
        b = Circuit('R1 1 2 2\nC1 2 0 3')
        self.assertEqual(a.transfer(1, 0, 2, 0), b.transfer(1, 0, 2, 0))
        self.assertEqual(a.impedance(1, 0), b.impedance(1, 0))

    def test_TF(self):
        """Test TF"""

        a = Circuit("""
        TF 2 0 1 0 k
        R 2 0""")

        self.assertEqual(a.impedance(1, 0), impedance(
            'R / k**2'), "incorrect impedance")

    def test_TF2(self):
        """Test two winding transformer"""

        a = Circuit("""
        TF 1 0 2 0 scs Ns Np
        V 2 0
        R 1 0""")

        self.assertEqual(a[1].V, voltage('V * Ns / Np'), "incorrect voltage")
        # secondary current
        self.assertEqual(a.TF.I, current('V * Ns / (Np * R)'), "incorrect current")

    def test_TF3(self):
        """Test three winding transformer"""

        a = Circuit("""
        TF 1 0 2 0 3 0 scss Ns2 Ns1 Np
        V 3 0
        R1 1 0
        R2 2 0""")

        self.assertEqual(a[1].V, voltage('V * Ns2 / Np'), "incorrect voltage")
        self.assertEqual(a[2].V, voltage('V * Ns1 / Np'), "incorrect voltage")
        self.assertEqual(a.TF.I, current('V * Ns2 / (Np * R1)'), "incorrect current")

    def test_TF4(self):
        """Test four winding transformer"""

        a = Circuit("""
        TF 1 0 2 0 3 0 4 0 sscss Ns2 Ns1 Np2 Np1
        V 4 0
        R1 1 0
        R2 2 0
        R3 3 0""")

        self.assertEqual(a[1].V, voltage('V * Ns2 / Np1'), "incorrect voltage")
        self.assertEqual(a[2].V, voltage('V * Ns1 / Np1'), "incorrect voltage")
        self.assertEqual(a[3].V, voltage('V * Np2 / Np1'), "incorrect voltage")
        self.assertEqual(a.TF.I, current('V * Ns2 / (Np1 * R1)'), "incorrect current")

    def test_TF3_shared_node(self):
        """Test three winding transformer connected as autotransformer"""

        a = Circuit("""
        TF 1 3 2 0 3 0 scss 5 3 1
        V 4 0 {1}
        R 4 3 1
        R1 1 0 1
        R2 2 0 1""")

        self.assertEqual(a[3].v, voltage('1 / 46'), "incorrect primary voltage")
        self.assertEqual(a[1].v, voltage('6 / 46'), "incorrect voltage")
        self.assertEqual(a[2].v, voltage('3 / 46'), "incorrect voltage")

    def test_TF4_load(self):
        """Test loads are reflected to primary of four winding transformer"""

        a = Circuit("""
        TF 1 0 2 0 3 0 4 5 sscss 5 3 2 1
        V 6 0 {1}
        Rs1 6 4 1
        Rs2 5 0 1
        R1 1 0 1
        R2 2 0 1
        R3 3 0 1""")

        # The primary sees a conductance of 5**2 + 3**2 + 2**2 = 38.
        self.assertEqual(a.Rs1.i, current('38 / 77'), "incorrect primary current")
        self.assertEqual(a.Rs2.i, current('38 / 77'), "incorrect primary current")
        self.assertEqual(a[1].v, voltage('5 / 77'), "incorrect voltage")
        self.assertEqual(a[2].v, voltage('3 / 77'), "incorrect voltage")
        self.assertEqual(a[3].v, voltage('2 / 77'), "incorrect voltage")

    def test_shorted_inductor(self):
        """Test inductor with both ends connected to the same node"""

        netlist = """
        V1 1 0 %s
        R1 1 2 5
        L1 2 3 1
        W 2 3
        R2 3 0 5"""

        a = Circuit(netlist % 'step 10')
        self.assertEqual(a.R1.I(s), current(1 / s), "incorrect s current")
        self.assertEqual(a[3].V(s), voltage(5 / s), "incorrect s voltage")
        self.assertEqual(a.L1.I(s), current(0 * s), "incorrect s inductor current")

        a = Circuit(netlist % 'ac 10 0 3')
        self.assertEqual(a.R1.i, current('cos(3 * t)'), "incorrect ac current")

        a = Circuit(netlist % 'dc 10')
        self.assertEqual(a.R1.I.dc, 1, "incorrect dc current")
        self.assertEqual(a.L1.I.dc, 0, "incorrect dc inductor current")

    def test_TVtriode(self):
        """ Test thermionic valve triode"""

        if False:
            a = Circuit("""
            TVtriode 0 1 2 100 1.6e-3 3e-12 3e-12; up
            """).draw("triode.png")
            self.assertTrue(os.path.exists('triode.png'))
            os.remove('triode.png')

    def test_params(self):
        """Test params"""

        a = Circuit("""
        R1 1 2;
        R2 2 0;
        R3 2 3""")

        A = a.Aparams(3, 0, 1, 0)

        # TODO, FIXME without passing matrix elements through expr
        self.assertEqual(expr(A[0, 0]), expr('(R2 + R3) / R2'), "A11")
        self.assertEqual(expr(A[0, 1]), expr('R1 + R1 * R3 / R2 + R3'), "A12")
        self.assertEqual(expr(A[1, 0]), expr('1 / R2'), "A21")
        self.assertEqual(expr(A[1, 1]), expr('(R1 + R2) / R2'), "A22")

        Z = a.Zparams(3, 0, 1, 0)

        self.assertEqual(expr(Z[0, 0]), expr('R2 + R3'), "Z11")
        self.assertEqual(expr(Z[0, 1]), expr('R2'), "Z12")
        self.assertEqual(expr(Z[1, 0]), expr('R2'), "Z21")
        self.assertEqual(expr(Z[1, 1]), expr('R1 + R2'), "Z22")

    def test_Yparamsn(self):
        """Test Y-parameters for N-ports"""

        def check(Y, expected, comment):
            self.assertEqual(Y.shape, (len(expected), len(expected)), comment)
            for row, elts in enumerate(expected):
                for col, elt in enumerate(elts):
                    self.assertEqual(expr(Y[row, col]), expr(elt),
                                     "Y%d%d %s" % (row + 1, col + 1, comment))

        oneport = Circuit("""
        R1 1 2
        C1 2 0""")

        # Pi network with a transconductance to make it non-reciprocal
        twoport = Circuit("""
        R1 1 0
        R2 2 0
        R3 1 2
        G1 2 0 1 0 gm""")

        # Star network
        threeport = Circuit("""
        R1 1 4 1
        R2 2 4 2
        R3 3 4 3
        R4 4 0 6""")

        original_convention = state.current_sign_convention
        try:
            # The port currents flow into the network irrespective of
            # the convention for the currents through sources.
            for convention in ('passive', 'hybrid', 'active'):
                state.current_sign_convention = convention

                check(oneport.Yparamsn(1, 0),
                      (('s * C1 / (1 + s * R1 * C1)', ), ), convention)

                # G1 injects gm * V1 into node 2
                check(twoport.Yparamsn(1, 0, 2, 0),
                      (('1 / R1 + 1 / R3', '-1 / R3'),
                       ('-gm - 1 / R3', '1 / R2 + 1 / R3')), convention)

                # Yij = Gi * (delta_ij - Gj / G)
                # where G = 1 + 1 / 2 + 1 / 3 + 1 / 6 = 2
                check(threeport.Yparams3(1, 0, 2, 0, 3, 0),
                      (('1 / 2', '-1 / 4', '-1 / 6'),
                       ('-1 / 4', '3 / 8', '-1 / 12'),
                       ('-1 / 6', '-1 / 12', '5 / 18')), convention)
        finally:
            state.current_sign_convention = original_convention

    def test_in_series(self):
        """Test in_series"""

        a = Circuit("""
        V 1 0 dc
        R1 1 2
        R2 2 3
        R3 3 0
        R4 3 4
        R5 4 0""")

        self.assertEqual(set(a.in_series('R1')),
                         set(('V', 'R2')), "in_series(R1)")
        self.assertEqual(set(a.in_series('R3')), set(), "in_series(R3)")
        self.assertEqual(set(a.in_series('R4')), set(('R5',)), "in_series(R4)")

    def test_in_parallel(self):
        """Test in_parallel"""

        a = Circuit("""
        V 1 0 dc
        R1 1 0
        R2 1 0
        R3 1 2
        R4 2 0
        R5 2 0""")

        self.assertEqual(set(a.in_parallel('R1')),
                         set(('V', 'R2')), "in_parallel(R1)")
        self.assertEqual(set(a.in_parallel('R3')), set(), "in_parallel(R3)")
        self.assertEqual(set(a.in_parallel('R4')),
                         set(('R5', )), "in_parallel(R4)")

    def test_simplify(self):
        """Test simplify"""

        a = Circuit("""
        R1 1 2
        R2 2 3""")

        b = a.simplify()

        self.assertEqual(b.impedance(
            1, 3), a.impedance(1, 3), "simplify series")

        a = Circuit("""
        R1 1 2
        R2 1 2""")

        b = a.simplify()

        self.assertEqual(b.impedance(1, 2), a.impedance(
            1, 2), "simplify parallel")

    def test_VRL1_super(self):
        """Check VRL circuit

        """
        a = Circuit()
        a.add('V1 1 0 {2 * u(t)}; down')
        a.add('V2 1 4 4; right')
        a.add('R1 4 2 2; right=2')
        a.add('L1 2 3 2; down')
        a.add('W 0 3; right')

    def test_super_nodes(self):
        """Test super_nodes"""

        a = Circuit("""
        V1 1 2;
        R1 2 3:
        R2 1 3""")

        self.assertEqual(a.super_nodes, [['1', '2']], "super_nodes")

    def test_transfer(self):
        """Test transfer"""

        a = Circuit("""
        V 2 0
        L 2 1
        R 1 0""")

        H1 = a.L.transfer('R')
        H2 = a.transfer(2, 1, 1, 0)

        self.assertEqual(H1, H2, "transfer cpt/nodes")
        self.assertEqual(H1, -1, "transfer")

    def test_replace(self):
        """Test replace"""

        a = Circuit("""
        V 2 0
        L 2 1
        R 1 0""")

        b = a.replace('V', 'W')
        c = a.replace('V', 'W 2 0')

        self.assertEqual(a.has('V'), True, "has V")
        self.assertEqual(b.has('V'), False, "has V")
        self.assertEqual(c.has('V'), False, "has V")

    def test_connected(self):
        """Test connected"""

        a = Circuit("""
        V 2 0
        L 2 1
        R 1 0""")

        self.assertEqual(a.is_connected, True, "is_connected")

        a.add("R2 3 4")

        self.assertEqual(a.is_connected, False, "not is_connected")

    def test_not_invertible(self):
        """Check the error if a circuit cannot be solved"""

        a = Circuit('V1 1 0 8\nR1 1 0 2\nR2 2 3 5')
        with self.assertRaisesRegex(ValueError, 'There is no path to node 0'):
            a[1].V

        a = Circuit('V1 1 0 ac 8\nV2 1 0 ac 3\nR1 1 0 2')
        with self.assertRaisesRegex(ValueError, 'loop of voltage sources'):
            a[1].V

        # The capacitor voltage is not a state variable since it is
        # the voltage of the source.
        a = Circuit('V1 1 0 {v(t)}\nC1 1 0\nR1 1 0')
        with self.assertRaisesRegex(ValueError, 'State-space analysis failed'):
            a.state_space()

    def test_params_shunt(self):
        """Check A and B-parameters that are found from the Z-parameters"""

        a = Circuit('R1 1 0 5\nW 1 2')

        self.assertEqual(a.Aparams(1, 0, 2, 0),
                         Shunt(R(5)).Aparams, "Aparams")
        self.assertEqual(a.Bparams(1, 0, 2, 0),
                         Shunt(R(5)).Bparams, "Bparams")

    def test_netlist_subs(self):
        """Test netlist subs"""

        a = Circuit()
        a.add('V1 1 0; down')

        b = a.subs({'V1': f})

        self.assertEqual(b.V1.Voc, expr(f), "netlist subs")

    def test_netlist_sympify(self):
        """Test netlist sympify/defs/subs"""

        a = Circuit('''
        R 1 2 1
        C1 2 3 2
        C2 3 4 3 4
        L1 4 5 6
        L2 7 8 9 10''')

        b = a.sympify()
        defs = a.defs()
        c = b.subs(defs)

        self.assertEqual(a.C1.args, c.C1.args, "C1")
        self.assertEqual(a.C2.args, c.C2.args, "C2")
        self.assertEqual(a.L1.args, c.L1.args, "L1")
        self.assertEqual(a.L2.args, c.L2.args, "L2")

    def test_cpt(self):
        """Test cpt"""

        a = Circuit()
        a.add('V1 1 0')
        a.add('E1 2 0 opamp 1 0')
        a.add('R1 2 3')

        self.assertEqual(a.V1.is_source, True, "V is_source")
        self.assertEqual(a.V1.is_dependent_source,
                         False, "V is_dependent_source")
        self.assertEqual(a.V1.is_independent_source,
                         True, "V is_independent_source")
        self.assertEqual(a.V1.is_resistor, False, "V is_resistor")

        self.assertEqual(a.E1.is_source, True, "E is_source")
        self.assertEqual(a.E1.is_dependent_source,
                         True, "E is_dependent_source")
        self.assertEqual(a.E1.is_independent_source,
                         False, "E is_independent_source")
        self.assertEqual(a.E1.is_resistor, False, "E is_resistor")

        self.assertEqual(a.R1.is_source, False, "E is_source")
        self.assertEqual(a.R1.is_dependent_source,
                         False, "R is_dependent_source")
        self.assertEqual(a.R1.is_independent_source,
                         False, "R is_independent_source")
        self.assertEqual(a.R1.is_resistor, True, "E is_resistor")

    def test_TP(self):
        """Test TP"""

        n = Series(R(5)).chain(Shunt(R(10)))
        b = n.Bmodel
        c = b.circuit()
        c.add('V 1 0 15; down')
        self.assertEqual(c[3].V, 10, "Bmodel")

        d = n.Ymodel
        e = d.circuit()
        e.add('V 1 0 15; down')
        self.assertEqual(e[3].V, 10, "Ymodel")

    def test_transfer(self):
        """Check transfer function

        """

        a = Circuit()
        a.add('R1 1 0 1')
        a.add('R2 1 2 2')
        a.add('C1 2 0 1')

        H = a.transfer(1, 0, 2, 0)
        self.assertEqual2(H, 1 / (2 * s + 1), "Incorrect transfer function")
        h = H.inverse_laplace()
        self.assertEqual2(h, exp(-t / 2) * Heaviside(t) / 2,
                          "Incorrect impulse response")
        H1 = a.transfer((1, 0), (2, 0))
        self.assertEqual2(H1, H, "Incorrect transfer function")
        H2 = a.transfer('R1', 'C1')
        self.assertEqual2(H2, H, "Incorrect transfer function")

    def test_transfer(self):
        """Check transfer functions

        """

        a = Circuit("""
        P1 1 0
        R1 1 2
        R2 2 0
        R3 2 3
        P2 3 0""")

        Av = a.voltage_gain('P1', 'P2')
        self.assertEqual2(Av, LaplaceDomainTransferFunction('R2 / (R1 + R2)'),
                          'voltage_gain')

        Ai = a.current_gain('P1', 'P2')
        self.assertEqual2(Ai, LaplaceDomainTransferFunction('-R2 / (R2 + R3)'),
                          'current_gain')

        Z = a.transimpedance('P1', 'P2')
        self.assertEqual2(Z, LaplaceDomainImpedance('R2'),
                          'transimpedance')

        Y = a.transadmittance('P1', 'P2')
        self.assertEqual2(Y, LaplaceDomainAdmittance('-R2 / (R1 * R2 + R1 * R3 + R2 * R3)'),
                          'transadmittance')

    def test_expand(self):
        """Test expand"""

        a = Circuit('E1 3 0 opamp 1 2\n')
        b = a.expand()

        self.assertEqual(str(b), 'E__E1 3 0 1 2 E1 0', 'opamp expand')

    def test_inamp(self):
        """Test INA"""

        a = Circuit("""
        E1 1 2 inamp 3 4 7 8 Ad Ac
        V1 3 6 {Vd / 2}
        V2 6 4 {Vd / 2}
        V3 6 0 Vc
        V4 2 0 Vocm
        Rg 7 8""")

        vo = a[1].v.limit('Ad', oo).simplify()

        self.assertEqual(vo,
                         voltage('Vd * (1 + 2 * Rf / Rg) + Ac * Vc + Vocm'),
                         'inamp')

    def test_fdopamp(self):
        """Test FDA"""

        a = Circuit("""
        E1 1 2 fdopamp 3 4 5 Ad Ac
        V1 3 6 Vd
        V2 6 4 Vd
        V3 6 0 Vc
        V4 5 0 Vocm""")

        self.assertEqual(a[1].v, voltage('Ad * Vd + Ac * Vc + Vocm'),
                         'fdopamp +')
        self.assertEqual(a[2].v, voltage('-Ad * Vd + Ac * Vc + Vocm'),
                         'fdopamp -')

    def test_simplify_dependent_components(self):
        """Test simplify keeps what other components depend on"""

        for net in ('R1 1 2 1; R2 2 0 4; E1 3 0 2 0 3; R3 3 0 1',
                    'R1 1 2 1; R2 2 0 4; G1 3 0 2 0 3; R3 3 0 1',
                    'R1 1 2 1; R2 2 0 4; E1 3 0 opamp 2 4 A; '
                    'R3 3 4 2; R4 4 0 1',
                    'V2 2 1 3; R1 2 0 1; F1 3 0 V1 2; R3 3 0 1',
                    'V2 2 1 3; R1 2 0 1; H1 3 0 V1 2; R3 3 0 1',
                    'R1 1 2 1; L1 2 4 2; L2 4 0 1; L3 3 0 2; '
                    'K1 L1 L3 0.5; R3 3 0 1',
                    'R1 1 2 1; R2 2 4 2; TF1 3 0 4 0 2; R3 3 5 1; R4 5 0 1',
                    'R1 1 2 1; R2 2 4 2; TL1 3 0 4 0 50 1 1; '
                    'R3 3 5 1; R4 5 0 1'):
            a = Circuit('V1 1 0 {10 * u(t)}\n' + net.replace('; ', '\n'))
            b = a.simplify()
            self.assertEqual(a[3].V(s), b[3].V(s), net)

        # Components on the same side of a control node can be combined.
        a = Circuit("""
V1 1 0 10
R1 1 2 1
R2 2 3 1
R3 3 0 2
E1 4 0 3 0 2
R4 4 0 1""")
        b = a.simplify()
        self.assertEqual(b.Rt1.Z, impedance(2), "Rt1")
        self.assertEqual(b.R3.Z, impedance(2), "R3")

    def test_R_simplify(self):

        a = Circuit("""
        R1 1 2 10
        R2 2 3 5
        R3 3 4 15""")

        self.assertEqual(a.simplify().Rt1.R, 30, 'series R')
        self.assertEqual(a.simplify_series().Rt1.R, 30, 'series R')
        self.assertEqual(a.simplify_series(
            ignore=['R3']).Rt1.R, 15, 'series R')

        self.assertEqual(len(a.simplify().remove_dangling_wires().elements),
                         1, 'dangling wires')

        b = Circuit("""
        R1 1 2 20
        R2 1 2 60
        R3 1 2 15""")

        self.assertEqual(b.simplify().Rt1.R, 7.5, 'parallel R')
        self.assertEqual(b.simplify_parallel().Rt1.R, 7.5, 'parallel R')
        self.assertEqual(b.simplify_parallel(
            ignore=['R1']).Rt1.R, 12, 'parallel R')
        self.assertEqual(b.simplify_parallel(
            select=['R2', 'R3']).Rt1.R, 12, 'parallel R')

        c = Circuit("""
        R1 1 2 20
        R2 1 2 60
        R3 3 4 15""")

        self.assertEqual(c.simplify().Rt1.R, 15,
                         'parallel R with disconnected')

        self.assertEqual(len(c.remove_disconnected().elements),
                         2, 'disconnected')

    def test_simplify_sources(self):
        """Test that simplify takes the polarity and kind of sources into account"""

        a = Circuit("""
        V1 1 0 5
        R1 1 2 1
        V2 3 2 3
        V3 3 4 2
        R2 4 0 1""")
        self.assertEqual(a.simplify(ignore=['R1']).R1.i, a.R1.i,
                         'series V')

        a = Circuit("""
        I1 1 0 5
        I2 0 1 3
        I3 1 0 1
        R1 1 0 2""")
        b = a.simplify()
        self.assertEqual(len(b.elements), 2, 'parallel I elements')
        self.assertEqual(b[1].v, a[1].v, 'parallel I')

        # Sources of different kinds cannot be combined.
        a = Circuit("""
        I1 1 0 dc 5
        I2 1 0 step 3
        I3 1 0 ac 2 0 3
        I4 0 1 ac 4 0 3
        I5 1 0 ac 4 0 5
        R1 1 0 2""")
        b = a.simplify()
        self.assertEqual(len(b.elements), 5, 'different kinds of I elements')
        self.assertEqual(b[1].v, a[1].v, 'different kinds of I')

    def test_simplify_initial_conditions(self):
        """Test that simplify keeps the initial currents and voltages"""

        a = Circuit("""
        R1 1 0 5
        L1 1 2 1 2
        L2 3 2 3 -2
        W 3 0""")
        self.assertEqual(a.simplify().R1.i, a.R1.i, 'series L')

        a = Circuit("""
        R1 1 0 5
        L1 1 0 1 2
        L2 0 1 3 1""")
        self.assertEqual(a.simplify().R1.i, a.R1.i, 'parallel L')

        a = Circuit("""
        R1 1 0 5
        C1 1 0 1 2
        C2 0 1 3 -2""")
        self.assertEqual(a.simplify().R1.i, a.R1.i, 'parallel C')

        # C3 has no initial voltage.
        a = Circuit("""
        R1 1 0 5
        C1 1 2 1 5
        C2 3 2 3 1
        C3 3 0 2""")
        self.assertEqual(a.simplify().R1.i, a.R1.i, 'series C')

    def test_branches(self):

        a = Circuit("""
        V1 1 0
        R 1 0""")

        bi = a.branch_currents()(t)
        bv = a.branch_voltages()(t)
        c = a.branch_list

        self.assertEqual(bv[0], voltage('V1'), c[0] + ' voltage')
        self.assertEqual(bv[1], voltage('V1'), c[1] + ' voltage')

        i = current_sign(current('-V1 / R'), True)
        self.assertEqual(bi[0], i, c[0] + ' current')
        self.assertEqual(bi[1], current('V1 / R'), c[1] + ' current')


    def test_nodes(self):

        a = Circuit("""
        R 1 2
        C 2 3
        L 4 5""")

        self.assertEqual(a['3'].count, 1, 'connections count')
        self.assertEqual(len(a['1'].connected), 1, 'connected count')

        # Case 1
        a['2'].name = '7'
        self.assertEqual(a['7'].count, 2, 'node rename case1')

        # Case 2
        a['4'].name = '3'
        self.assertEqual(a['3'].count, 2, 'node rename case2')

        # Case 3
        a['3'].rename('4', 'C')
        self.assertEqual(a['4'].count, 1, 'node rename case3')

        # case 4
        a['7'].rename('5', 'R')
        self.assertEqual(a['5'].count, 2, 'node rename case4')

    def test_AM(self):

        cct = Circuit("""
        V 1 0 10
        R 1 2 5
        AM 2 0""")

        self.assertEqual(cct.AM.I, 2, 'ammeter current')
        self.assertEqual(cct.AM.V, 0, 'ammeter voltage')

    def test_gyrator(self):

        cct = Circuit("""
        P1 1 0 ; down, v_=v_1
        GY1 4 5 1 0 R; right
        R2 4 5; down
        W 5 0_2 ; down=0.25
        W 0 0_1; down=0.25
        W 0_1 0_2; right
        """)

        self.assertEqual(cct.impedance('P1'), impedance('R**2/R2'),
                         'gyrator impedance')

        self.assertEqual(cct.transfer('P1', 'R2'), transfer('-R2/R'),
                         'gyrator transfer')

    def test_SP(self):

        cct = Circuit("""
        V1 1 0
        V2 2 0
        V3 3 0
        SP1 pp 1 2 4
        SP2 pm 1 2 5
        SP3 ppp 1 2 3 6
        SP4 ppm 1 2 3 7
        SP5 pmm 1 2 3 8""")

        self.assertEqual(cct[4].V, cct[1].V + cct[2].V, 'SPpp')
        self.assertEqual(cct[5].V, cct[1].V - cct[2].V, 'SPpm')
        self.assertEqual(cct[6].V, cct[1].V + cct[2].V + cct[3].V, 'SPppp')
        self.assertEqual(cct[7].V, cct[1].V + cct[2].V - cct[3].V, 'SPppm')
        self.assertEqual(cct[8].V, cct[1].V - cct[2].V - cct[3].V, 'SPpm')

    def test_kind(self):

        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
L1 2 0 L1
""")

        self.assertEqual(cct._analysis_kind(), 'laplace', 'laplace')

        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
L1 2 0 L1 i0
""")

        self.assertEqual(cct._analysis_kind(), 'laplace', 'IVP no source')

        cct = Circuit("""
V1 3 0
R1 3 0 R1
R2 1 2 R2
L1 2 0 L1 i0
""")

        self.assertEqual(cct._analysis_kind(), 'laplace', 'IVP one source')

        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
R3 2 0 R3
""")

        self.assertEqual(cct._analysis_kind(), 'dc', 'DC')

        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
V1 2 0 dc
""")

        self.assertEqual(cct._analysis_kind(), 'dc', 'DC')

        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
V1 2 0 ac
""")

        self.assertEqual(cct._analysis_kind(), omega0, 'AC')


        cct = Circuit("""
R1 1 0 R1
R2 1 2 R2
V1 2 3 dc
V2 3 0 ac
""")

        self.assertEqual(cct._analysis_kind(), 'time', 'time')

    def test_transfer_input_voltage_source(self):
        """Check transfer functions with a voltage source across the input"""

        # The ladder is from issue 119.  With six or more elements, the
        # transfer function is found from a ladder network.
        ladder = ('Ri 1 2\nC1 2 3\nL 3 0_3\nC2 3 4\nRL 4 0_4\n'
                  'W 0_4 0_3\nW 0_3 0_2\nW 0_2 0')

        for source, net, node in (('V1 1 0 step', 'R1 1 2\nC1 2 0', 2),
                                  ('V1 1 0 step', ladder, 4),
                                  ('V1 0 1 step', ladder, 4),
                                  ('V1 5 0 step\nW 5 1', ladder, 4)):
            cct1 = Circuit(net)
            cct2 = Circuit(source + '\n' + net)

            for method in ('transfer', 'voltage_gain', 'transadmittance'):
                H1 = getattr(cct1, method)(1, 0, node, 0)
                H2 = getattr(cct2, method)(1, 0, node, 0)
                self.assertEqual(H2, H1, method)

            # The killed voltage source shorts the input.
            for method in ('current_gain', 'transimpedance'):
                H2 = getattr(cct2, method)(1, 0, node, 0)
                self.assertEqual(H2, 0, method)

            self.assertIn('V1', cct2.elements, 'source removed')

        # Only the voltage source is connected to the input.
        cct = Circuit('V1 1 0 step\nR1 2 0\nC1 2 0')
        self.assertEqual(cct.transfer(1, 0, 2, 0), 0, 'not connected')

    def test_transfer_loaded_output(self):
        """Check transfer functions to a node inside a longer network"""

        net = 'L1 1 2 2\nC2 2 0 3\nL2 2 3 4\nC3 3 0 5\nR3 3 0 2'
        # The impedance at node 2 without L1.
        Z = 1 / (3 * s + 1 / (4 * s + 1 / (5 * s + 0.5)))
        H = (Z / (2 * s + Z)).simplify()

        for source in ('V1 1 0 step', 'V1 1 0 step\nC1 1 0 1',
                       'V1 5 0 step\nR1 5 0 1\nE1 1 0 5 0 1',
                       'R1 1 0 1'):
            cct = Circuit(source + '\n' + net)
            for method in ('transfer', 'voltage_gain'):
                H1 = getattr(cct, method)(1, 0, 2, 0)
                self.assertEqual(H1.simplify(), H, source)

        cct = Circuit('R1 1 0 1\n' + net)
        Z21 = (Z / (1 + 2 * s + Z)).simplify()
        self.assertEqual(cct.transimpedance(1, 0, 2, 0).simplify(), Z21)

        # The short-circuit at the output bypasses the rest of the network.
        self.assertEqual(cct.current_gain(1, 0, 2, 0).simplify(),
                         (-1 / (1 + 2 * s)).simplify())
        self.assertEqual(cct.transadmittance(1, 0, 2, 0).simplify(),
                         -1 / (2 * s))

        # ladder() ignores the rest of the network.
        self.assertEqual(cct.ladder(1, 0, 2, 0).voltage_gain.simplify(),
                         1 / (6 * s**2 + 1))

    def test_transfer_ladder_with_rheostat(self):
        """Check that a load connected to the wiper is not ignored"""

        net = 'V1 1 0 step\nR1 1 0 1\nR2 1 2 2\nC1 2 0 3\nR3 2 3 4\n'
        # Both have 6 ohm between node 3 and ground.
        cct1 = Circuit(net + 'RV1 4 0 3 10 0.6')
        cct2 = Circuit(net + 'R4 3 0 6')
        self.assertEqual(cct1.transfer(1, 0, 3, 0).simplify(),
                         cct2.transfer(1, 0, 3, 0).simplify())

    def test_transfer_ladder_with_feedback(self):
        """Check that the search for a ladder network ends"""

        cct = Circuit('R1 1 2 1\nC1 2 0 1\nR2 2 3 1\nC2 3 0 1\n'
                      'R3 3 4 1\nC3 4 1 1')
        H = (s**2 + 3 * s + 1) / (s**3 + 5 * s**2 + 6 * s + 1)
        self.assertEqual(cct.transfer(1, 0, 3, 0).simplify(), H.simplify())

    def test_transfer_not_a_ladder(self):
        """Check networks that are not a ladder network"""

        # Node 6 is only connected to ground.
        cct = Circuit('R1 1 2 1\nR2 2 0 1\nR3 3 0 1\nR4 4 3 1\n'
                      'R5 5 4 1\nR6 6 5 1')
        self.assertEqual(cct.transfer(1, 0, 6, 0), 0)

        # The killed voltage source shorts node 3.
        cct = Circuit('R1 1 2 1\nC1 2 0 1\nR2 2 3 1\nV1 3 0 7\n'
                      'R3 3 4 1\nR4 4 0 1')
        self.assertEqual(cct.transfer(1, 0, 4, 0), 0)

        # A capacitor of 0 F is an open circuit.
        cct = Circuit('R1 1 2 1\nR2 2 0 1\nC1 2 3 0\nR3 3 4 1\n'
                      'R4 4 0 1\nR5 4 0 1')
        self.assertEqual(cct.transfer(1, 0, 4, 0), 0)

    def test_annotate_deprecated(self):
        """Check the deprecated annotate_voltage and annotate_current"""

        cct = Circuit("""
V1 1 0 dc 1; down
R1 1 2 1; right
R2 2 0_2 1; down
W 0 0_2; right
""")

        with self.assertWarns(Warning):
            new = cct.annotate_voltage(['R1'])
        self.assertEqual(str(new), str(cct.annotate_voltages(['R1'])),
                         "annotate_voltage")

        with self.assertWarns(Warning):
            new = cct.annotate_current(['R1'])
        self.assertEqual(str(new), str(cct.annotate_currents(['R1'])),
                         "annotate_current")
