from lcapy import *
import unittest
from sympy import Rational


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_LSection(self):
        """Check LSection

        """
        a = LSection(R(10), R(30))

        self.assertEqual(a.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(a.Igain12, -1, "Igain12 incorrect.")
        self.assertEqual(a.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(a.Z2oc, impedance(30), "Z2oc incorrect.")
        self.assertEqual(a.Z1sc, impedance(10), "Z1sc incorrect.")
        self.assertEqual(a.Z2sc, impedance(7.5), "Z2sc incorrect.")
        self.assertEqual(a.Vgain(1, 2), 0.75, "Vgain 1->2 incorrect.")
        self.assertEqual(a.Vgain(2, 1), 1, "Vgain 2->1 incorrect.")
        self.assertEqual(a.Igain(1, 2), -1, "Igain 1->2 incorrect.")
        self.assertEqual(a.Igain(2, 1), -0.75, "Igain 2->1 incorrect.")
        self.assertEqual(
            a.Vresponse(Vdc(1), 1, 2), voltage(0.75 / s), "Vresponse 1->2 incorrect.")
        self.assertEqual(
            a.Vresponse(Vdc(1), 2, 1), voltage(1 / s), "Vresponse 2->1 incorrect.")
        self.assertEqual(
            a.Iresponse(Idc(1), 1, 2), current(-1 / s), "Iresponse 1->2 incorrect.")
        self.assertEqual(
            a.Iresponse(Idc(1), 2, 1), current(-0.75 / s), "Iresponse 2->1 incorrect.")

        b = a.load(R(30))
        self.assertEqual(b.Z, impedance(25), "R loaded Z incorrect.")
        self.assertEqual(b.Voc.dc, 0, "R loaded V incorrect.")

        c = a.load(R(30) + Vdc(5))
        self.assertEqual(c.Z, impedance(25), "T loaded Z incorrect.")
        self.assertEqual(c.Voc(s), voltage(2.5 / s), "T loaded V incorrect.")

        d = LSection(R(10), R(30) + Vdc(6))
        self.assertEqual(d.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(d.Igain12, -1, "Igain12 incorrect.")
        self.assertEqual(d.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(d.Z2oc, impedance(30), "Z2oc incorrect.")
        self.assertEqual(d.V1oc, voltage(6 / s), "V1oc incorrect.")
        self.assertEqual(d.V2oc, voltage(6 / s), "V2oc incorrect.")
        self.assertEqual(d.I1sc, 0 / s, "I2sc incorrect.")
        self.assertEqual(d.I2sc, current(-0.2 / s), "I2sc incorrect.")

        e = d.chain(Series(R(10)))
        self.assertEqual(e.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(e.Z2oc, impedance(40), "Z2oc incorrect.")
        self.assertEqual(e.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(e.Igain12, -0.75, "Igain12 incorrect.")

    def test_Shunt_parallel(self):
        """Check Shunts in parallel

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.chain(Shunt(R(30)))
        self.assertEqual(b.Z1oc, impedance(7.5), "Z1oc incorrect.")
        self.assertEqual(b.Z2oc, impedance(7.5), "Z2oc incorrect.")
        self.assertEqual(b.V1oc, voltage(3.75 / s), "V1oc incorrect.")
        self.assertEqual(b.V2oc, voltage(3.75 / s), "V2oc incorrect.")

    def test_Series_series(self):
        """Check Series in series

        """

        a = Series(R(10) + Vdc(5))
        b = a.chain(Series(R(30)))
        self.assertEqual(b.Y1sc, admittance(0.025), "Y1sc incorrect.")
        self.assertEqual(b.Y2sc, admittance(0.025), "Y2sc incorrect.")
        # This needs some thinking...
        # self.assertEqual(b.I1sc, -0.125 / s, "I1sc incorrect.")
        # self.assertEqual(b.I2sc, 0.125 / s, "I2sc incorrect.")

        c = a.chain(a)

    def test_LSection_models(self):
        """Check LSection models

        """
        a = LSection(R(10) + Vdc(5), R(20))

        self.assertEqual(a.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(a.Bparams.B12, -10, "incorrect B12.")
        # Note, -1 / 20 = -0.5 cannot be represented exactly as a float
        self.assertEqual(a.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(a.Bparams.B22, 1.5, "incorrect B22.")

        b = a.Zmodel

        self.assertEqual(b.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(b.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(b.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(b.Bparams.B22, 1.5, "incorrect B22.")

        c = a.Ymodel

        self.assertEqual(c.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(c.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(c.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(c.Bparams.B22, 1.5, "incorrect B22.")

        d = a.Hmodel

        self.assertEqual(d.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(d.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(d.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(d.Bparams.B22, 1.5, "incorrect B22.")

    def test_load(self):
        """Check load

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.load(R(30))

        self.assertEqual(b.Z, impedance(7.5), "Shunt loaded R incorrect Z.")

    def test_open_circuit(self):
        """Check open_circuit

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.open_circuit()

        self.assertEqual(b.Z, impedance(10), "incorrect Z.")
        self.assertEqual(b.Voc(s), voltage(5 / s), "incorrect V.")

    def test_short_circuit(self):
        """Check short_circuit

        """

        a = Series(R(10) + Vdc(5))
        b = a.short_circuit()

        self.assertEqual(b.Z, impedance(10), "incorrect Z.")
        self.assertEqual(b.Voc(s), voltage(5 / s), "incorrect V.")

    def test_Shunt(self):
        """Check Shunt

        """
        a = Shunt(R(10) + Vdc(5))
        self.assertEqual(a.Z1oc, impedance(10), "Z1oc incorrect.")
        self.assertEqual(a.Z2oc, impedance(10), "Z2oc incorrect.")
        self.assertEqual(a.V2oc, voltage(5 / s), "V2oc incorrect.")
        self.assertEqual(a.V1oc, voltage(5 / s), "V1oc incorrect.")
        # Cannot determine I1sc, I2sc, Ymn

        b = a.chain(Shunt(R(30)))
        self.assertEqual(b.Z1oc, impedance(7.5), "Z1oc incorrect.")
        self.assertEqual(b.Z2oc, impedance(7.5), "Z2oc incorrect.")
        self.assertEqual(b.V2oc, voltage(3.75 / s), "V2oc incorrect.")
        self.assertEqual(b.V1oc, voltage(3.75 / s), "V1oc incorrect.")

        c = a.chain(Series(R(30)))
        self.assertEqual(c.Z1oc, impedance(10), "Z1oc incorrect.")
        self.assertEqual(c.Z2oc, impedance(40), "Z2oc incorrect.")
        self.assertEqual(c.V1oc, voltage(5 / s), "V1oc incorrect.")

        self.assertEqual(c.V2oc, voltage(5 / s), "V2oc incorrect.")
        self.assertEqual(c.I1sc, current(-0.5 / s), "I1sc incorrect.")
        self.assertEqual(c.I2sc, current(0 / s), "I2sc incorrect.")

        d = Shunt(R(10)).chain(Series(R(30)))

    def test_Series(self):
        """Check Series

        """
        a = Series(R(10) + Vdc(5))
        self.assertEqual(a.Y1sc, admittance(0.1), "Y1sc incorrect.")
        self.assertEqual(a.Y2sc, admittance(0.1), "Y2sc incorrect.")
        self.assertEqual(a.I1sc, current(0.5 / s), "I1sc incorrect.")
        self.assertEqual(a.I2sc, current(-0.5 / s), "I2sc incorrect.")
        # Cannot determine V1oc, V2oc, Zmn

    def test_LSection(self):
        """Check LSection

        """
        a = LSection(R(10), R(30))

        self.assertEqual(a.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(a.Igain12, -1, "Igain12 incorrect.")
        self.assertEqual(a.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(a.Z2oc, impedance(30), "Z2oc incorrect.")
        self.assertEqual(a.Z1sc, impedance(10), "Z1sc incorrect.")
        self.assertEqual(a.Z2sc, impedance(7.5), "Z2sc incorrect.")
        self.assertEqual(a.Vgain(1, 2), 0.75, "Vgain 1->2 incorrect.")
        self.assertEqual(a.Vgain(2, 1), 1, "Vgain 2->1 incorrect.")
        self.assertEqual(a.Igain(1, 2), -1, "Igain 1->2 incorrect.")
        self.assertEqual(a.Igain(2, 1), -0.75, "Igain 2->1 incorrect.")
        self.assertEqual(
            a.Vresponse(Vdc(1), 1, 2), voltage(0.75 / s), "Vresponse 1->2 incorrect.")
        self.assertEqual(
            a.Vresponse(Vdc(1), 2, 1), voltage(1 / s), "Vresponse 2->1 incorrect.")
        self.assertEqual(
            a.Iresponse(Idc(1), 1, 2), current(-1 / s), "Iresponse 1->2 incorrect.")
        self.assertEqual(
            a.Iresponse(Idc(1), 2, 1), current(-0.75 / s), "Iresponse 2->1 incorrect.")

        b = a.load(R(30))
        self.assertEqual(b.Z, impedance(25), "R loaded Z incorrect.")
        self.assertEqual(b.Voc.dc, 0, "R loaded V incorrect.")

        c = a.load(R(30) + Vdc(5))
        self.assertEqual(c.Z, impedance(25), "T loaded Z incorrect.")
        self.assertEqual(c.Voc(s), voltage(2.5 / s), "T loaded V incorrect.")

        d = LSection(R(10), R(30) + Vdc(6))
        self.assertEqual(d.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(d.Igain12, -1, "Igain12 incorrect.")
        self.assertEqual(d.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(d.Z2oc, impedance(30), "Z2oc incorrect.")
        self.assertEqual(d.V1oc, voltage(6 / s), "V1oc incorrect.")
        self.assertEqual(d.V2oc, voltage(6 / s), "V2oc incorrect.")
        self.assertEqual(d.I1sc, current(0 / s), "I2sc incorrect.")
        self.assertEqual(d.I2sc, current(-0.2 / s), "I2sc incorrect.")

        e = d.chain(Series(R(10)))
        self.assertEqual(e.Z1oc, impedance(40), "Z1oc incorrect.")
        self.assertEqual(e.Z2oc, impedance(40), "Z2oc incorrect.")
        self.assertEqual(e.Vgain12, 0.75, "Vgain12 incorrect.")
        self.assertEqual(e.Igain12, -0.75, "Igain12 incorrect.")

    def test_Shunt_parallel(self):
        """Check Shunts in parallel

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.chain(Shunt(R(30)))
        self.assertEqual(b.Z1oc, impedance(7.5), "Z1oc incorrect.")
        self.assertEqual(b.Z2oc, impedance(7.5), "Z2oc incorrect.")
        self.assertEqual(b.V1oc, voltage(3.75 / s), "V1oc incorrect.")
        self.assertEqual(b.V2oc, voltage(3.75 / s), "V2oc incorrect.")

    def test_Series_series(self):
        """Check Series in series

        """

        a = Series(R(10) + Vdc(5))
        b = a.chain(Series(R(30)))
        self.assertEqual(b.Y1sc, admittance(0.025), "Y1sc incorrect.")
        self.assertEqual(b.Y2sc, admittance(0.025), "Y2sc incorrect.")
        # The following fail and need some thinking...
        # self.assertEqual(b.I1sc, -0.125 / s, "I1sc incorrect.")
        # self.assertEqual(b.I2sc, 0.125 / s, "I2sc incorrect.")

    def test_load(self):
        """Check load

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.load(R(30))

        self.assertEqual(b.Z, impedance(7.5), "Shunt loaded R incorrect Z.")

    def test_open_circuit(self):
        """Check open_circuit

        """

        a = Shunt(R(10) + Vdc(5))
        b = a.open_circuit()

        self.assertEqual(b.Z, impedance(10), "incorrect Z.")
        self.assertEqual(b.Voc(s), voltage(5 / s), "incorrect V.")

    def test_short_circuit(self):
        """Check short_circuit

        """

        a = Series(R(10) + Vdc(5))
        b = a.short_circuit()

        self.assertEqual(b.Z, impedance(10), "incorrect Z.")
        self.assertEqual(b.Voc(s), voltage(5 / s), "incorrect V.")

    def test_LSection_models(self):
        """Check LSection models

        """
        a = LSection(R(10) + Vdc(5), R(20))

        self.assertEqual(a.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(a.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(a.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(a.Bparams.B22, 1.5, "incorrect B22.")

        b = a.Zmodel

        self.assertEqual(b.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(b.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(b.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(b.Bparams.B22, 1.5, "incorrect B22.")

        c = a.Ymodel

        self.assertEqual(c.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(c.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(c.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(c.Bparams.B22, 1.5, "incorrect B22.")

        d = a.Hmodel

        self.assertEqual(d.Bparams.B11, 1, "incorrect B11.")
        self.assertEqual(d.Bparams.B12, -10, "incorrect B12.")
        self.assertEqual(d.Bparams.B21, Rational(-1) / 20, "incorrect B21.")
        self.assertEqual(d.Bparams.B22, 1.5, "incorrect B22.")

    def test_transforms(self):

        A = AMatrix.generic()
        self.assertEqual(A.Aparams.Aparams.simplify(), A, "A.Aparams.Aparams")
        self.assertEqual(A.Bparams.Aparams.simplify(), A, "A.Bparams.Aparams")
        self.assertEqual(A.Gparams.Aparams.simplify(), A, "A.Gparams.Aparams")
        self.assertEqual(A.Hparams.Aparams.simplify(), A, "A.Hparams.Aparams")
        self.assertEqual(A.Sparams.Aparams.simplify(), A, "A.Sparams.Aparams")
        self.assertEqual(A.Tparams.Aparams.simplify(), A, "A.Tparams.Aparams")
        self.assertEqual(A.Yparams.Aparams.simplify(), A, "A.Yparams.Aparams")
        self.assertEqual(A.Zparams.Aparams.simplify(), A, "A.Zparams.Aparams")

        Z = ZMatrix.generic()
        self.assertEqual(Z.Aparams.Zparams.simplify(), Z, "Z.Aparams.Zparams")
        self.assertEqual(Z.Bparams.Zparams.simplify(), Z, "Z.Bparams.Zparams")
        self.assertEqual(Z.Gparams.Zparams.simplify(), Z, "Z.Gparams.Zparams")
        self.assertEqual(Z.Hparams.Zparams.simplify(), Z, "Z.Hparams.Zparams")
        self.assertEqual(Z.Sparams.Zparams.simplify(), Z, "Z.Sparams.Zparams")
        self.assertEqual(Z.Tparams.Zparams.simplify(), Z, "Z.Tparams.Zparams")
        self.assertEqual(Z.Yparams.Zparams.simplify(), Z, "Z.Yparams.Zparams")
        self.assertEqual(Z.Zparams.Zparams.simplify(), Z, "Z.Zparams.Zparams")

    def test_twoport_print(self):

        a = Series(C(1)).chain(Shunt(L(2))).chain(Series(R(3)))
        self.assertEqual(
            a.pretty(), 'Chain(Chain(Series(C(1)), Shunt(L(2))), Series(R(3)))', 'pretty')
        self.assertEqual(
            str(a), 'Chain(Chain(Series(C(1)), Shunt(L(2))), Series(R(3)))', 'str')
        self.assertEqual(
            repr(a), 'Chain(Chain(Series(C(1)), Shunt(L(2))), Series(R(3)))', 'repr')
        self.assertEqual(a.latex(
        ), '\\mathrm{Chain}(\\mathrm{Chain}(\\mathrm{Series}(\\mathrm{C}(1)), \\mathrm{Shunt}(\\mathrm{L}(2))), \\mathrm{Series}(\\mathrm{R}(3)))', 'latex')

    def test_params(self):

        attrs = ('Z1sc', 'Z1oc', 'Z2sc', 'Z2oc', 'Vgain12',
                 'Vgain21', 'Igain12', 'Igain21')

        models = ('Aparams', 'Bparams', 'Gparams',
                  'Hparams', 'Yparams', 'Zparams')

        a = TSection(R(1), R(2), R(3))

        vals = {}

        for attr in attrs:
            vals[attr] = getattr(a, attr)

        for model in models:
            params = getattr(a, model)
            for attr in attrs:
                self.assertEqual(vals[attr], getattr(
                    params, attr), 'Mismatch for %s.%s' % (model, attr))

    def test_circuit_to_ladder(self):

        a = Circuit("""
P1 1 2; down=1.5
W1 1 3; right
C1 3 4; down=1.5
W2 4 2; left
R1 3 5; right=1.5
W3 4 6; right=1.5
C2 5 6; down=1.5
R2 5 7; right=1.5
W4 6 8; right=1.5
P2 7 8; down=1.5
""")
        l = a.ladder('P1', 'P2')
        self.assertEqual(l.args[0].C, C('C1').C, 'args[0]')

        Vgain1 = l.voltage_gain.simplify()
        Vgain = expr('1 / (C2 * R1 * s + 1)')

        self.assertEqual(Vgain, Vgain1, 'voltage gain')

    def test_circuit_to_alt_ladder(self):

        a = Circuit("""
R1 3 5; right=1.5
W3 4 6; right=1.5
R2 5 7; right=1.5
W4 6 8; right=1.5
P2 7 8; down=1.5
P1 3 4; down=1.5
C1 5 6; down=1.5
""")
        l = a.ladder('P1', 'P2')
        self.assertEqual(l.args[0].R, R('R1').R, 'args[0]')

        Vgain1 = l.voltage_gain.simplify()
        Vgain = expr('1 / (C1 * R1 * s + 1)')

        self.assertEqual(Vgain, Vgain1, 'voltage gain')

    def test_circuit_to_ladder_parallel_cpts(self):
        """Check the example of ladder() in the documentation"""

        cct = Circuit('R1 1 3\nL1 3 4\nC1 4 0\nR2 4 0\n'
                      'R3 4 9\nL2 9 10\nC2 10 0\nR4 10 0')
        self.assertEqual(str(cct.ladder(1, 0, 10, 0)),
                         "Ladder(Ser(R('R1'), L('L1')), Par(C('C1'), R('R2')),"
                         " Ser(R('R3'), L('L2')), Par(C('C2'), R('R4')))")
        self.assertEqual(cct.ladder(1, 0, 4, 0).voltage_gain.simplify(),
                         expr('R2 / (R2 + (L1 * s + R1) * (C1 * R2 * s + 1))'
                              ).simplify())

        # The names of the dummy wires in the circuit graph start with W too.
        cct = Circuit('West.R1 1 2 1\nR2 2 0 1\nR3 2 0 1')
        self.assertEqual(cct.ladder(1, 0, 2, 0).voltage_gain, expr('1 / 3'))

    def test_circuit_to_ladder_cpt_direction(self):
        """Check that the nodes of a component can be in any order"""

        nets = (('R1 1 2', 'R1 2 1'), ('C1 2 5', 'C1 5 2'),
                ('L1 5 0', 'L1 0 5'), ('R2 2 3', 'R2 3 2'),
                ('C2 3 0', 'C2 0 3'), ('R3 3 0', 'R3 0 3'))
        ladder = Circuit('\n'.join(net[0] for net in nets)).ladder(1, 0, 3, 0)

        for m in range(len(nets)):
            net = '\n'.join(net[n == m] for n, net in enumerate(nets))
            self.assertEqual(str(Circuit(net).ladder(1, 0, 3, 0)),
                             str(ladder), net)

        # The sign of the source or initial condition would be wrong.
        for net in ('R1 1 2\nV1 5 2 7\nR2 5 0\nR3 2 3\nC1 3 0',
                    'R1 1 2\nC1 2 0\nR2 2 3\nC2 0 3 1 5'):
            self.assertIsNone(Circuit(net).ladder(1, 0, 3, 0), net)

    def test_ZMatrix_Lsection(self):
        """Check ZMatrix.Lsection"""

        from lcapy.twoport import ZMatrix

        Z1 = impedance('Z1')
        Z2 = impedance('Z2')
        Z = ZMatrix.Lsection(Z1, Z2)

        self.assertEqual(Z, ZMatrix(((Z1 + Z2, Z2), (Z2, Z2))),
                         "ZMatrix.Lsection incorrect.")
        self.assertEqual(Z, ZMatrix.Tsection(Z1, Z2, 0),
                         "ZMatrix.Lsection not a Tsection with Z3=0.")

    def test_wye_delta(self):
        """Check conversion between T and pi sections"""

        from lcapy.twoport import AMatrix, ZMatrix

        # These are different so that the order is checked.
        T1 = TSection(R(1), R(2), R(3))
        P1 = T1.Pisection()
        self.assertEqual(P1, PiSection(R(Rational(11, 3)), R(Rational(11, 2)),
                                       R(11)), "Pisection")
        self.assertEqual(P1.Tsection(), T1, "Tsection")

        T2 = TSection(R('R1'), C('C1'), L('L1'))
        P2 = T2.Pisection()
        self.assertEqual(P2.Zparams.simplify(), T2.Zparams.simplify(),
                         "Pisection Zparams")
        self.assertEqual(P2.Tsection().Zparams.simplify(),
                         T2.Zparams.simplify(), "Tsection Zparams")

        Z = [impedance('Z%d * s' % i) for i in (1, 2, 3)]
        self.assertEqual(ZMatrix.Pisection(*Z).simplify(),
                         AMatrix.Pisection(*Z).Zparams.simplify(),
                         "ZMatrix.Pisection")

        with self.assertRaises(ValueError):
            TSection(R(1) + Vdc(2), R(2), R(3)).Pisection()
    def test_BMatrix_sections(self):
        """Check BMatrix.Lsection and BMatrix.Tsection"""

        from lcapy.twoport import BMatrix, ZMatrix

        Z1 = impedance('Z1')
        Z2 = impedance('Z2')
        Z3 = impedance('Z3')

        self.assertEqual(BMatrix.Lsection(Z1, Z2).Zparams.simplify(),
                         ZMatrix.Lsection(Z1, Z2), "BMatrix.Lsection")
        self.assertEqual(BMatrix.Tsection(Z1, Z2, Z3).Zparams.simplify(),
                         ZMatrix.Tsection(Z1, Z2, Z3), "BMatrix.Tsection")

    def test_amplifier_params(self):
        """Check the amplifier B matrices against their G and H matrices"""

        from lcapy.twoport import BMatrix

        Af = 10
        Ar = Rational(1, 1000)
        immittance1 = Rational(1, 100)
        immittance2 = 5
        expected = ((immittance1, Ar), (Af, immittance2))

        voltage = BMatrix.voltage_amplifier(Af, Ar, immittance1, immittance2)
        current = BMatrix.current_amplifier(Af, Ar, immittance1, immittance2)

        for params in (voltage.Gparams, current.Hparams):
            for row in range(2):
                for col in range(2):
                    self.assertEqual(params[row, col].sympy,
                                     expected[row][col])

        self.assertEqual(IdealCurrentAmplifier(3).Igain12.sympy, 3)

    def test_reverse_gains(self):
        """Check reverse gains do not depend on the parameters used"""

        from lcapy.twoport import ZMatrix

        # This is not reciprocal, so mixing up Z12 and Z21 is detected.
        Z = ZMatrix(((5, 2), (3, 7)))

        for name in 'ABGHSTYZ':
            params = getattr(Z, name + 'params')
            # I1 / I2 for V1 = 0 is -Z12 / Z11
            self.assertEqual(params.reverse_current_gain.sympy, Rational(-2, 5),
                             "%s reverse_current_gain" % name)
            # I1 / V2 for V1 = 0 is Y12 = -Z12 / det(Z)
            self.assertEqual(params.reverse_transadmittance.sympy, Rational(-2, 29),
                             "%s reverse_transadmittance" % name)

    # Sources of the two-port models for R1 1 2 2; V1 2 3 s 5; R2 3 0 3;
    # R3 3 5 7; V2 5 4 s 11.  This is described by
    # V1 = 5 * I1 + 3 * I2 + 5 and V2 = 3 * I1 + 10 * I2 - 11.
    model_sources = {'A': (Rational(70, 3), Rational(11, 3)),
                     'B': (Rational(-83, 3), Rational(5, 3)),
                     'G': (-1, -14),
                     'H': (Rational(83, 10), Rational(11, 10)),
                     'Y': (Rational(-83, 41), Rational(70, 41)),
                     'Z': (5, -11)}

    def test_model_sources(self):
        """Check the sources when converting between two-port models"""

        from lcapy import twoport

        Z = twoport.ZMatrix(((5, 3), (3, 10)))

        for name1, sources1 in self.model_sources.items():
            cls = getattr(twoport, 'TwoPort%sModel' % name1)
            tp = cls(getattr(Z, name1 + 'params'), None, None, None,
                     *sources1)
            for name2, sources2 in self.model_sources.items():
                tp2 = getattr(tp, name2 + 'model')
                self.assertEqual(tuple(x.sympy for x in tp2.sources),
                                 sources2, '%s -> %s' % (name1, name2))

    def test_circuit_twoport_sources(self):
        """Check the sources of the two-port models of a circuit"""

        cct = Circuit("""
R1 1 2 2
V1 2 3 s 5
R2 3 0 3
R3 3 5 7
V2 5 4 s 11""")

        for name, sources in self.model_sources.items():
            tp = cct.twoport(1, 0, 4, 0, model=name)
            self.assertEqual(tuple(x.sympy for x in tp.sources), sources,
                             name)

    def test_circuit_Tparams(self):
        """Check Tparams for a circuit"""

        cct = Circuit('R1 1 2 2\nR2 2 0 3\nR3 2 3 7')
        self.assertEqual(cct.Tparams(1, 0, 3, 0).Zparams.simplify(),
                         cct.Zparams(1, 0, 3, 0), "Tparams")
