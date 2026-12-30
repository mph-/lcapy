import copy
import pickle
import subprocess
import sys
import unittest

from lcapy import (
    C,
    Circuit,
    Equation,
    ExprDict,
    ExprList,
    ExprTuple,
    LSection,
    Matrix,
    R,
    admittance,
    current,
    expr,
    f,
    impedance,
    j,
    jomega,
    k,
    n,
    omega,
    phasor,
    s,
    symbol,
    t,
    transfer,
    uexpr,
    voltage,
    z,
)


class LcapyPickleTester(unittest.TestCase):
    """Unit tests for pickling and copying Lcapy expressions."""

    def test_pickle_circuit_impedance(self):
        cct = Circuit("""
        V1 1 0 {V(s)}; down
        R1 1 2; right
        C1 2 0_1; down
        W 0_1 0; left
        """)
        orig = cct.C1.Z

        for protocol in range(2, pickle.HIGHEST_PROTOCOL + 1):
            with self.subTest(protocol=protocol):
                loaded = pickle.loads(pickle.dumps(orig, protocol=protocol))
                self.assertIs(type(loaded), type(orig))
                self.assertEqual(loaded, orig)
                self.assertEqual(loaded.assumptions, orig.assumptions)
                self.assertEqual(loaded.units, orig.units)
                self.assertEqual(loaded + cct.R1.Z, orig + cct.R1.Z)

    def test_pickle_domains_assumptions_and_units(self):
        cases = [
            expr('x'),
            expr(5),
            uexpr('3 * x + 4', 'x'),
            3 * t + 1,
            1 / (s + 2),
            1 / (j * 2 * f + 1),
            1 / (j * omega + 1),
            1 / (jomega + 1),
            2 * n + 1,
            z / (z - 1),
            k + 1,
            phasor(3 * j + 4),
            voltage('10', nid='n1'),
            voltage(5 * t),
            current(2 / s, causal=True),
            impedance(1 / (s * expr('C1'))),
            admittance(s * expr('C1')),
            transfer(1 / (s + 1), causal=True),
        ]

        for orig in cases:
            with self.subTest(expr=repr(orig)):
                loaded = pickle.loads(pickle.dumps(orig))
                self.assertIs(type(loaded), type(orig))
                self.assertEqual(loaded, orig)
                self.assertEqual(loaded.assumptions, orig.assumptions)
                self.assertEqual(loaded.units, orig.units)

    def test_pickle_circuit_results_and_containers(self):
        cct = Circuit("""
        V1 1 0 {V(s)}; down
        R1 1 2; right
        C1 2 0_1; down
        W 0_1 0; left
        """)
        cct_mix = Circuit("""
        V1 1 0 {5 + 2 * cos(3 * t)}; down
        R1 1 2 10; right
        C1 2 0_1 1e-3; down
        W 0_1 0; left
        """)

        eq_cases = [
            cct.C1.V,
            cct.C1.I,
            cct.R1.V(s),
            cct[2].V(t),
            cct_mix[2].V,
            cct_mix.R1.I,
            ExprList([s, s + 1]),
            ExprTuple((t, t + 1)),
            ExprDict({'a': s, 'b': 1 / s}),
            Matrix([[1, s], [0, 1 / s]]),
            LSection(R('R1'), C('C1')),
        ]

        for orig in eq_cases:
            with self.subTest(obj=type(orig).__name__):
                loaded = pickle.loads(pickle.dumps(orig))
                self.assertIs(type(loaded), type(orig))
                self.assertEqual(loaded, orig)

        eqn = Equation(s + 1, 2)
        eqn_loaded = pickle.loads(pickle.dumps(eqn))
        self.assertIs(type(eqn_loaded), type(eqn))
        self.assertEqual(eqn_loaded.lhs, eqn.lhs)
        self.assertEqual(eqn_loaded.rhs, eqn.rhs)

        net = R('R1') + C('C1')
        net_loaded = pickle.loads(pickle.dumps(net))
        self.assertIs(type(net_loaded), type(net))
        self.assertEqual(net_loaded.Z, net.Z)

        ss = cct.ss
        ss_loaded = pickle.loads(pickle.dumps(ss))
        self.assertIs(type(ss_loaded), type(ss))
        self.assertEqual(ss_loaded.A, ss.A)
        self.assertEqual(ss_loaded.B, ss.B)

    def test_copy_and_deepcopy(self):
        orig = current(2 / (s + 1), causal=True)

        shallow = copy.copy(orig)
        self.assertIs(type(shallow), type(orig))
        self.assertEqual(shallow, orig)
        self.assertEqual(shallow.assumptions, orig.assumptions)
        self.assertEqual(shallow.units, orig.units)

        deep = copy.deepcopy(orig)
        self.assertIs(type(deep), type(orig))
        self.assertEqual(deep, orig)
        self.assertEqual(deep.assumptions, orig.assumptions)
        self.assertEqual(deep.units, orig.units)
        self.assertIsNot(deep.assumptions, orig.assumptions)

    def test_pickle_cross_process_symbols(self):
        r1 = symbol('R1')
        payload = pickle.dumps((
            3 * t + 1,
            1 / (r1 * s + 1),
            1 / (j * omega + 1),
            z / (z - 1),
        ))

        code = (
            "import pickle, sys; "
            "e_t, e_s, e_w, e_z = pickle.loads(sys.stdin.buffer.read()); "
            "from lcapy import t, s, omega, z, j, symbol; "
            "r1 = symbol('R1'); "
            "assert e_t == 3 * t + 1; "
            "assert e_t - (3 * t + 1) == 0; "
            "assert next(iter(e_t.sympy.free_symbols)) is t.sympy; "
            "assert e_s == 1 / (r1 * s + 1); "
            "assert s.sympy in e_s.sympy.free_symbols; "
            "assert r1.sympy in e_s.sympy.free_symbols; "
            "assert e_s.subs(s, 0) == 1; "
            "assert e_w == 1 / (j * omega + 1); "
            "assert next(iter(e_w.sympy.free_symbols)) is omega.sympy; "
            "assert e_z == z / (z - 1); "
            "assert next(iter(e_z.sympy.free_symbols)) is z.sympy"
        )

        proc = subprocess.run(
            [sys.executable, '-c', code],
            input=payload,
            capture_output=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode, 0,
            'Cross-process unpickle failed: %s' % proc.stderr.decode('utf-8', 'replace'),
        )

    def test_pickle_and_copy_circuit(self):
        """Lcapy: check circuits can be pickled and copied; see issue #101"""

        cct = Circuit("""
        V1 1 0 {5 + 2 * cos(3 * t)}; down
        R1 1 2 10; right
        W 2 3; right
        C1 3 0_1 C 2; down
        W 0_1 0; left
        """)
        # Cached results should not be saved.
        self.assertNotEqual(cct.R1.i, 0)

        for func in (lambda obj: pickle.loads(pickle.dumps(obj)),
                     copy.copy, copy.deepcopy):
            new = func(cct)
            self.assertIs(type(new), Circuit)
            self.assertEqual(new.netlist(), cct.netlist())
            self.assertEqual(new.cpts, cct.cpts)
            self.assertEqual(new.C1.v, cct.C1.v)

            new.add('R2 3 0 20')
            self.assertNotIn('R2', cct.cpts)

        self.assertEqual(pickle.loads(pickle.dumps(Circuit())).cpts, [])

    def test_pickle_cross_process_circuit(self):

        symbol('R_pickle', positive=False)
        cct = Circuit("""
        V1 1 0 {u(t)}
        R1 1 2 {R_pickle}
        R2 2 0""")

        code = (
            "import pickle, sys; "
            "cct = pickle.loads(sys.stdin.buffer.read()); "
            "sys.stdout.buffer.write(pickle.dumps(cct.R2.v))"
        )
        proc = subprocess.run(
            [sys.executable, '-c', code],
            input=pickle.dumps(cct),
            capture_output=True,
            check=False,
        )
        self.assertEqual(
            proc.returncode, 0,
            'Cross-process unpickle failed: %s' % proc.stderr.decode('utf-8', 'replace'),
        )
        self.assertEqual(pickle.loads(proc.stdout), cct.R2.v)

    def test_getattr_sympy_delegation_and_uninitialized(self):
        e = (s + 1) ** 2
        self.assertEqual(e.expand(), s**2 + 2 * s + 1)
        self.assertEqual(e.free_symbols, {s.sympy})

        state_dict = e.__getstate__()
        self.assertIn('sympy', state_dict)
        self.assertIn('assumptions', state_dict)
        self.assertIn('_units', state_dict)

        uninit = object.__new__(type(s))
        with self.assertRaises(AttributeError):
            _ = uninit.sympy
        with self.assertRaises(AttributeError):
            _ = uninit.expand
