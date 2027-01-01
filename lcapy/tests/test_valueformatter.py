from lcapy import *
from lcapy.valueformatter import value_formatter
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def check(self, style, value, string, latex):

        formatter = value_formatter(style)
        self.assertEqual(formatter.str(expr(value), 'V'), string)
        self.assertEqual(formatter.latex(expr(value), 'V'), latex)

    def test_complex(self):

        self.check('eng3', 3 + 4 * j, '3 + j4 V', r'3 + \mathrm{j}4\,\mathrm{V}')
        self.check('eng3', 3 - 4 * j, '3 - j4 V', r'3 - \mathrm{j}4\,\mathrm{V}')
        self.check('eng3', -3 - 4e-3 * j, '-3 - j4 mV',
                   r'-3 - \mathrm{j}4\,\mathrm{mV}')
        self.check('spice3', 3 - 4 * j, '3 - j4 V',
                   r'3 - \mathrm{j}4\,\mathrm{V}')
        self.check('ratfun', 3 - j / 2, '3 - j1/2 V',
                   r'3 - \mathrm{j}\frac{1}{2}\,\mathrm{V}')

    def test_imaginary(self):

        self.check('eng3', 4 * j, 'j4 V', r'\mathrm{j}4\,\mathrm{V}')
        self.check('eng3', -4 * j, '-j4 V', r'-\mathrm{j}4\,\mathrm{V}')

    def test_unit_imaginary(self):

        self.check('eng3', j, 'j V', r'\mathrm{j}\,\mathrm{V}')
        self.check('eng3', -j, '-j V', r'-\mathrm{j}\,\mathrm{V}')
        self.check('eng3', 2 + j, '2 + j V', r'2 + \mathrm{j}\,\mathrm{V}')
        self.check('eng3', 2 - j, '2 - j V', r'2 - \mathrm{j}\,\mathrm{V}')
        self.assertEqual(value_formatter('eng3').str(expr(j), ''), 'j')

    def test_unit_imaginary_scientific(self):

        self.check('sci3', 2 + j, '2.00E+00 + j1.00E+00V',
                   r'2.00 + \mathrm{j}1.00\,\mathrm{V}')
        self.check('sci3', 2 - j, '2.00E+00 - j1.00E+00V',
                   r'2.00 - \mathrm{j}1.00\,\mathrm{V}')
