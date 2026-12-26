from lcapy import rcParams
from lcapy.rcdefaults import rcdefaults
from tempfile import TemporaryDirectory
from os.path import join
import unittest


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def setUp(self):

        self.saved = dict(rcParams)

    def tearDown(self):

        for key, val in self.saved.items():
            rcParams[key] = val

    def test_rcparams_options(self):

        for key, default in rcdefaults.items():
            if not isinstance(default[1], tuple):
                continue
            for option in default[1]:
                rcParams[key] = option
                self.assertEqual(rcParams[key], option, key)
            with self.assertRaises(ValueError, msg=key):
                rcParams[key] = 'unknown'
            self.assertEqual(rcParams[key], default[1][-1], key)

    def test_rcparams_file(self):

        with TemporaryDirectory() as dirname:
            filename = join(dirname, 'lcapyrc')

            with open(filename, 'w') as fd:
                fd.write('schematics.style: european\n')
            rcParams.load(filename)
            self.assertEqual(rcParams['schematics.style'], 'european')

            with open(filename, 'w') as fd:
                fd.write('schematics.style: europaen\n')
            with self.assertRaises(ValueError):
                rcParams.load(filename)
