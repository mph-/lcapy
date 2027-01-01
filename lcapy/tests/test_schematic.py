from lcapy import *
import unittest
from tempfile import TemporaryDirectory
from lcapy.system import tmpfilename
from unittest.mock import patch


class LcapyTester(unittest.TestCase):

    """Unit tests for lcapy

    """

    def test_schematic1(self):

        a = R(1) + C(2)
        a.draw('tmp.tex')

        match = r"""\documentclass[a4paper]{standalone}
\usepackage{amsmath}
\usepackage{circuitikz}
\usetikzlibrary{fit, shapes, arrows, patterns, decorations.text, decorations.markings}

\begin{document}
\begin{tikzpicture}[scale=1.00, transform shape, /tikz/circuitikz/bipoles/length=1.50cm, american currents, american voltages, voltage dir=RP]
  \coordinate (1) at (0,0);
  \coordinate (2) at (2,0);
  \coordinate (3) at (2.5,0);
  \coordinate (0) at (4.5,0);
  \draw (1) to [R, l_=$1\,\Omega$, n=R1] (2);
  \draw (2) to (3);
  \draw (3) to [C, l_=$2\,\mathrm{F}$, n=C1] (0);
  \draw (1) node[ocirc] {};
  \draw (0) node[ocirc] {};
\end{tikzpicture}
\end{document}"""

        with open('tmp.tex') as tmpfile:
            content = tmpfile.read()
        if content != match:
            raise ValueError('Schematic mismatch')

    def test_schematic2(self):

        a = Circuit("""
R1 1 2 1; right
R2 2 3 2; right
C 1 3 3; right""")
        a.draw('tmp.tex')

        match = r"""\documentclass[a4paper]{standalone}
\usepackage{amsmath}
\usepackage{circuitikz}
\usetikzlibrary{fit, shapes, arrows, patterns, decorations.text, decorations.markings}

\begin{document}
\begin{tikzpicture}[scale=1.00, transform shape, /tikz/circuitikz/bipoles/length=1.50cm, american currents, american voltages, voltage dir=RP]
  \coordinate (1) at (0,0);
  \coordinate (2) at (2,0);
  \coordinate (3) at (4,0);
  \draw (1) to [R, l_={$R_{1}$=$1\,\Omega$}, n=R1] (2);
  \draw (2) to [R, l_={$R_{2}$=$2\,\Omega$}, n=R2] (3);
  \draw (1) to [C, l_={$C$=$3\,\mathrm{F}$}, n=C] (3);
  \draw (1) node[circ] {};
  \draw (2) node[circ] {};
  \draw (3) node[circ] {};
  \draw[anchor=south east] (1) node {1};
  \draw[anchor=south east] (2) node {2};
  \draw[anchor=south east] (3) node {3};
\end{tikzpicture}
\end{document}"""

        with open('tmp.tex') as tmpfile:
            content = tmpfile.read()
        if content != match:
            raise ValueError('Schematic mismatch')

    def test_redraw_schematic(self):

        sch = Circuit('R1 1 2; right\nR2 2 3; right').sch
        first = sch._tikz_draw(draw_nodes='all', label_nodes='all')
        self.assertEqual(first.count('(2) node[circ]'), 1)
        self.assertEqual(first.count('(2) node {2}'), 1)
        self.assertEqual(sch._tikz_draw(draw_nodes='all', label_nodes='all'),
                         first)

    def test_notebook_svg_fallback(self):

        sch = Circuit('R1 1 2; right\n').sch
        with TemporaryDirectory() as tmp, \
                patch('lcapy.schematic.tmpfilename',
                      side_effect=lambda ext: tmpfilename(ext, tmp)), \
                patch('builtins.get_ipython', create=True) as ipython, \
                patch.object(sch, 'tikz_draw') as draw, \
                patch('lcapy.schematic.png_image_size', return_value=(1, 1)), \
                patch('IPython.display.display_png') as display:
            ipython.return_value.config = {'IPKernelApp': {'connection_file': 'test'}}
            draw.side_effect = [RuntimeError('pdf2svg missing'), None]
            with self.assertWarnsRegex(UserWarning, 'using PNG: pdf2svg missing'):
                sch.draw(svg=True)
        self.assertTrue(draw.call_args_list[0][0][0].endswith('.svg'))
        self.assertTrue(draw.call_args_list[1][0][0].endswith('.png'))
        display.assert_called_once()

    def test_network_node_positions1(self):

        a = R(1) + C(2)
        sch = a.sch()
        sch._positions_calculate()
        nodes = sch.nodes

        self.assertEqual(nodes['1'].pos.x, 0, '1 x')
        self.assertEqual(nodes['2'].pos.x, 2, '2 x')
        self.assertEqual(nodes['3'].pos.x, 2.5, '3 x')
        self.assertEqual(nodes['0'].pos.x, 4.5, '0 x')

    def test_network_node_positions2(self):

        a = (R(1) + C(2)) | L(3)
        sch = a.sch()
        sch._positions_calculate()
        nodes = sch.nodes

        self.assertEqual(nodes['1'].pos.x, 0, '1 x')
        self.assertEqual(nodes['2'].pos.x, 0.5, '2 x')
        self.assertEqual(nodes['3'].pos.x, 5, '3 x')
        self.assertEqual(nodes['4'].pos.x, 0.5, '4 x')
        self.assertEqual(nodes['5'].pos.x, 5, '5 x')
        self.assertEqual(nodes['6'].pos.x, 2.5, '6 x')
        self.assertEqual(nodes['7'].pos.x, 3, '7 x')
        self.assertEqual(nodes['8'].pos.x, 0.5, '8 x')
        self.assertEqual(nodes['9'].pos.x, 5, '9 x')
        self.assertEqual(nodes['0'].pos.x, 5.5, '0 x')

    def test_network_danglin3(self):

        a = Circuit("""
R1 1 2; right
R2 2 3; right
R3 2 5; down
R4 4 5; right=2
R5 5 6; right
R6 5 7; down
R7 7 8; right=2, fixed""")

        sch = a.sch
        sch._positions_calculate()
        nodes = sch.nodes

        self.assertEqual(nodes['1'].pos.x, 2, '1 x')
        self.assertEqual(nodes['2'].pos.x, 4, '2 x')
        self.assertEqual(nodes['3'].pos.x, 6, '3 x')
        self.assertEqual(nodes['4'].pos.x, 0, '4 x')
        self.assertEqual(nodes['5'].pos.x, 4, '5 x')
        self.assertEqual(nodes['6'].pos.x, 6, '6 x')
        self.assertEqual(nodes['7'].pos.x, 4, '7 x')
        self.assertEqual(nodes['8'].pos.x, 8, '8 x')

    def test_mutual_coupling_side_by_side(self):

        sch = Circuit("""
V 1 0; down
R1 1 2; right
L1 2 0_2; down
W 0 0_2; right
L2 3 0_3; down
R2 3 4; right
R3 4 0_4; down
W 0_3 0_4; right
K1 L1 L2 0.5""").sch
        s = sch._tikz_draw()
        nodes = sch.nodes

        self.assertEqual(nodes['2'].pos.x, 2, '2 x')
        self.assertEqual(nodes['3'].pos.x, 2.8, '3 x')
        self.assertEqual(nodes['2'].pos.y, nodes['3'].pos.y, '3 y')
        self.assertEqual(nodes['0_2'].pos.y, nodes['0_3'].pos.y, '0_3 y')
        self.assertNotIn('bend left', s)

    def test_mutual_coupling_reversed(self):

        # L1 is on the left but the coupling names L2 first.
        inductors = """
L1 2 0_2; down
W 0_2 0_3; right
L2 3 0_3; down
K1 L2 L1 0.5"""

        source = """
V 1 0; down
R1 1 2; right
W 0 0_2; right"""

        load = """
W 3 4; right
R2 4 0_4; down
W 0_3 0_4; right"""

        # This is taller than the source.
        load2 = """
W 3 4; right
R2 4 5; down
R3 5 0_4; down
W 0_3 0_4; right"""

        for netlist, height in ((inductors, 2),
                                (source + inductors + load, 2),
                                (source + inductors + load2, 4)):

            sch = Circuit(netlist).sch
            s = sch._tikz_draw()
            nodes = sch.nodes

            self.assertEqual(nodes['3'].pos.x - nodes['2'].pos.x, 2, '3 x')
            self.assertEqual(nodes['0_3'].pos.x, nodes['3'].pos.x, '0_3 x')
            self.assertEqual(nodes['2'].pos.y, height, '2 y')
            self.assertEqual(nodes['3'].pos.y, height, '3 y')
            self.assertEqual(nodes['0_2'].pos.y, 0, '0_2 y')
            self.assertEqual(nodes['0_3'].pos.y, 0, '0_3 y')
            self.assertIn('arc(45:135:0.48)', s)
            self.assertNotIn('bend left', s)

    def test_mutual_coupling_not_side_by_side(self):

        vertical = """
Vs 1 0 ac; down
Rs 1 2; right=1.5
R1 2 3; down
L1 3 4; down
R2 4 5; down
L2 5 6; down
W 0 6; right
W 4 7; right
Rl 7 8; down
W 6 8; right"""

        horizontal = """
V 1 0; down
L1 1 2; right
L2 2 3; right
R 3 0_3; down
W 0 0_3; right"""

        orthogonal = """
V 1 0; down
L1 1 2; right
L2 2 0_2; down
W 0 0_2; right"""

        for netlist, ends in ((vertical, ('(3,5)', '(3,1)')),
                              (horizontal, ('(1,2)', '(3,2)')),
                              (orthogonal, ('(1,2)', '(2,1)'))):

            sch1 = Circuit(netlist).sch
            sch1._positions_calculate()

            sch2 = Circuit(netlist + '\nK1 L1 L2 0.5').sch
            s = sch2._tikz_draw()

            # The coupling must not alter the layout.
            for name, node in sch1.nodes.items():
                self.assertEqual(sch2.nodes[name].pos.x, node.pos.x, name)
                self.assertEqual(sch2.nodes[name].pos.y, node.pos.y, name)

            lines = [line for line in s.split('\n') if 'bend left' in line]
            self.assertEqual(len(lines), 1)
            self.assertIn(ends[0] + ' to[bend left]', lines[0])
            self.assertIn('{$0.5$} ' + ends[1], lines[0])

    def test_mutual_coupling_overlapping_inductors(self):

        # The common node aligns the inductors on top of each other.
        s = Circuit("""
L1 1 0; down
L2 2 0; down
K1 L1 L2 0.5""").sch._tikz_draw()

        self.assertIn('n=L1', s)
        self.assertIn('n=L2', s)
        self.assertNotIn('(K1)', s)
