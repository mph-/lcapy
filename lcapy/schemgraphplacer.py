"""
This module performs schematic component placement using a graph algorithm.

Copyright 2021--2023 Michael Hayes, UCECE
"""

from .schemgraph import Graph
from .schemmisc import Pos
from .schemplacerbase import SchemPlacerBase

# Components are positioned using two graphs; one graph for
# the x direction and the other for the y direction.
#
# There is a naming confusion.  We have network nodes (electrical
# nodes) and nodes in the graph used for component placement.
# Let's call the latter gnodes.  The names of these gnodes are a
# tuple of the common electrical nodes.
#
# x and y component positioning are performed independently.  Let's
# consider the x or horizontal positioning.  There are three stages:
#   1. Component nodes that share a y position are linked; this can
#      occur, for example, for a vertically oriented component.
#      This helps to reduce the size of the graph.
#   2. The x positions of the components are used to determine the
#      graph edges.
#   3. The longest path through the graph is found and the x positions
#      of the nodes are assigned based on the distance along the
#      longest path.


class SchemGraphPlacer(SchemPlacerBase):

    def __init__(self, elements, nodes, debug=0):

        self.elements = elements
        self.nodes = nodes
        self.debug = debug

        self.xgraph = Graph('horizontal', nodes, debug)
        self.ygraph = Graph('vertical', nodes, debug)

    def _xplace(self, elt):

        if elt.type == 'K' and elt.swapped:
            n1, n2, n3, n4 = elt.nodes
            cnodes = self.xgraph.cnodes
            if cnodes[n1.name] != cnodes[n3.name]:
                # The other components dictate the distance between the
                # inductors.
                return
        super(SchemGraphPlacer, self)._xplace(elt)

    def _check_couplings(self):
        """Determine which node positions the mutual couplings constrain.

        The inductors of a mutual coupling are drawn side by side, like a
        transformer, with the first inductor on the left.  If the other
        components put it on the right, the mutual coupling must not
        constrain the distance between the inductors.  If the inductors
        cannot be side by side, for example, if they are in series, the
        mutual coupling must not constrain any node position."""

        couplings = [elt for elt in self.elements.values()
                     if elt.type == 'K' and not elt.ignore and not elt.free]

        for elt in couplings:
            elt.place = False

        for elt in couplings:
            elt.place = True
            for swapped in (False, True):
                elt.swapped = swapped
                placer = SchemGraphPlacer(self.elements, self.nodes)
                SchemPlacerBase._make_graphs(placer)
                if not (placer.xgraph.has_loop() or placer.ygraph.has_loop()):
                    break
            else:
                elt.place = False

    def _make_graphs(self):

        self._check_couplings()
        super(SchemGraphPlacer, self)._make_graphs()
