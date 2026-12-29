"""
This module provides a class to represent circuits as graphs.
This is primarily for loop analysis but is also used for nodal analysis.

Copyright 2019--2026 Michael Hayes, UCECE

"""

import networkx as nx
from .circuitloop import CircuitLoop


# MultiDiGraph would be the preferred graph since this can handle
# parallel edges.  However, there are no networkx functions that find
# all the cycles in a MultiDiGraph.  Similarly, the parallel edges
# cannot be drawn by networkx.  The hack used here is to use a DiGraph
# with dummy nodes and dummy wires added to avoid parallel edges.
# This complicates some of the algorithms, such as finding parallel
# components.
#
# The cycles in a MultiDiGraph could be found by converting the graph
# into a DiGraph by adding dummy nodes and edges to remove parallel
# edges.  However, cycles cannot be described by the original nodes
# due to the ambiguity.  Instead, they can be represented by the edges
# (u, v, k), where k enumerates the parallel edges, or by the
# component names.  This requires a change to the loops method.



# V1 1 0 {u(t)}; down
# R1 1 2; right=2
# L1 2 3; down=2
# W1 0 3; right
# W 1 5; up
# W 2 6; up
# C1 5 6; right=2

def canonical_loop(cycle):
    """Rearrange node order for loop into canonical form."""

    def rotate(l, n):
        return l[n:] + l[:n]

    # Preserve node order.
    sorted_cycle = sorted(cycle)
    index = cycle.index(sorted_cycle[0])
    new_cycle = rotate(cycle, index)
    if new_cycle[1] > new_cycle[-1]:
        # Reverse ordering.
        new_cycle = new_cycle[0:1] + new_cycle[:0:-1]
    return new_cycle


class Edges(list):

    def __str__(self):

        return '\n'.join([str(edge) for edge in self])

    def __repr__(self):

        return self.__class__.__name__ + '([' + ', '.join(repr(edge) for edge in self) + '])'

    def has_node(self, node):

        if self == []:
            return False

        for edge in self:
            if edge.from_node == node:
                return True
        return edge.to_node == node


class Edge:

    def __init__(self, from_node, to_node, cpt_name, reverse=False):

        self.from_node = from_node
        self.to_node = to_node
        self.cpt_name = cpt_name
        # True if the edge goes from the second node of the component
        # to the first one.
        self.reverse = reverse

    @property
    def dummy(self):
        """Return True for the dummy wire at a dummy node, for example
        for W0 at *0."""

        return self.cpt_name in [node.replace('*', 'W') for node in
                                 (self.from_node, self.to_node)
                                 if node.startswith('*')]

    def __str__(self):

        return str(self.from_node) + '->' + str(self.to_node) + ' : ' + self.cpt_name

    def __repr__(self):

        return "%s(%s, %s, '%s')" % (self.__class__.__name__, self.from_node, self.to_node, self.cpt_name)


class Path(Edges):

    def __str__(self):

        return ', '.join([str(e) for e in self])


def add_cpt(G, name, node_name1, node_name2):

    if G.has_edge(node_name1, node_name2) or G.has_edge(node_name2, node_name1):
        # Add dummy node in graph to avoid parallel edges.
        dummynode = '*%d' % G.dummy
        dummycpt = 'W%d' % G.dummy
        G.add_edge(node_name1, dummynode, name=name)
        G.add_edge(dummynode, node_name2, name=dummycpt)
        G.dummy_nodes[dummynode] = node_name2
        G.dummy += 1
    else:
        G.add_edge(node_name1, node_name2, name=name)


class TwoPortBranch(object):
    """This represents the input or output branch of a two-port component.
    `name` is the branch name, for example, TF1_in_ or TF1_out_."""

    def __init__(self, twoport, name):

        self.twoport = twoport
        self.name = name
        self.is_output = name.endswith('_out_')
        if self.is_output:
            self.nodes = twoport.nodes[0:2]
        else:
            self.nodes = twoport.nodes[2:4]

    def __repr__(self):

        return "%s('%s')" % (self.__class__.__name__, self.name)


class CircuitGraph(object):

    @classmethod
    def from_circuit(cls, cct):

        G = nx.DiGraph()

        G.dummy = 0
        # Dummy nodes are used to avoid parallel edges.
        G.dummy_nodes = {}

        # Renumber to remove non-unique equipotential nodes.
        node_map = cct.node_map
        cct = cct.renumber(node_map)
        cct.orig_node_map = node_map

        G.add_nodes_from(cct.node_list)

        for name in cct.branch_list:

            if name.endswith('_out_'):
                tpname = name.split('_out_')[0]
                elt = cct.elements[tpname]
                node_names = elt.node_names[0:2]
                add_cpt(G, name, node_names[0], node_names[1])
            elif name.endswith('_in_'):
                tpname = name.split('_in_')[0]
                elt = cct.elements[tpname]
                node_names = elt.node_names[2:4]
                add_cpt(G, name, node_names[0], node_names[1])
            else:
                elt = cct.elements[name]
                if len(elt.node_names) >= 2:
                    node_names = elt.node_names[0:2]
                    add_cpt(G, name, node_names[0], node_names[1])

        return cls(cct, G)

    def __init__(self, cct, G=None):

        # For backwards compatibility
        if G is None:
            G = self.from_circuit(cct).G

        self.cct = cct
        self.G = G
        self.debug = False

    @property
    def UG(self):
        """Return undirected graph."""

        return self.G.to_undirected()

    @property
    def DG(self):
        """Return directed graph."""

        return self.G

    def connected_cpts(self, node):
        """Components connected to specified node."""

        node = str(node)

        for node1, edges in self.node_edges1(node).items():
            if node1.startswith('*'):
                for elt in self.connected_cpts(node1):
                    yield elt
                continue

            for key, cptname in edges.items():
                if not cptname.startswith('W'):
                    elt = self.cct.elements[cptname]
                    yield elt

    def connected(self, node):
        """Set of component names connected to specified node."""

        node = str(node)

        return set([cpt.name for cpt in self.connected_cpts(node)])

    def all_loops(self):

        UG = self.UG
        cycles = list(nx.simple_cycles(UG))

        loops = []
        for cycle in cycles:
            if len(cycle) <= 2:
                continue
            cycle = canonical_loop(cycle)
            if cycle not in loops:
                loops.append(cycle)
        return loops

    def basis_loops(self):
        """Return the basis loops suitable for mesh analysis
        without redundant loops.

        The list is sorted with the longest loops first.

        The loops are rotated so they start with the highest node name
        when sorted alphabetically."""

        loops = nx.cycle_basis(self.UG)

        # A shorted component with a dummy node has edges in both
        # directions.  These are merged in the undirected graph so add
        # the loop here.  Note, the graph returned by tree() is undirected.
        if self.G.is_directed():
            for node1, node2 in self.G.edges():
                if node2.startswith('*') and self.G.has_edge(node2, node1):
                    loops.append([node1, node2])

        # Sort list of loops with longest loops first.
        loops = list(reversed(sorted(loops, key=len)))

        def rotate(l, n):
            return l[n:] + l[:n]

        # Rotate loops so they start with the last component
        # name when sorted alphabetically.
        sorted_loops = []
        for loop in loops:
            rotated_loop = rotate(loop, loop.index(max(loop)))
            sorted_loops.append(rotated_loop)

        return sorted_loops

    def chordless_loops(self):

        loops = self.all_loops()
        sets = [set(loop) for loop in loops]

        rejects = []
        for i in range(len(sets)):

            # Reject loops with chords.
            loop = loops[i]
            if len(loop) == 2:
                continue

            for j in range(i + 1, len(sets)):
                if sets[i].issubset(sets[j]):
                    rejects.append(j)
                elif sets[j].issubset(sets[i]):
                    rejects.append(i)

        cloops = []
        for i, loop in enumerate(loops):
            if i not in rejects:
                cloops.append(loop)

        return cloops

    def cut_sets(self):
        """Return list of cut sets.  Each cut set is a set of nodes describing
        a sub-graph G'.  Removing all the edges of G' from the graph
        disconnects it.  This will fail if there are unconnected
        components."""

        # It may be better to return a list of sets of edges.

        if hasattr(self, '_cutsets'):
            return self._cutsets
        self._cutsets = list(nx.all_node_cuts(self.G))
        return self._cutsets

    def cut_vertices(self):
        """Return list of cut vertices.  Each cut vertex is a node
        that if removed, with its edges, disconnects the graph."""

        return list(nx.articulation_points(self.G))

    def cut_edges(self):
        """Return list of cut edges.  Each cut edge is an edge that
        disconnects the graph if removed."""

        return list(nx.minimum_edge_cut(self.G))

    def loops(self):
        """Return list of loops:  Each loop is a list of nodes."""

        if hasattr(self, '_loops'):
            return self._loops
        self._loops = self.chordless_loops()
        return self._loops

    def basis_loops_by_cpt(self):
        """Return list of basis loops specified by cpt.

        The list is sorted with the longest loops first.

        The loops are rotated so they start with the highest node name
        when sorted alphabetically.

        See also basis_loops_by_cpt_name().
        """

        loops = self.basis_loops()

        ret = []
        for loop in loops:
            foo = []
            for m in range(len(loop) - 1):
                cpt = self.component(loop[m], loop[m + 1])
                if cpt is not None:
                    # There are no components for split nodes
                    foo.append(cpt)
            cpt = self.component(loop[-1], loop[0])
            if cpt is not None:
                foo.append(cpt)
            ret.append(foo)

        return ret

    def basis_loops_by_cpt_name(self):
        """Return list of basis loops specified by cpt name.

        The list is sorted with the longest loops first.

        The loops are rotated so they start with the highest node name
        when sorted alphabetically.

        See also basis_loops_by_cpt().
        """

        ret = []
        for loop in self.basis_loops_by_cpt():
            ret.append([cpt.name for cpt in loop])
        return ret

    def circuit_loops(self):
        """Return list of basis loops.

        The list is sorted with the longest loops first.

        The loops are rotated so they start with the highest node name
        when sorted alphabetically.

        See also basis_loops_by_cpt_name().
        """

        ret = []
        for loop in self.basis_loops():
            cpts = []
            for m in range(len(loop) - 1):
                cpt = self.component(loop[m], loop[m + 1])
                cpts.append(cpt)
            # This is None for a dummy wire.
            cpts.append(self.component(loop[-1], loop[0]))
            ret.append(CircuitLoop.from_nodes_cpts(loop, cpts))

        return ret

    def draw(self, filename=None, axes=None):
        """Use matplotlib to draw circuit graph."""

        from matplotlib.pyplot import subplots, savefig

        if axes is None:
            fig, axes = subplots(1)

        G = self.G
        pos = nx.spring_layout(G)

        labels = dict(zip(G.nodes(), G.nodes()))
        nx.draw_networkx(G, pos, ax=axes, labels=labels, arrows=False)

        edge_labels = dict([((u, v), d['name'])
                            for u, v, d in G.edges(data=True)])
        nx.draw_networkx_edge_labels(G, pos, edge_labels=edge_labels)

        if filename is not None:
            savefig(filename, bbox_inches='tight')

    @property
    def is_planar(self):
        """Return True for a planar network."""

        return nx.check_planarity(self.G)[0]

    @property
    def nodes(self):
        """Return nodes comprising network.  These are all the nodes
        including nodes joined by wires."""

        return self.G.nodes()

    def node_edges1(self, node):
        """Return edges connected to specified node."""

        node = str(node)
        return self.UG[node]

    def node_edges(self, node):
        """Return list of edges connected to specified node."""

        node = str(node)
        edges = Edges()

        for node1, edge in self.node_edges1(node).items():
            reverse = not self.G.has_edge(node, node1)
            edges.append(Edge(node, node1, edge['name'], reverse))
        return edges

    def remove_edges(self, edges):

        G = self.G
        for edge in edges:
            if edge.reverse:
                G.remove_edge(edge.to_node, edge.from_node)
            else:
                G.remove_edge(edge.from_node, edge.to_node)

    def _check_node(self, node):

        node = str(node)

        if node not in self.nodes:
            raise ValueError('Unknown node ' + node)
        return node

    def component(self, node1, node2):
        """Return component connected between specified nodes.
        Note, the way the graph is constructed there is only
        a single component between nodes since dummy nodes are
        added if there are components in parallel.

        A TwoPortBranch is returned for a branch of a two-port component.
        """

        node1 = self._check_node(node1)
        node2 = self._check_node(node2)

        # Prefer the specified direction since a shorted component with a
        # dummy node has edges in both directions.
        edge = (self.G.get_edge_data(node1, node2) or
                self.G.get_edge_data(node2, node1))
        if edge is None:
            return None

        name = edge['name']
        if name.startswith('W'):
            return None
        for suffix in ('_in_', '_out_'):
            if name.endswith(suffix):
                twoport = self.cct.elements[name[:-len(suffix)]]
                return TwoPortBranch(twoport, name)
        return self.cct.elements[name]

    def loops_for_cpt(self, elt):
        """Return list of tuples; one for each loop.  The first element of the
        tuple is the loop the cpt belongs to or an empty list; the
        second element indicates the cpt direction compared to the
        loop direction."""

        loops = self.loops()
        cloops = []

        node_names = elt.node_names

        for n, loop in enumerate(loops):

            loop1 = loop.copy()
            loop1.append(loop1[0])

            def find(loop1, node_name1, node_name2):
                for m in range(len(loop1) - 1):
                    if (node_name1 == loop1[m] and
                            node_name2 == loop1[m + 1]):
                        return True

            if find(loop1, node_names[0], node_names[1]):
                cloops.append((loop, False))
            elif find(loop1, node_names[1], node_names[0]):
                cloops.append((loop, True))
            else:
                cloops.append(([], None))

        return cloops

    @property
    def components(self):
        """Return list of component names."""

        return [d['name'] for n1, n2, d in self.G.edges(data=True)]

    @property
    def control_nodes(self):
        """Return set of names of nodes that control components, for example,
        the inputs of an opamp.  The graph does not have edges for these."""

        nodes = set()
        for elt in self.cct.elements.values():
            if not elt.is_twoport:
                nodes.update(elt.node_names[2:])
        return nodes

    def in_series(self, cpt_name, stop_nodes=()):
        """Return set of component names in series with cpt including itself.

        Components on the other side of a node in `stop_nodes` are not
        included."""

        # FIXME: determine R1 in series for R3 for R1 + (R2 | L) + R3
        # FIXME: R1 and R2 not in series for R1 | R2

        cct = self.cct
        elt = cct.elements[cpt_name]
        node_names = elt.node_names

        series = []
        series.append(cpt_name)

        UG = self.UG

        def follow(node):
            neighbours = UG[node]
            if len(neighbours) > 2 or node in stop_nodes:
                return
            for n, e in neighbours.items():
                if not e['name'] in series:
                    series.append(e['name'])
                    follow(n)

        follow(node_names[0])
        follow(node_names[1])

        # If only have two components in parallel, they will be
        # detected as a series connection.  However, if there is a
        # dummy wire, the components are in parallel.
        for name in series:
            if name.startswith('W'):
                return set((cpt_name, ))

        return set(series)

    def in_parallel(self, cpt_name):
        """Return set of component names in parallel with cpt including itself."""

        cct = self.cct
        elt = cct.elements[cpt_name]
        node_names = elt.node_names

        n1, n2 = node_names[0:2]

        # This is trivial for a multigraph but a mutigraph adds
        # additional problems since component() will fail if have
        # multiple edges between the same nodes.
        # edges = self.get_edge_data(n1, n2)
        # parallel = [d['name'] for k, d in edges.items()]

        parallel = [cpt_name]

        neighbours1 = self.G[n1]
        neighbours2 = self.G[n2]

        # The first created parallel component has no dummy nodes.
        try:
            name = self.G.get_edge_data(n1, n2)['name']
            parallel.append(name)
        except:
            pass

        # If find a dummy node name then there is a parallel component.

        for n, e in neighbours1.items():
            if n.startswith('*'):
                for n3, e3 in self.G[n].items():
                    if n3 == n2 and not e['name'].startswith('W'):
                        parallel.append(e['name'])
        for n, e in neighbours2.items():
            if n.startswith('*'):
                for n3, e3 in self.G[n].items():
                    if n3 == n1 and not e['name'].startswith('W'):
                        parallel.append(e['name'])

        if n1.startswith('*'):
            for n3, e3 in self.G[n1].items():
                if n3 == n2 and not e['name'].startswith('W'):
                    parallel.append(e['name'])
        if n2.startswith('*'):
            for n3, e3 in self.G[n2].items():
                if n3 == n1 and not e['name'].startswith('W'):
                    parallel.append(e['name'])

        return set(parallel)

    @property
    def node_connectivity(self):
        """Return node connectivity for graph.  If the connectivity is 0,
        then there are disconnected components.  If there is a component
        with a single connected node, the connectivity is 1."""

        return nx.node_connectivity(self.UG)

    @property
    def is_connected(self):
        """Return True if all components are connected."""

        return self.node_connectivity != 0

    def networks(self):
        """Return list of node name sets; one for each network.  If the list
        has more than one set then the network has disjoint networks
        of components."""

        return list(nx.connected_components(self.UG))

    def has_path(self, from_node, to_node):
        """Return True if there is a path from `from_node` to `to_node`."""

        from_node = self._check_node(from_node)
        to_node = self._check_node(to_node)

        networks = self.networks()
        for network in networks:
            if from_node in network and to_node in network:
                return True
        return False

    def unreachable_nodes(self, node):
        """Return list of node names that has no path to `node`."""

        node = self._check_node(node)
        unreachable = []

        networks = self.networks()
        for network in networks:
            if node not in network:
                unreachable.extend(network)
        return [node for node in unreachable if not node.startswith('*')]

    def tree(self):
        """Return minimum spanning tree.  A tree has no loops so no current
        flows in a tree."""

        T = nx.minimum_spanning_tree(self.UG)
        return CircuitGraph(self.cct, T)

    def links(self):
        """Return links; the graph of the edges that are not in the minimum
        spanning tree."""
        G = self.UG
        T = self.tree().UG

        G_edges = set(G.edges())
        T_edges = set(T.edges())

        L_edges = G_edges - T_edges

        L = nx.DiGraph()
        for edge in L_edges:
            data = G.get_edge_data(*edge)
            L.add_edge(*edge, name=data['name'])
        return CircuitGraph(self.cct, L)

    @property
    def num_parts(self):

        if self.is_connected:
            return 1
        return nx.algorithms.number_connected_components(self.UG)

    @property
    def num_nodes(self):
        """The number of nodes in the graph."""

        return len(self.G.nodes)

    @property
    def num_branches(self):
        """The number of branches (edges) in the graph."""

        return len(self.G.edges)

    @property
    def rank(self):
        """The required number of node voltages for nodal analysis."""

        return self.num_nodes - self.num_parts

    @property
    def nullity(self):
        """For a planar circuit, this is equal to the number of meshes in the
        graph."""

        return self.num_branches - self.num_nodes + self.num_parts

    def pdb(self):

        import pdb
        pdb.set_trace()
        return self

    def canonical_nodes(self, *node_names):
        """Return list of canonical node names."""

        return [str(self.cct.orig_node_map[node_name]) for node_name in node_names]

    def series_path(self, edge, dest_node, quit_node=None):
        """Follow series path to `dest_node`.  Returns Path."""

        if self.debug:
            print('to:', dest_node)

        path = Path()
        path.append(edge)

        while True:
            if self.debug:
                print(edge)
            node = edge.to_node

            # Give up if detect weird cpt such as SP.
            if not edge.dummy and len(self.cct[edge.cpt_name].nodes) > 2:
                return Path()

            if node == quit_node:
                if dest_node is not None:
                    return Path()
                return path

            if node == dest_node:
                return path

            # Give up if this is a loop.
            if node == path[0].from_node:
                return Path()

            next_edges = self.node_edges(node)
            if self.debug:
                print('next: ' + ', '.join([str(e) for e in next_edges]))
            if len(next_edges) != 2:
                if dest_node is None:
                    return path
                return Path()
            # One of the two edges goes back.
            if next_edges[0].to_node == edge.from_node:
                edge = next_edges[1]
            else:
                edge = next_edges[0]
            path.append(edge)

    def map_nodes(self, *node_names):
        """Map the circuit nodes to the circuitgraph nodes."""

        mnodes = []
        for node in node_names:
            node = self.canonical_nodes(node)[0]
            node_name = self._check_node(node)
            mnodes.append(node_name)
        return mnodes

    def across_nodes(self, node1, node2):
        """Return set of component names that are connected directly across
        nodes `node1` and `node2`.

        """

        node1, node2 = self.map_nodes(node1, node2)
        cpt = self.component(node1, node2)
        if cpt is None:
            return set()
        return self.in_parallel(cpt.name)

    @property
    def incidence_matrix(self):
        """Return incidence matrix A.  The number of rows is the number of
        nodes and the number of columns is the number of edges
        (branches).  Each element is either 0, 1, or -1.

        If I is a vector of edge currents then A I = 0.

        """

        from lcapy import Matrix

        # Most of the hackery here is to do with parallel branches

        nodes = self.nodes
        unodes = [node for node in nodes if not node.startswith('*')]
        branches = self.branch_name_list
        edges = self.G.edges(data=True)

        A = Matrix.zeros(len(unodes), len(branches))

        for node in nodes:
            if node.startswith('*'):
                node = node[1:]
            m = unodes.index(node)

            n = 0
            for n1, n2, d in edges:
                if d['name'].startswith('W'):
                    continue

                if n1.startswith('*'):
                    n1 = n1[1:]

                if n2.startswith('*'):
                    n2 = n2[1:]

                if node == n1:
                    A[m, n] = 1
                elif node == n2:
                    A[m, n] = -1
                n += 1

        return Matrix(A)

    @property
    def cycle_matrix(self):
        """Return cycle matrix B.  The number of rows is the number of loops
        and the number of columns is the number of edges (branches).
        Each element is either 0, 1, or -1.

        If V is a vector of branch voltages then B V = 0.

        """

        from lcapy import Matrix

        loops = self.loops()
        branches = self.branch_name_list
        edges = self.G.edges(data=True)
        edges2 = []

        for n1, n2, d in edges:
            if d['name'][0].startswith('W'):
                continue
            edges2.append((n1, n2))

        B = Matrix.zeros(len(loops), len(branches))

        for m, loop in enumerate(loops):

            loop = loop.copy()
            loop.append(loop[0])
            for j in range(len(loop) - 1):
                n1 = loop[j]
                n2 = loop[j + 1]

                if (n1, n2) in edges2:
                    index = edges2.index((n1, n2))
                    B[m, index] = 1
                elif (n2, n1) in edges2:
                    index = edges2.index((n2, n1))
                    B[m, index] = -1

        return B

    @property
    def branch_name_list(self):
        """Return list of branches by component name."""

        names = []
        for n1, n2, d in self.G.edges(data=True):

            cptname = d['name']
            # Ignore dummy branches added to handle parallel components
            if cptname.startswith('W'):
                continue

            names.append(cptname)

        return names

    @property
    def branch_current_name_vector(self):
        """Return branch current name vector.  The branch current
        names are of the form I_cptname where cptname is the component name."""

        from lcapy import Vector, symbol

        # TODO Perhaps substitute with known current names?  Will
        # need to negate some of them.

        return Vector([symbol('I_' + name) for name in self.branch_name_list])

    @property
    def branch_voltage_name_vector(self):
        """Return branch voltage name vector.  The branch voltage
        names are of the form I_cptname where cptname is the component name."""

        from lcapy import Vector, symbol

        # TODO Perhaps substitute with known voltage names?  Will
        # need to negate some of them.

        return Vector([symbol('V_' + name) for name in self.branch_name_list])
