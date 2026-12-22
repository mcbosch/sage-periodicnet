# import sage.all__sagemath_graphs 

r"""
This file is part of the sage-periodicnet project. Here we define the basic
class object for periodic graphs, which is a subclass of the Sage Graph class.
Thus, it inherits all the methods and we only define the new methods and attributes
that our periodic graphs have (e.g. the group acting on the graph,
the internal bridge edges, etc.).
"""
from sage.graphs.graph import Graph
from sage.groups.abelian_gps.abelian_group import AbelianGroup
from sage.groups.abelian_gps.abelian_group import AbelianGroup_class
from sage.structure.element import parent


class PGraph(Graph):
    r"""
    PGraph is the basic object for periodic graphs. It consists of a quotient graph
    (finite graph) and a group. The group acts on an infinite graph s.t. the quotient
    defined by the group action results in the quotient graph. The group is assumed to
    be a finite generated abelian group, which is the case in our applications. And the 
    infinite graph is assumed to be the Maximal Abelian Cover of the quotient graph.

    NOTE: Now the objects are assumed to be used by expert users, so their might be some
    freedom in the definition of the objects that might lead to inconsistencies if it is 
    not used properly. For example, the user can define 2 bridge edges with the same index
    and same endpoint, which is not a free action. In future versions will try to avoid
    all the possible inconsistencies.

    Examples
    --------
    The following example shows how to define the two-dimensional grid as a periodic graph.ç
    This graph has Z^2 acting on it and the quotient graph is a single vertex with two loops;
    both of them are bridges, one for the x-axis and one for the y-axis.

    .. code-block:: python
        >>> from periodicnet import PGraph
        >>> from sage.groups.abelian_gps.abelian_group import AbelianGroup

        >>> G = PGraph()
        >>> G.set_group(ngen=2, names='pq')
        >>> p, q = G.group().gens()
        >>> G.add_edge(0, 0, index = p)
        >>> G.add_edge(0, 0, index = q)
        >>> DV, DE = G.fundamental_domain()
        >>> print(DV)
        [(0, 1)] # Here 1 is the identity of the group representing that is in the fund. domain.
        >>> print(DE)
        [((0,1), (0,p)), ((0,1), (0,q))]        

        >>> O = G.orbit(2) # 9-9 grid
        >>> O.nodes()
        [(0, 1), (0, p), (0, p^2),
         (0, q), (0, p*q), (0, p^2*q),
         (0,q^2), (0, p*q^2), (0, p^2*q^2)]
    """

    def __init__(self, data=None, group=None, names=None, pos=None, loops=None,
                 format=None, data_structure='sparse',
                 vertex_labels=True, name=None, multiedges=None,
                 convert_empty_dict_labels_to_None=None, sparse=True,
                 immutable=False, hash_labels=None):

        # Define the group acting on G
        if group is None and isinstance(data, PGraph):
            group = data.group()

        elif isinstance(group, int):
            if names:
                msg = "The names of the name generators does not match the group dim"
                if len(names) != group:
                    raise ValueError(msg)
            else:
                names = [f'g{i+1}' for i in range(group)]

            group = AbelianGroup(group, names=names)

        self._group = group

        # bridges u can define multiedges or self-loops
        loops = True if loops is None else loops
        multiedges = True if multiedges is None else multiedges
        if immutable:
            data_strstucture, sparse = 'sparse', True

        # Define fundamental graph
        Graph.__init__(self, data=data, pos=pos, loops=loops, format=format,
                         weighted=None, data_structure=data_structure,
                         vertex_labels=vertex_labels, name=name,
                         multiedges=multiedges,
                         convert_empty_dict_labels_to_None=convert_empty_dict_labels_to_None,
                         sparse=sparse, immutable=False, hash_labels=hash_labels)

        # We check if all the edges indices are defined (as labels)
        raw = []
        for e in self.edge_iterator():
            if isinstance(e[2], dict) and parent(e[2].get('ind', None)) is not self._group:
                raw.append(e)
            elif not isinstance(e[2], dict):
                e[2] = {'label': e[2]}
                raw.append(e)
        if raw:
            self.delete_edges(raw)
            self.add_edges(raw)

        if immutable:
            from sage.graphs.base.static_sparse_backend import StaticSparseBackend
            self._backend = StaticSparseBackend(self, loops=self.allows_loops(),
                                                multiedges=self.allows_multiple_edges())
            self._immutable = True

    def _repr_(self):
        n = self.order()
        s = "Periodic graph on %d vert%s over %s" % (n, "ex" if n == 1 else "ices", self._group)
        return self.name() + ": " + s if self.name() else s


    def _index(self, index):
        r"""
        Coerce ``index`` into the group (``None`` is the identity).
        """
        if self._group is None:
            # e.g. empty copies built internally by Sage
            if not isinstance(parent(index), AbelianGroup_class):
                raise ValueError("the group of the periodic graph is not defined")
            self._group = parent(index)
    
        elif parent(index) != self._group and index is not None:
            raise ValueError("the defined index is not a group element")
        
        return self._group.one() if index is None else self._group(index)

    def add_edge(self, u, v, index=None, **kwargs):
        dd = {}
        if 'ind' not in dd:
            dd['ind'] = self._index(index)
        for key, value in kwargs.items():
            dd[key] = value

        Graph.add_edge(self, u, v, dd)

    def add_edges(self, edges, loops=True):
        def with_index(e):
            u, v, dd = e
            if not isinstance(dd, dict):
                if dd:
                    # TODO -> set first value as index?
                    dd = {'label': dd}
                else:
                    dd = {}

            dd['ind'] = dd.get('ind', self._index(None))
            return u, v, dd
        # TODO -> create tests for add_edges
        Graph.add_edges(self, (with_index(e) for e in edges), loops=loops)

    def set_edge_label(self, u, v, l):
        Graph.set_edge_label(self, u, v, self._index(l))
    
    def set_edge_index(self, u, v, ind):
        pass  # TODO: implement this method

    # Structure
    def set_group(self, group = None, names = None, 
                  set_indices_one=False):
        r"""
        Set the group `\Gamma` acting on the periodic graph.
        """
        all_ones = set_indices_one

        if group is None:
            raise ValueError("either group or ngen must be defined")
        
        if isinstance(group, int): 
            if names:
                if len(names) != group:
                    msg = "The length of names does not match group dim"
                    raise ValueError(msg)
            else:
                names = [f'g{i}' for i in range(group)]
            group = AbelianGroup(group, names=names)

        msg = "Warning: The size of the group is not the same, we set the indices to one"
        if group.ngens() != self._group.ngens():
            print(msg)
            all_ones = True

        for _, _, dd in self.edge_iterator():
            if all_ones:
                dd['ind'] = group.one()
                continue
            
            dd['ind'] = group(dd['ind'].exponents())
                
        self._group = group

    def group(self):
        r"""
        Return the group `\Gamma` acting on the periodic graph.
        """
        return self._group

    def indexes(self):
        r"""
        Return the list of non-trivial indexes of the edges of the periodic graph.
        """
        return list({dd['ind'] for u, v, dd in self.edge_iterator()})
    
    def fundamental_domain(self):
        r"""
        Return `(D_V, D_E)` as vertices and edges of the periodic graph.
        """
        o = self._group.one()
        D_V = [(u, o) for u in self]
        D_E = [((u, o),(v, dd['ind'])) for u, v, dd in self.edge_iterator()]
        return (D_V, D_E)

    def internal_edges(self):
        r"""
        Return the arcs of index one (both ends in `D_V`).
        """
        return [e for e in self.edge_iterator() if e[2]['ind'].is_one()]

    def bridge_edges(self):
        r"""
        Return the bridge edges `B(H, V)`, i.e. the arcs of non 1 index.
        """
        return [e for e in self.edge_iterator() if not e[2]['ind'].is_one()]

    def orbit(self, n, warning=True) -> Graph:
        r"""
        Returns a finite graph consisting of computing the orbit of the
        fundamental domain with the exponents of each generator up to `n`and being all
        non-negative, since it's abelian the shape is the same in all directions.
        
        NOTE: If the number of generators is bigger than 2, the vertices grows fast
        and will be costly to compute. We 
        """
        from itertools import product

        if n < 0:
            raise ValueError("n must be non-negative")

        if n > 3 and self._group.ngens() > 2 and warning:
            msg = "The number of vertices grows fast with n and the number of generators."
            print(f"\033[1;31mWarning: {msg}\033[0m", end="\n")
            print(f"If you are knowledgeable about that and want to call it without warning, use the argument warning=False.", end="\n")
    
        indexes = self.indexes()

        # Number of generators of the action defined by the indexes.
        kgen = len(indexes) 
        S = set()
        for e in product(range(n+1), repeat = kgen):
            element = self._group.one()
            for i in range(kgen):
                element *= indexes[i]**e[i]       
            S.add(element)

        O = Graph(multiedges=True, loops=True)
        O.add_vertices((v, str(g)) for v in self for g in S)
        # TODO Add edge labels (index) ==> For spring Layout.
        O.add_edges(((u, str(g)), (v, str(g * dd['ind']))) for u, v, dd in self.edge_iterator()
                    for g in S if g * dd['ind'] in S)
        return O

    def to_nx(self):
        r"""
        Returns the graph with all the attributes as a networkx graph
        """
        import networkx as nx

        N = nx.MultiGraph()
        N.add_nodes_from(self.vertex_iterator())
        for e in self.edge_iterator():
            N.add_edge(e[0], e[1], **e[-1])
        return N