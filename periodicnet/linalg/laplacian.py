from periodicnet.pgraph import PGraph

from sage.matrix.constructor import diagonal_matrix, identity_matrix, matrix
from sage.calculus.var import var
from sage.symbolic.constants import pi
from sage.symbolic.constants import I
from sage.functions.all import sqrt, exp
from sage.symbolic.ring import SR

def adjacency_mag(G, weight="weight"):
    r"""
    Computes the Magnetic Adjacency matrix for the quotient graph
    of a periodic graph G. The potential of the magnetic parameter
    is a character of the indices. 
    
    Parameters
    ----------
    G : PGraph
        A periodic graph.
    weighted : bool, optional
        If True, the Laplacian is weighted by the edge weights. 
        Default is False and uses the degrees.
    
    Returns
    -------
    L : scipy.sparse.csr_matrix
        The Laplacian matrix of the graph G.
    variables: list
        The list of variables corresponding to the characters
        of the indices.
    """
    index_vars = {}
    generators = G.group().gens()
    ngen = len(generators)
    for i in range(ngen):
        index_vars[i] = var('x_' + str(generators[i]))

    node_index = {v: i for i, v in enumerate(G.vertices())}
    n = len(node_index)

    A = matrix(SR, n, n, sparse=True)
    
    # Compute the relative weights of the matrix
    relw = {i:0 for i in range(n)}
    for u, v, dd in G.edge_iterator():
        w = dd.get(weight, 1)
        ui, vi = node_index[u], node_index[v]
        relw[ui] += w
        relw[vi] += w
    
    for u, v, dd in G.edge_iterator():
        ind = dd['ind']
        w = dd.get(weight, 1)
        ui, vi = node_index[u], node_index[v]

        if not ind.is_one():
            ind = ind.exponents()
            phase = 0
            for i in range(ngen):
                phase += ind[i]*index_vars[i]
            
            A[ui, vi] += w*exp(I*phase)/sqrt(relw[ui] * relw[vi])
            A[vi, ui] += w*exp(-I*phase)/sqrt(relw[ui] * relw[vi])

        else:
            A[ui, vi] += w/sqrt(relw[ui] * relw[vi])
            A[vi, ui] += w/sqrt(relw[ui] * relw[vi])
        

    return A, list(index_vars.values())

def laplacian(G, weight="weight"):
    r"""
    Computes the Magnetic Laplacian for the quotient graph
    of a periodic graph G. The potential of the magnetic parameter
    is a character of the indices. Thus for each index we define a 
    variable the laplacian depends on with the potential:

    ..math::
        e^{2 \pi i \xi(index(u,v))}
    
    Parameters
    ----------
    G : PGraph
        A periodic graph.
    weighted : bool, optional
        If True, the Laplacian is weighted by the edge weights. 
        Default is False and uses the degrees.
    
    Returns
    -------
    L : sage.matrix sparse
        The Laplacian matrix of the graph G.
    variables: list
        The list of variables corresponding to the characters
        of the indices.
    """
    index_vars = {}
    generators = G.group().gens()
    ngen = len(generators)
    for i in range(ngen):
        index_vars[i] = var('x_' + str(generators[i]))

    node_index = {v: i for i, v in enumerate(G.vertices())}
    n = len(node_index)

    A = matrix(SR, n, n, sparse=True)
    
    # Compute the relative weights of the matrix
    relw = {i:0 for i in range(n)}
    for u, v, dd in G.edge_iterator():
        w = dd.get(weight, 1)
        ui, vi = node_index[u], node_index[v]
        relw[ui] += w
        relw[vi] += w
    
    for u, v, dd in G.edge_iterator():
        ind = dd['ind']
        w = dd.get(weight, 1)
        ui, vi = node_index[u], node_index[v]

        if not ind.is_one():
            ind = ind.exponents()
            phase = 0
            for i in range(ngen):
                phase += ind[i]*index_vars[i]
            
            A[ui, vi] += w*exp(I*phase)/sqrt(relw[ui] * relw[vi])
            A[vi, ui] += w*exp(-I*phase)/sqrt(relw[ui] * relw[vi])

        else:
            A[ui, vi] += w/sqrt(relw[ui] * relw[vi])
            A[vi, ui] += w/sqrt(relw[ui] * relw[vi])
        

    return identity_matrix(n, sparse=True) - A, list(index_vars.values())