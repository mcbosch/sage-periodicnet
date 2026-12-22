import periodicnet as pnet
import networkx as nx
import scipy as scp

r"""
This document contains several functions to help
different methods that uses periodicnet.PGraphs. 
"""

__all__ = [
    "adjacency_matrix_np",
    "adjacency_matrix_scp",
    "copy",
]

def adjacency_matrix_np(G, weight=None):
    r"""
    This method computes the adjacency matrix of a 
    PGraph object with possibly self-loops and multiple edges.
    
    Parameters
    ----------
        - G : PGraph
        - weight : str
            key-attr that encodes the weight
        
    Returns
    -------
        - A : np.ndarray with the adjacency matrix 
    """
    import numpy as np

    nodes = G.vertices()
    nnodes = len(nodes)
    A = np.zeros((nnodes, nnodes))
    node_i = {n : i for i, n in enumerate(nodes)}

    for u, v, dd in G.edge_iterator():

        w = 1
        if isinstance(dd, dict) and weight != None:
            w = dd.get(weight, 1)

        ui, vi = node_i[u], node_i[v]
        A[ui, vi] += w
        A[vi, ui] += w

    return A

    

def adjacency_matrix_scp(G, weight=None):
    r"""
     This method computes the adjacency matrix of a 
    PGraph object with possibly self-loops and multiple edges.
    
    Parameters
    ----------
        - G : PGraph
        - weight : str
            key-attr that encodes the weight
        
    Returns
    -------
        - A : scipy.sparse.csr_array with the adjacency matrix    
    """
    from scipy.sparse import csr_array
    from collections import defaultdict

    nodes = G.vertices()
    nnodes = len(nodes)

    node_i = {n : i for i, n in enumerate(nodes)}

    data = defaultdict(int)
    for u, v, dd in G.edge_iterator():

        w = 1
        if isinstance(dd, dict) and weight != None:
            w = dd.get(weight, 1)

        ui, vi = node_i[u], node_i[v]
        data[(ui, vi)] += w
        data[(vi, ui)] += w

    rows, cols = zip(*list(data.keys()))
    data = list(data.values())
    A = csr_array((data, (rows, cols)), shape=(nnodes, nnodes))
    return A

def copy(G):
    ngens = G.group().ngen()
    g2 = pnet.PGraph(group=ngens, names='cd')
    P = g2.group()
    edges = []
    for e in G.edge_iterator():
        ind = e[-1]['ind'].exponents()
        dd = e[-1].copy()
        dd['ind'] = P(ind) 
        edges.append((e[0], e[1], dd))
    g2.add_edges(edges)
    return g2