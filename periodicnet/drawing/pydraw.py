import periodicnet as pnet
import periodicnet.drawing.layout_pnet as pn_draw

import matplotlib.pyplot as plt
import numpy as np
import networkx as nx


def plot_orbit(G, orbn, dim=2, orbnlay=3, ax=None, legend=False, **kwargs):
    posG, dirG = pn_draw.periodic_layout(G, orbit_size = orbnlay, dim=dim, method='energy')
    orb_pos = pn_draw.orbit_positions(G, posG, dirG, orbn)

    if ax is None:
        ax = plt.gca()

    if dim == 2:
        nx.draw(G.orbit(orbn).networkx_graph(lambda _ : 1), pos=orb_pos, ax=ax, **kwargs)
        return ax
    O = G.orbit(orbn)
    node_xyz = np.array([orb_pos[v] for v in O.vertices()])
    edges_xyz = np.array([(orb_pos[u], orb_pos[v]) for u, v, _ in O.edge_iterator()])

    ax.scatter(*node_xyz.T, 
               s=kwargs.get("node_size", 100), 
               color=kwargs.get("node_color", 'k'))

    for ed in edges_xyz:
        ax.plot(*ed.T, color=kwargs.get("edge_color", 'tab:gray'))

    ax.grid(False)
    for dim in (ax.xaxis, ax.yaxis, ax.zaxis):
        dim.set_ticks([])