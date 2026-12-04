# periodicnet

This python package aims to create a tool based in SageMath to work with periodic graphs. Periodic graphs is a mathematical object defined by a graph $G = (V, E)$, with infinitely many nodes, that we can express them with a group action acting on $G$. 

Moreover, `periodicnet` is focused in creating tools for the spectral analysis of these graphs using Floquet Theory. You can find more information in $\S 5~ $[[1]](#1).

## Theoretical Background

A Periodic Graph consists of a graph $G = (V, E)$ toghether with a finite generated abelian group $\Gamma = \langle g_1,\ldots, g_n\rangle$ s.t. there's a group action over the set of nodes $V$ verifying:

1. The action is free.
2. $\exists D_V\subset V$, a finite set, s.t. the orbit of $D_V$ is $V$. Since the action is free, to make sure that this is the smallest possible subset, we impose that $\forall \gamma_1,\gamma_2\in \Gamma$, then 
$$\gamma_1\ne \gamma_2\Rightarrow \gamma_1 D_V\cap \gamma_2 D_V = \emptyset,$$

3. If I have two nodes related with an edge, the action preserves the relation, i.e $\forall \xi \in \Gamma, \quad u\sim_E v \iff \xi u \sim_E \xi v $. This allows us to extend the action to the set of edges.

### Fundamental Domain

The set $D_V$ induces a subgraph with the internal edges $E(D_V, D_V)$. Nonetheless, note that this set of edges does not generate all the edges, we would have disconected copies of this induced subgraph. Thus, we are missing the edges that connects these copies, and we call them bridge edges, which are in $E(D_V, V\setminus D_V)$ (connects inside with outside). This brings us to define the fundamental domain, as the tuple $(D_V, D_E)$ where $D_E$ are the set of internal edges and bridge edges s.t. generates $E$ and verifying

$$\gamma_1\ne \gamma_2\Rightarrow \gamma_1 D_E\cap \gamma_2 D_E = \emptyset.$$

Note that this fundamental domain it is not exactly a graph because it has edges pointing outside the set of nodes. Here we have a representation of a periodic graph with it's fundamental domain:

[TODO : Include Image]

### Indices

An important thing to work with periodic graphs are the indices of the edges. Because the action is free and we have the condition (2) on the fundamental domain, $\forall v\in$, $\exists! \xi(v)\in \Gamma$ and $v_0\in D_V$ s.t. $v=\xi(v)v_0$. This allows us to define the index of an edge as:

$$ind_H(e):=\xi(\partial_+e)(\xi(\partial_-e))^{-1}\in \Gamma,$$

which is invariant under the any action on the edge.
Then the indices generates $\Gamma$, and it's a good way to move around copies of the fundamental domain in the graph. 

An important thing to notice is that the indices are defined once we have fixed a fundamental domain. Moreover note that for the internal edges $(D_V, D_V)$ the index is $1$ and is not trivial for the bridge edges.

### Quotient Graph

The group action defines a covering map
$$
\pi : G\rightarrow G/\Gamma.
$$
The quotient graph is defined as the quotient induced by the action $G/\Gamma$. Note that this graph is actually the fundamental domain, but if we had an edge $(u, \gamma v)$, now we have an edge $(u,v)$.

## Virtual Enviorment Setup

SageMath is a big package, and we will need to setup correctly our enviorment to work without any problem. If you are in a Windows Machine, you will have to work in the Linux subsystem, executing `wsl`.

```bash
conda create -n periodicnet-env sage python=3.13
conda activate periodicnet-env
```
To install the package you have to choose a folder where you want to clone the repository. And run in your terminal
```bash
https://github.com/mcbosch/sage-periodicnet.git <path>
```
If you are already in the directory you want to install the package you can ommit the `<path>`.   After downloading the repository you can install the package with `pip` (and your enviorment activated):
```bash
pip install -e <path>/sage-periodicnet
```
Again, if you are already in the directory you cloned the repository just run
```bash
pip install -e sage-periodicnet
```

The package will be installed as `periodicnet` you can check that is correctly installed running

```bash
pip show periodicnet
```

and you will get all the information of the package.


## Quick Tutorial

Our periodic graphs will be encoded in a python object called `PGraph`. This object is an inherit class from the sage `Graph` object. This graph object represents the quotient graph of an action. For a periodic graph, we have to define the abelian group that will be acting on our graph.

```py
>>> import periodicnet as pnet
>>> G = pnet.PGraph()
```

Once we have our graph, we can set the abelian group $\Gamma =\langle g_1,\ldots, g_n\rangle$ that will be acting on our graph indicating the number of generators and the names of the generators

```py
# Set an abelian group Z²
>>> G.set_group(group=2, names=['g1', 'g2'])
>>> print(G.group())
Multiplicative Abelian Group isomorphic to ZxZ
```

After defining our group, we recomed to keep the generatos in variables because it's important to work with the indices.

```py
# Store generators in python vars
>>> g1, g2 = G.group().gens()
```
Once we have this set up, we can add edges and indicate the indices that we want. To add edges, we just have to run `G.add_edge(u ,v)`; if the nodes `u` and `v` exists, it just defines the edge, if some of node does not exists first it creates the node and adds the edge. Following the example from above, we could define the hexagonal tesselation with the following lines of code:

```py
>>> G.add_edge(0, 1) # Creates node 0 and 1 and edge
>>> G.add_edge(0, 1, index=g1) # Add edge
>>> G.add_edge(0, 1, index=g2) # Add edge
```
Moreover, we can add other attributes to the edges such as weights:

```py
>>> G.add_edge(0,2, weight=2)
>>> print(G.edges())
[(0, 1, {'ind': 1}), (0, 1, {'ind': g1}), (0, 1, {'ind': g2}), (0, 2, {'ind': 1, 'weight': 2})]
```
Now we our graph setted up and we can run our methods. We still don't have visualitzation methods. Soon we will have them to check the graphs we are defining.

### Laplacian

We defined a function that computes the laplacian for the quotient graph. This laplacian treats the index of an edge $e$ as a parameter phase $\alpha_e\in[0,2\pi]$, verifying that if $ind_H(e)=1$, then $\alpha_e=0$. With this phase the edge $e$ is affected by the complex exponential $e^{-i\alpha_e}$. 

The laplacian is a function from the submodule `linalg`, since it depends on variables, it returns the laplacian and the list of variables that depends on:

```py
>>> L, variables = pnet.linalg.laplacian(G)
>>> print(variables)
['x_g1', 'x_g2']
>>> print(L)
[                                     1   -1/3*e^(I*x_g1) - 1/3*e^(I*x_g2) - 1/3]
[-1/3*e^(-I*x_g1) - 1/3*e^(-I*x_g2) - 1/3                                      1]
```

The submodule `linag` it has a method to define a mapping from the symbolic matrix to a numpy matrix when we call it with specific phases:
```py
>>> L_num = pnet.linalg.fast_callable_matrix(L, variables)
>>> print(L_num(0.5, 0.5))
array([[ 1.        +0.j        , -0.91838837-0.31961703j],
           [-0.91838837+0.31961703j,  1.        +0.j        ]])
```

### Spectrum

To compute the spectrum over the hole periodic graph, we run over the different phases, from $0$ to $2\pi$. To see what values takes each eigenvalue we can compute the image of each eigenvalue by running
```py
>>> spectra = pnet.linalg.spectra_covering_graph(G)
```

## References

<a id="1" href='https://www.sciencedirect.com/science/article/pii/S0024379518300673'>[1]</a>  Fabila-Carrasco, J.S., Lledó, F., Post, O.: Spectral gaps and discrete magnetic Laplacians. Linear
Algebra Appl. 547, 183–216 (2018). 
