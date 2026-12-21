# NetworkX's random networks for data-raw/expected/network_random.r: for
# each network in data-raw/expected/network_random/<name>_edges.txt
# (0-based edge lists, written by the R script), the mean and sd of each
# property over 1,000 networks of each model, as assoc_network_random()
# defines the properties:
#
#   modularity: of greedy_modularity_communities() (Clauset-Newman-Moore);
#   clustering_coefficient: mean of clustering() over nodes of degree >= 2;
#   transitivity: transitivity();
#   average_path_length: mean shortest path over the ordered pairs joined
#     by a path.
#
# Run from the package root: python data-raw/expected/network_random.py

import os
import networkx as nx
from networkx.algorithms import community
import numpy as np

DIR = 'data-raw/expected/network_random'
N = 1000


def props(G):
    parts = community.greedy_modularity_communities(G)
    mod = community.modularity(G, parts)
    cc = nx.clustering(G)
    deg = dict(G.degree())
    big = [cc[v] for v in G if deg[v] >= 2]
    clust = float(np.mean(big)) if big else 0.0
    trans = nx.transitivity(G)
    tot = 0
    pairs = 0
    for s, d in nx.all_pairs_shortest_path_length(G):
        for t, l in d.items():
            if t != s:
                tot += l
                pairs += 1
    return [mod, clust, trans, tot / pairs]


def main():
    with open(os.path.join(DIR, 'networkx_version.txt'), 'w') as f:
        f.write(nx.__version__ + '\n')
    for name in ['one', 'two']:
        G = nx.Graph()
        with open(os.path.join(DIR, name + '_edges.txt')) as f:
            for line in f:
                u, v = line.split()
                G.add_edge(int(u), int(v))
        n, m = G.number_of_nodes(), G.number_of_edges()
        out = []
        for model in ['rewire', 'rewire_connected', 'gnm']:
            vals = []
            for b in range(N):
                if model == 'gnm':
                    R = nx.gnm_random_graph(n, m, seed=b)
                else:
                    R = nx.random_reference(G, niter=10, connectivity=(model == 'rewire_connected'), seed=b)
                vals.append(props(R))
            vals = np.array(vals)
            names = ['modularity', 'clustering_coefficient', 'transitivity', 'average_path_length']
            for j, p in enumerate(names):
                out.append((model, p, vals[:, j].mean(), vals[:, j].std(ddof=1)))
        with open(os.path.join(DIR, name + '_networkx.txt'), 'w') as f:
            f.write('model property mean sd\n')
            for r in out:
                f.write('%s %s %.15g %.15g\n' % r)


main()
