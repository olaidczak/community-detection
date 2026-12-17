"""
Walktrap algorithm
https://arxiv.org/abs/physics/0512106
https://teqresearch.com/walktrap-algorithm/
"""

import networkx as nx
import numpy as np
import matplotlib.pyplot as plt


def r(C1, C2, Pt, d):
    # distance between communities C1 and C2 (for single vertices: C1 = [i], C2 = [j])
    PtC1 = Pt[C1].mean(axis=0)
    PtC2 = Pt[C2].mean(axis=0)
    return np.sqrt(np.sum((PtC1 - PtC2) ** 2 / d))


def delta_sigma(C1, C2, Pt, d):
    n = len(Pt)
    return len(C1) * len(C2) / (len(C1) + len(C2)) * r(C1, C2, Pt, d) ** 2 / n


def walktrap(G, t=4):
    # row stochastic
    G = nx.convert_node_labels_to_integers(G)
    n = G.number_of_nodes()
    A = nx.to_numpy_array(G, nodelist=range(n)) + np.eye(n)
    d = A.sum(axis=1)
    P = A / d[:, None]
    Pt = np.linalg.matrix_power(P, t)

    partition = []
    for v in G.nodes():
        partition.append([v])
    best_partition = partition
    best_Q = nx.community.modularity(G, best_partition)

    for _ in range(n - 1):
        # find the adjacent pair of communities with smallest distance between them
        best_pair = None
        best_delta = None
        for a in range(len(partition)):
            for b in range(a + 1, len(partition)):
                adjacent = A[np.ix_(partition[a], partition[b])].sum() > 0
                if not adjacent:
                    continue
                ds = delta_sigma(partition[a], partition[b], Pt, d)
                if best_delta is None or ds < best_delta:
                    best_delta = ds
                    best_pair = (a, b)

        if best_pair is None:
            break  # graph is disconnected

        # merge two communities
        a, b = best_pair
        merged = partition[a] + partition[b]
        new_partition = []
        for c in range(len(partition)):
            if c != a and c != b:
                new_partition.append(partition[c])
        new_partition.append(merged)
        partition = new_partition

        # keep the partition with the best modularity
        Q = nx.community.modularity(G, partition)
        if Q > best_Q:
            best_Q = Q
            best_partition = partition

    return best_partition


def cluster_layout(G, clusters, intra=1.5, seed=5):
    node_to_cluster = {n: i for i, c in enumerate(clusters) for n in c}
    H = G.copy()
    for u, v in H.edges():
        w = H[u][v].get("weight", 1.0)
        H[u][v]["weight"] = w * (
            intra if node_to_cluster[u] == node_to_cluster[v] else 1.0
        )
    return nx.spring_layout(H, weight="weight", seed=seed, k=1.5 / len(G) ** 0.5)


def draw_clusters(G, clusters, pos, ax, title):
    node_to_cluster = {n: i for i, c in enumerate(clusters) for n in c}
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color="lightgray", alpha=0.3)
    nx.draw_networkx_nodes(
        G,
        pos,
        ax=ax,
        node_size=80,
        node_color=[node_to_cluster[n] for n in G.nodes()],
        cmap=plt.cm.tab20,
    )

    ax.set_title(title)
    ax.axis("off")
