# Walktrap algorithm for graph community detection
Source: [https://arxiv.org/abs/physics/0512106](https://arxiv.org/abs/physics/0512106)

## Definitions


- Adjacency matrix with a self-loop on every vertex: $A + I$
- Degree of vertex $k$ : $d(k) = \sum_{j=1}^{n} A_{kj}$
- Normalize $A$ to get the transition matrix $P$: $P_{ij} = \frac{A_{ij}}{d(i)}$
- $P^t_{ik}$ is the probability of walking from $i$ to $k$ in $t$ steps.

- Distance between two vertices (Euclidean distance between two rows)

    $$
    r_{ij} = \sqrt{\sum_{k=1}^{n} \frac{\left(P^t_{ik} - P^t_{jk}\right)^2}{d(k)}}
    $$

- Distance between two communities
    (average of its members' rows)
    $$
    P^t_{Ck} = \frac{1}{|C|} \sum_{i \in C} P^t_{ik}
    $$

    $$
    r_{C_1 C_2} = \sqrt{\sum_{k=1}^{n} \frac{\left(P^t_{C_1 k} - P^t_{C_2 k}\right)^2}{d(k)}}
    $$

- Cost of merging two communities

    $$
    \Delta\sigma(C_1, C_2) = \frac{1}{n} \cdot \frac{|C_1|\,|C_2|}{|C_1| + |C_2|} \cdot r_{C_1 C_2}^2
    $$

## Algorithm
Input: graph $G$ with $n$ vertices, walk length $t$

matrix is row stochastic

start with each node in separate cluster
$$
\mathcal{P} \leftarrow \big\{\{1\}, \{2\}, \dots, \{n\}\big\}, \qquad \mathcal{P}_{best} \leftarrow \mathcal{P}
$$

repeat $n - 1$ times:

1. Among all pairs $(C_1, C_2)$ of communities in $\mathcal{P}$ that are adjacent(there is an edge between some vertex of $C_1$ and some vertex of $C_2$), choose the pair with the smallest $\Delta\sigma(C_1, C_2)$.
2. If there is no adjacent pair stop
3. Replace $C_1$ and $C_2$ in $\mathcal{P}$ by $C_1 \cup C_2$.
4. $Q \leftarrow \text{modularity}(\mathcal{P})$
5. If $Q > \text{modularity}(\mathcal{P}_{best})$: $\mathcal{P}_{best} \leftarrow \mathcal{P}$

return $\mathcal{P}_{best}$

## Authors
- Aleksandra Idczak
- Mikołaj Twardowski