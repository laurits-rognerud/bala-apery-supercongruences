# Exact triple cases on nine, ten and eleven vertices

Let $g_3(n)$ be the largest number of triples on $n$ vertices for which all unordered disjoint pairs have different unions. The exact values are $g_3(9)=30$, $g_3(10)=39$ and $g_3(11)=48$. The forcing thresholds are 31, 40 and 49 respectively. These values are obtained by exhaustive computation directly from the definition. A July 2026 finite computation recorded the values up through eight vertices (https://www.erdosproblemaday.com/report/643).

## Reproduction

Compile the accompanying source with a GCC or Clang C++17 compiler supporting unsigned 128-bit integers. The verifier uses no external libraries or data.

```sh
g++ -O3 -std=c++17 finite_verify.cpp -o finite_verify
./finite_verify
```

## Why the search is exhaustive

For a family of $M$ triples on $n$ vertices, take a vertex of maximum degree. Its degree is at least $3M/n$, since every triple contributes three incidences. Its link is the ordinary graph on the other $n-1$ vertices whose edges paired with the chosen vertex are triples of the family. Denote the link by $G$.

For a five-set $U$ of noncentral vertices, each link edge $e$ in $U$ specifies a triple $U\setminus e$. Selecting two different such triples creates a repeated union on $U$ together with the centre. The verifier builds a graph whose vertices are all noncentral triples. It marks all pairs specified by the same five-set as incompatible. Any possible outside family must be a clique in the graph of compatible pairs. Thus if no clique of at least $M-|E(G)|$ vertices exists, where $|E(G)|$ counts the link edges, that link cannot give a family of size $M$. These necessary conditions alone exclude the targets on nine and ten vertices.

To generate every link, add a new vertex to every graph of the preceding order with each possible neighborhood, then retain one representative per isomorphism class. The canonical-label routine sorts vertices by their degree and by the multiset of their neighbors' degrees, then minimizes the encoded adjacency matrix under every permutation inside tied groups. Every graph has a predecessor obtained by deleting one vertex.

The clique search builds a proper greedy coloring of each candidate induced subgraph. A clique uses each color at most once. It branches in reverse color order and discards a remaining prefix only when its number of colors is less than the number of additional members required. This bound is integer-exact. For the lower bounds the program constructs a full star plus a matching outside its centre, then checks every disjoint pair directly for duplicate unions.

| Vertices | Target excluded | Link graph classes | Eligible by degree | Clique-search nodes | Lower witness |
|---:|---:|---:|---:|---:|---:|
| 9 | 31 | 12,346 | 10,845 | 12,723 | 30 |
| 10 | 40 | 274,668 | 268,407 | 352,394 | 39 |

For $n=11$ the same link catalogue covers a second search. Delete a minimum-degree vertex from a hypothetical family of 49 triples. Average degree is $147/11$, so at least $49-13=36$ triples remain. The ten-vertex maximum gives the upper bound 39. For each residual size 36 through 39, enumerate all admissible ten-vertex families using their maximum-degree vertex and the same link graphs. In addition to the clique restrictions through the pivot, track the disjoint-pair unions among the noncentral triples. Doing so enforces admissibility on all ten vertices.

For each residual family, form a graph on the 45 pairs of old vertices. These are the possible edges of the new vertex's link. Two edges are incompatible exactly when their complementary triples in some five-set are both in the residual family. A clique represents an admissible extension. The program searched 11,553,129 recursion nodes in the residual-family enumeration and checked 22,699 candidates (some may be isomorphic). No residual family supported enough new triples to reach 49. The explicit 48-edge lower witness on 11 vertices was checked from the definition.

A separate implementation used pairwise intersection and neighbor tests to build the compatibility graph. It gave the same nine- and ten-vertex optima. The eleven-vertex prototype and the standalone verifier both enumerated 22,699 residual candidates using the same deletion and extension argument. These finite computations are independent of the asymptotic proof.
