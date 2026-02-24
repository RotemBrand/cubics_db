# Cubic Graphs Reliability Database

A curated dataset of **5,535 cubic (3-regular) graphs** annotated with graph-theoretic and reliability properties, released as a companion to the paper:

> **"Large-girth graphs are the most reliable"**

---

## Background and Motivation

The *all-terminal reliability* of a graph is the probability that the graph remains connected when each edge fails independently with a fixed probability *p*. A central open question in network reliability is: **which graph topology is the most reliable?**

This database directly supports the answer developed in the paper. The key theoretical finding is that **regular graphs with high girth and no non-trivial minimal cut sets** are the most reliable near *p = 0*. Moreover, each most-reliable cubic graph on *2(r−1)* nodes is the structural core of the most reliable sparse graph with redundancy *r* and any sufficiently large number of vertices.

To identify these optimal graphs computationally, the paper required evaluating reliability polynomials across thousands of cubic graphs — a computationally intensive task. This database stores the results of those computations so they can be reused, explored, and extended by other researchers.

The initial graph collection is drawn from the [House of Graphs](https://houseofgraphs.org/meta-directory/cubic) database.

---

## Files

| File | Description |
|---|---|
| `graphs.csv` | One row per cubic graph; basic and reliability properties |
| `marked_graphs.csv` | One row per (graph, number of long chains) pair; optimal long-chain configurations for sparse graph constructions |
| `most_reliable.pdf` | Visual summary of the most reliable cubic graphs for each redundancy *r ≤ 19* (reproduced from the paper). For each graph the figure indicates: girth, whether it is known to be **uniformly most reliable** (proven in prior literature), and whether it is **tree-balanced** (a necessary condition for a uniformly most reliable sparse graph to exist at that redundancy level). |
| `most_reliable_marked.pdf` | Drawings of all **120 marked structure graphs** whose structure graph has `atr_rank_small = 1` and `is_tree_balanced = True`, together with the optimal long-chain placements. |

---

## `graphs.csv` — Column Reference

Each row represents a unique cubic graph.

| Column | Type | Description |
|---|---|---|
| `graph6` | string | Canonical graph identifier in [graph6 format](https://users.cecs.anu.edu.au/~bdm/data/formats.txt). Uniquely identifies the graph and can be decoded directly by NetworkX (`nx.from_graph6_bytes`). |
| `n_nodes` | int | Number of vertices *n*. |
| `n_edges` | int | Number of edges *m*. For cubic graphs, *m = 3n/2*. |
| `girth` | int | Length of the shortest cycle. High girth is the primary structural property associated with high reliability near *p = 0*. |
| `tree_num` | int | Number of spanning trees, computed via Kirchhoff's Matrix-Tree theorem. Determines reliability near *p = 1* — a graph with more spanning trees is more reliable near one. |
| `rank_tree_num` | int | Rank of the graph by `tree_num` among all graphs with the same `n_nodes`, from largest (rank 1) to smallest. |
| `is_tree_balanced` | bool | `True` if removing any single edge yields the same number of spanning trees. A non-tree-balanced structure graph implies **no uniformly most reliable sparse graph exists** for the corresponding redundancy level (see Lemma on Non-Tree-Balanced Graphs). |
| `has_ntmcs` | bool | `True` if the graph contains a non-trivial minimal cut set (NTMCS) of size equal to its girth. A graph with no NTMCs at its girth level is more reliable near *p = 0* than any graph with a smaller girth or with NTMCs. |
| `hamiltonian_cycle` | list[int] | A Hamiltonian cycle as an ordered list of vertex indices, if one exists; `[]` otherwise. |
| `atr` | list[float] | Coefficients of the all-terminal **unreliability** polynomial *U_G(p)*, stored in power-series form: `[a_1, a_2, ..., a_m]` so that *U_G(p) = Σ aₖ pᵏ*. Computed via tree-decomposition for efficiency. |
| `atr_rank_small` | int | Reliability rank near *p = 0* among all graphs with the same `n_nodes`, based on the lexicographic order of the unreliability polynomial coefficients from smallest to largest degree. Rank 1 = most reliable near zero. |
| `edge_list` | list[tuple] | Edge list of the graph as a list of `(u, v)` tuples, for convenience. |

---

## `marked_graphs.csv` — Column Reference

A *marked structure graph* is a cubic graph together with a designated subset of *λ* edges (long chains). This table records, for each graph and each value of *λ*, the optimal placement of long chains for constructing the most reliable sparse graph.

Each row corresponds to one `(graph, n_long_chains)` combination.

| Column | Type | Description |
|---|---|---|
| `graph6` | string | Graph identifier (same as in `graphs.csv`). |
| `n_nodes` | int | Number of vertices in the structure graph. |
| `n_edges` | int | Number of edges (chains) in the structure graph. |
| `girth` | int | Girth of the structure graph. |
| `n_long_chains` | int | Number of long chains *λ* (edges designated as longer). Together with the base chain length *c*, determines the total vertex count of the sparse graph via *n = 2(r−1) + (c−1)·3(r−1) + λ*. |
| `A5_terms_rank` | int | Rank of this (graph, λ) configuration among all configurations with the same `n_nodes` and `n_long_chains`, based on lexicographic minimization of the *γ_{k,j}* coefficients for *k ≤ 5*. Rank 1 = asymptotically most reliable. |
| `optimal_A5_terms.long_chains` | list[tuple] | The edge subset (as vertex-pair tuples) achieving the best *A5 terms*: the *γ_{k,j}* coefficients for *k ≤ 5* that govern reliability for large *n*. |
| `optimal_A5_terms.A5_terms` | dict | The actual minimized *γ_{k,j}* values, keyed by readable names (e.g. `"b_3"`, `"mu1"`, `"mu_2"`, `"beta_3 + 4*beta_4"`). Values of `100000000` indicate the coefficient is not applicable or not reachable. |
| `optimal_long_chains.long_chains` | list[tuple] | The edge subset that minimizes the *separation vector* **μ** = (μ₁, μ₂, …) — the number of long-chain pairs at each graph distance. Minimizing **μ** optimally spreads the long chains through the graph. |
| `optimal_long_chains.optimal_separation_vector` | list[int] | The lexicographically-minimal separation vector **μ** achievable for this graph and *λ*. |
| `optimal_long_chains.is_optimize_A5_and_separation` | bool | `True` if the same long-chain placement simultaneously minimizes both the *A5 terms* and the *separation vector*. A `True` value is a necessary condition for the graph to be a candidate uniformly most reliable structure. |

---

## How to Read the Database

### Quick start with pandas

```python
import pandas as pd
import networkx as nx

# Load graphs
df = pd.read_csv("graphs.csv")

# Decode a graph from its graph6 string
row = df.iloc[0]
G = nx.from_graph6_bytes(row["graph6"].encode())

# Parse polynomial (stored as a string representation of a list)
import ast
atr_coeffs = ast.literal_eval(row["atr"])   # [a_1, a_2, ..., a_m]

print(f"Graph: {row['n_nodes']} nodes, girth {row['girth']}, "
      f"tree-balanced: {row['is_tree_balanced']}, "
      f"reliability rank near 0: {row['atr_rank_small']}")
```

### Finding the most reliable cubic graphs near p = 0

```python
# Most reliable cubic graphs per vertex count (no non-trivial cut sets, rank 1)
most_reliable = df[(df["atr_rank_small"] == 1) & (df["has_ntmcs"] == False)]
print(most_reliable[["n_nodes", "girth", "tree_num", "is_tree_balanced"]])
```

### Finding candidate uniformly most reliable marked structures

```python
mdf = pd.read_csv("marked_graphs.csv")

# Candidates: rank-1 A5 terms AND A5+separation is simultaneously optimal
candidates = mdf[
    (mdf["A5_terms_rank"] == 1) &
    (mdf["optimal_long_chains.is_optimize_A5_and_separation"] == True)
]
print(candidates[["graph6", "n_nodes", "girth", "n_long_chains",
                  "optimal_A5_terms.A5_terms"]])
```

---

## Relation to the Paper

| Database Column | Paper Concept |
|---|---|
| `girth` | Girth *g*; high-girth graphs minimize non-trivial cut sets |
| `has_ntmcs` | Absence of non-trivial minimal cut sets → graph is in **𝒟_{n,m}(g)** |
| `atr_rank_small` | Lexicographic rank of unreliability; rank 1 ↔ membership in **𝒜_{g(k−2)}** |
| `is_tree_balanced` | Tree-balancedness criterion (Lemma on Non-Tree-Balanced Graphs) |
| `tree_num` / `rank_tree_num` | Maximized near *p = 1*; governs existence of uniformly most reliable graph |
| `n_long_chains` (*λ*) | Number of long chains; sets vertex count of the sparse graph |
| `optimal_A5_terms` | Minimization of *γ_{k,j}* for *k ≤ 5* (Lemma: Extension of Coefficient Comparison) |
| `optimal_long_chains` | Minimization of separation vector **μ** (Lemma: Minimizing *γ_{k,2}*) |
| `is_optimize_A5_and_separation` | Necessary condition for candidate uniformly most reliable marked structure |

---

## Citation

If you use this database, please cite:

```
[Paper citation TBD upon publication]
```

The initial graph collection is sourced from:

> Coolsaet, K., D'hondt, S., & Goedgebeur, J. (2023). *House of Graphs 2.0: A database of interesting graphs and more*. Discrete Applied Mathematics, 325, 97–107. https://doi.org/10.1016/j.dam.2022.10.013
