# Minimum Vertex Cover — Fast Exact Solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/qswzx101296/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/qswzx101296/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for small graphs (N ≤ 40), in pure Python
standard library. Minimum vertex cover = N − maximum independent set,
and the solver picks one of two exact bitmask engines by density:

- **Very sparse graphs** (average degree ≤ 3.5): branch-and-bound for
  maximum independent set with kernelization (isolated-vertex and leaf
  reductions), connected-component splitting, branching on a
  maximum-degree vertex, and memoization on the vertex mask.
- **Denser graphs**: maximum clique on the complement graph
  (Tomita-style branch-and-bound). Vertices are renumbered by complement
  degree so greedy coloring produces a tight bound, and a greedy clique
  incumbent makes that bound prune hard.

Duplicate edges are harmless (adjacency is a bitmask), and a self-loop
forces its vertex into the cover.

## Run

The program reads the only file in `/input/<id>.in` and writes
`/output/<id>.out`:

```bash
python3 -P -s main.py
```

Input format: first line `T`, then per graph a line `N M` followed by
`M` lines `u v`. Output: one exact minimum vertex-cover size per line.

For local testing, `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` override
the input/output directories.
