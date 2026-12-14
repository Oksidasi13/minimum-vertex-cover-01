![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Oksidasi13/minimum-vertex-cover-01/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Oksidasi13/minimum-vertex-cover-01/reward.svg)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Entry for the make.fun bounty [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd): exact minimum vertex cover sizes for a batch of up to 64 undirected graphs of up to 40 vertices, least CPU wins.

`main.py` (Python 3, standard library only) reads the only `<id>.in` file in the input directory (`MAKEFUN_INPUT_DIR`, default `/input`) and writes one integer per graph to `<id>.out` in the output directory (`MAKEFUN_OUTPUT_DIR`, default `/output`).

Algorithm: minimum vertex cover = N − maximum independent set. Graphs are split into connected components by bitmask BFS, which also 2-colours each component. Bipartite components are solved exactly by König's theorem (maximum matching: greedy pass, then augmenting paths). Other components use a bitmask branch-and-bound maximum-independent-set search with degree-0/1/2 reductions (including degree-2 folding), a min-degree greedy lower bound, a greedy clique-cover upper bound at every search node, degree-ordered relabelling, and branching on a maximum-degree vertex.

MIT licensed — see `LICENSE`.
