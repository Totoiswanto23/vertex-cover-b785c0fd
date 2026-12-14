# vertex-cover-b785c0fd

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Totoiswanto23/vertex-cover-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Totoiswanto23/vertex-cover-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to 40 vertices, in pure Python (standard library only). Minimum vertex cover is `N` minus the maximum independent set size, and two exact bitmask kernels split the work: a branch-and-reduce independent-set search (degree-0/1 and triangle reductions, component splitting, memoised branching on a highest-degree vertex) for sparse and medium graphs, and a maximum-clique search on the complement graph with a greedy colouring bound for dense ones. Duplicate edges are harmless — adjacency is a Python-int bitmask per vertex.

## Run it

```sh
python3 main.py < sample.txt
```

In grading it reads the single batch file in `/input` (or `$MAKEFUN_INPUT_DIR`) and writes one integer per line to the matching file in `/output` (or `$MAKEFUN_OUTPUT_DIR`); with no input file present it falls back to stdin/stdout.

---

<sub>Entered on [make.fun](https://make.fun/?ref=r011v8ch&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
