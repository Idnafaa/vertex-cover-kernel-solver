# vertex-cover-kernel-solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Idnafaa/vertex-cover-kernel-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Idnafaa/vertex-cover-kernel-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of graphs up to 40 vertices, built for speed: the solver works on the maximum independent set (MVC = N − α) with bitmask adjacency, splits each graph into components, solves bipartite components exactly by König's theorem (greedy-seeded Kuhn matching), strips leaves by the leaf reduction, and finishes the remaining cores with a Tomita-style maximum-clique branch and bound on the complement graph using greedy colouring bounds — relabelling sparse wide-spread components by ascending degree so the colouring bound bites earlier. Duplicate and reversed edges collapse into the bitmasks for free. Verified against brute force on 6,000 random small graphs with zero mismatches.

## Run it

```sh
python3 -P -s main.py
```

Reads the batch from the single file in `/input` (or `$MAKEFUN_INPUT_DIR` / `$INPUT_DIR`) and writes one answer per line to the matching file in `/output` (or `$MAKEFUN_OUTPUT_DIR` / `$OUTPUT_DIR`); with no input file it falls back to stdin → stdout for local sample checks.

---

<sub>Entered on [make.fun](https://make.fun/?ref=01tnmm85&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
