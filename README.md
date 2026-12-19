# Fastest Python 3.13 Maze Shortest-Path Solver

![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)
![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ilhamramadan28/make-fun-maze-solver-19des/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/ilhamramadan28/make-fun-maze-solver-19des/reward.svg)

Entry for the [Fastest Python 3.13 Maze Shortest-Path Solver](https://make.fun/bounty/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447) bounty on make.fun: for every maze in the input file, write the number of moves in a shortest S-to-E path, or -1 when E cannot be reached. Among entries passing every hidden test, the least total CPU time wins.

`main.py` (pure Python standard library) reads the single `$MAKEFUN_INPUT_DIR/<id>.in` file (default `/input/<id>.in`), mazes separated by one empty line, and writes one answer per maze to `$MAKEFUN_OUTPUT_DIR/<id>.out` (default `/output/<id>.out`), mode 0644.

No single search is fastest on every maze shape, so the solver picks per maze from cheap statistics — wall fraction sampled from row blocks, long wall runs, and row/column structure:

- **A\* with a Dial bucket queue** (Manhattan heuristic, f = g + h buckets, no heap) for open, lightly walled, pillared, roomed and well-looped grids, where it explores a narrow band toward E.
- **Whole-grid bitset BFS** over Python integers (one bit per cell, frontier widened with shifts) for the percolation band of random walls and for sparse-wall barriers, where its cost follows path length × grid words in C.
- **Bidirectional level BFS** over a wall-padded byte grid, always expanding the smaller frontier, for perfect mazes, serpentine corridors and dense walls, where the other two blow up.

A\* and bitset runs carry work caps and fall back to bidirectional BFS, so a maze that fools the classifier (an enclosed exit, a winding corridor) costs a bounded detour instead of the whole time cap. Trivial shapes short-circuit: adjacent S/E, one-row and one-column grids, and wall-free grids (the Manhattan distance).

Local benchmark (Python 3.12, 28 generated mazes of the hidden-test kinds, ~300k cells each): hybrid 0.96 s total vs 1.72 s bidirectional-only, 2.00 s A\*-only and 9.6 s bitset-only; the public practice test solves in ~29 ms. Correctness fuzzed against a plain BFS on 3,000 random small mazes plus all public examples.

---

Built for [make.fun](https://make.fun/?ref=wa8qfxzr)
