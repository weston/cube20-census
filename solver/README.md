# Solver sources

All code in this directory was written by **Tomas Rokicki** for the proof that God's Number is 20
(Rokicki, Kociemba, Davidson and Dethridge; [cube20.org](https://www.cube20.org/)). Original sources:
[github.com/rokicki/cube20src](https://github.com/rokicki/cube20src) and [cube20.org/src](https://www.cube20.org/src/).
The `.cpp` files here are the C++ generated from his literate (CWEB) sources; his documentation of how each program
works is in the `.w` files and PDFs at those links. Each subdirectory carries the original LICENSE file.

* `c20/hcoset3.cpp` - Rokicki's coset solver, unchanged. It enumerates every move sequence into a coset of Kociemba's
  subgroup H and records which positions are reached at each depth.
* `c20/hcoset3h.cpp` - the version the client runs: `hcoset3.cpp` with two small performance patches made for this
  project (a leaf filter that skips work in the last search level, and prefetching of pruning-table lookups). They
  change speed only; results are identical, which `contribute.py selftest` checks.
* `c20/hcoset3f.cpp`, `c20/hcoset3m.cpp` - intermediate experimental variants, kept for reference.
* `c20/nxopt.cpp` - Rokicki's optimal solver, used to prove that a claimed 20-move position has no shorter solution.
* `c20/cubepos.*`, `c20/kocsymm.*`, `c20/phase1prune*.*` - his cube representation, coset coordinates and pruning
  tables.
* `tp/` - his two-phase solver (`twophase.cpp`) and its support files, used to quickly find short solutions.

Thank you, Tom.
