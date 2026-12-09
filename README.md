# Cube 20 Census

How many Rubik's Cube positions need exactly 16, 17, 18, 19 or 20 moves to solve? Every position can be solved in 20
moves or fewer (proved in 2010), and the counts for 0 to 15 moves are known exactly, but the rest are only estimates.
This project computes them exactly, and lists every 20-move position, by splitting the cube's 43 quintillion positions
into cosets and solving them one by one on volunteered computers.

Live progress: https://weston.github.io/cube20-census/

## Contribute

Requirements: Linux or macOS, Python 3.8+, a C++ compiler (`g++` or `clang++`), and about 7 GB of free RAM for each
coset solved at the same time (machines with 16+ cores and 16+ GB do the most work).

```sh
git clone https://github.com/weston/cube20-census
cd cube20-census
python3 contribute.py register YOUR_NAME   # once: creates your API key (~/.config/cube20/key)
python3 contribute.py selftest             # optional: builds the solver and checks it (~3 minutes)
python3 contribute.py run                  # works until you stop it with Ctrl-C
```

If someone gave you a key, skip `register` and run `CUBE20_KEY=c20_... python3 contribute.py run` (or save the key
in `~/.config/cube20/key`).

* The first `run` compiles the solver and builds a 1.4 GB lookup table in `build/` (a few minutes, once).
* A coset takes about an hour on a 16-core machine, longer on smaller ones. The solver runs at low priority, so
  the machine stays usable, but it will keep the CPU busy.
* Ctrl-C stops cleanly: unfinished cosets go back to the queue. Run it again to continue.
* Several machines can share one key; give each a different `--machine NAME`.
* `python3 contribute.py status` shows your credited cosets and the project totals.

Results are checked automatically before they count: every reported 20-move position is verified, all previously
known positions of the coset must be present, and a share of cosets is independently recomputed. New contributors'
first results are confirmed this way before they are credited.

## How it works

The cube group is split by Kociemba's subgroup H = <U, D, R2, L2, F2, B2> into 2,217,093,120 cosets of
19,508,428,800 positions each (138,639,780 up to symmetry). Tomas Rokicki's coset solver (`solver/c20`, from
[cube20.org](https://www.cube20.org/)) searches every move sequence of up to 19 moves into a coset, so it learns the
exact distance of every position in it: positions it never reaches are exactly 20 moves away. Each result carries the
coset's exact count at every distance and its list of 20-move positions.

## Files

* `contribute.py` - the client (stdlib Python): builds the solver, fetches work, runs it, reports results.
* `solver/` - solver sources (`c20`: coset solver and optimal solver; `tp`: two-phase solver used for verification).
* `docs/` - the public progress page (GitHub Pages).
* `AGENTS.md` - instructions for AI coding agents asked to set this up.
