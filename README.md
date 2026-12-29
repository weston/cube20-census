# Cube 20 Census

Every Rubik's Cube position can be solved in 20 moves or fewer (proved in 2010). Only a tiny fraction need all 20: an
estimated 490 million of the cube's 43 quintillion positions. Before this project, 102,772,698 of them were known. This
project finds more of them by solving cosets of positions one by one on volunteered computers, in order of how likely
they are to contain 20-move positions. So far it has found over 32 million new ones (see the live site for the current
count).

Live progress: https://weston.github.io/cube20-census/

This project stands entirely on the work of **Tomas Rokicki, Herbert Kociemba, Morley Davidson and John Dethridge**,
who proved that God's Number is 20 ([cube20.org](https://www.cube20.org/)), and on Tomas Rokicki's coset solver, which
does all of the computing here. See [Credits and thanks](#credits-and-thanks).

## Contribute

Requirements: Linux or macOS, Python 3.8+, a C++ compiler (`g++` or `clang++`), and about 7 GB of free RAM for each
coset solved at the same time (machines with 16+ cores and 16+ GB do the most work).

```sh
git clone https://github.com/weston/cube20-census
cd cube20-census
python3 contribute.py register YOUR_NAME   # once: creates your API key (~/.config/cube20/key)
python3 contribute.py selftest             # optional: builds the solver and checks it (4 min on 10 cores, 20 on 4)
python3 contribute.py run                  # works until you stop it with Ctrl-C
```

If someone gave you a key, skip `register` and run `CUBE20_KEY=c20_... python3 contribute.py run` (or save the key
in `~/.config/cube20/key`).

* The first `run` compiles the solver and builds a 1.4 GB lookup table in `build/` (a few minutes, once).
* A coset takes one to two hours on a 16-core machine, longer on smaller ones. The solver runs at low priority, so
  the machine stays usable, but it will keep the CPU busy.
* Ctrl-C stops cleanly: unfinished cosets go back to the queue. Run it again to continue.
* Several machines can share one key; give each a different `--machine NAME`.
* `python3 contribute.py status` shows your credited cosets and the project totals.

A coset counts once two contributors have solved it independently and their results match exactly. Before that, each
result is checked automatically: every reported position must be a valid position in the right coset, all previously
known 20-move positions of the coset must be present, and the per-distance counts must add up. If two results differ, a
third contributor solves the coset. Your cosets show as "awaiting confirmation" until someone else's result matches, so
your name can take a while to appear on the site.

## How it works

The cube group is split by Kociemba's subgroup H = <U, D, R2, L2, F2, B2> into 2,217,093,120 cosets of
19,508,428,800 positions each (138,639,780 up to symmetry). Tomas Rokicki's coset solver (`solver/c20`, from
[cube20.org](https://www.cube20.org/)) searches every move sequence of up to 19 moves into a coset, so it learns the
exact distance of every position in it: positions it never reaches are exactly 20 moves away. Each result carries the
coset's exact count at every distance and its list of 20-move positions.

A coset takes 20 to 30 CPU-core hours, so all 138.6 million (several billion core-hours) are out of reach. Cosets are
therefore solved in order of a ranking by how few move sequences lead into them (Tomas Rokicki's idea), which puts
the cosets richest in 20-move positions first; the queue holds the top 2.9 million.

## Data

Releases on this repository publish the results so far:

* `new_distance20_classes.txt.gz` - every 20-move position found here that is not on the cube20.org list, one per
  line as `N POSITION`: `POSITION` in Singmaster notation, one representative of its class under the cube's 48
  symmetries and inversion, and `N` the number of distinct positions in that class.
* `cosets.tsv.gz` - every solved coset: its rank, coordinates, a move sequence into it, its number of 20-move positions,
  and the exact number of its positions at each distance 0-20.

## Credits and thanks

None of this would be possible without the work of others. Our sincere thanks to:

* **Tomas Rokicki, Herbert Kociemba, Morley Davidson and John Dethridge**, who proved in 2010 that every position of
  the cube can be solved in 20 moves or fewer ("The Diameter of the Rubik's Cube Group Is Twenty", SIAM Journal on
  Discrete Mathematics, 2013). Their site, [cube20.org](https://www.cube20.org/), is the home of that result, the exact
  counts for distances 0-15, and the estimates for 16-20 that this project hopes to pin down.
* **Tomas Rokicki** for the solvers this project runs: the coset solver `hcoset`, the optimal solver `nxopt`, and the
  `cubepos`/`kocsymm` cube library and two-phase solver
  ([cube20.org/src](https://www.cube20.org/src/), [github.com/rokicki/cube20src](https://github.com/rokicki/cube20src)).
  The coset method, the idea of sorting cosets by how few move sequences reach them, and the tools used for
  verification are all his. Our only changes are small performance patches (see [solver/README.md](solver/README.md)).
* **Tomas Rokicki** (with thanks from him to Andrew Skalski for the involutions) for the list of 102,772,698 known
  distance-20 positions ([cube20.org/distance20s](https://www.cube20.org/distance20s/)). Every result is checked
  against it: all known positions of a coset must be present.
* **Herbert Kociemba** for the two-phase algorithm and the subgroup H that defines the cosets
  ([kociemba.org](https://kociemba.org/cube.htm)).
* Everyone who contributes computer time.

Any mistakes in this project are ours, not theirs.

## Files

* `contribute.py` - the client (stdlib Python): builds the solver, fetches work, runs it, reports results.
* `solver/` - Tomas Rokicki's solver sources (`c20`: coset solver and optimal solver; `tp`: two-phase solver used for
  verification); see `solver/README.md`.
* `docs/` - the public progress page (GitHub Pages).
* `AGENTS.md` - instructions for AI coding agents asked to set this up.

## License

The client, site and documentation are under the [MIT License](LICENSE). The solvers in `solver/` are under the GNU
General Public License version 3; see the `LICENSE` file in each solver directory.
