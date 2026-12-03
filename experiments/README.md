# Experiments

The experiments of the paper: lcq barcodes of Vietoris–Rips filtrations of
point clouds, of link complements and of molecular rings, over $\mathbb{Q}$, $\mathbb{F}_2$
and $\mathbb{F}_3$, with their persistent homology and a comparison with GAP's `nq`; and
bigger examples on real data.
Everything runs from the repository root, with the code of this repository
(`src/`).

```
pip install -e .                 # or: pip install lcq-persistence
experiments/run_all.sh           # everything, about 15 minutes; or step by step:
python experiments/run_experiments.py all    # the experiments, about 5 minutes
python experiments/gap_baseline.py           # GAP's nq (needs SageMath), about 5 minutes
python experiments/check_results.py          # the values of the paper
python experiments/make_figures.py
python experiments/make_tables.py
python experiments/make_paper_tables.py
```

| file | what it does |
| --- | --- |
| `run_all.sh` | everything below, in order. The GAP comparison runs only when SageMath is installed. |
| `run_experiments.py` | every experiment, one function each: `python experiments/run_experiments.py NAME [NAME ...]` (or `all`) writes `results/NAME.json` |
| `bigger_examples.py` | the data sets of the bigger examples, run by the experiment `bigger` |
| `gap_baseline.py` | GAP's `nq` at every level where critical cells enter, on every filtration but the bigger ones: a baseline, and a check of the layers and barcodes. Written to `results/gap.json`; needs SageMath with GAP's `nq` and `polycyclic` (see `tests/gap/README.md`). |
| `check_results.py` | compares the results with the values stated in the paper (and, for the bigger examples, in the notes), prints PASS or FAIL for each, and writes `results/checks.md` |
| `make_figures.py` | every computed figure, in `figures/` |
| `make_tables.py` | the tables as LaTeX (`tables/*.tex`), and all of them in `tables/tables.md` |
| `make_paper_tables.py` | the four tables of the submitted paper as LaTeX: `tables/paper-timings.tex` (body), and `paper-steps.tex`, `paper-links.tex`, `paper-benchmark.tex` (appendix) |
| `results/` | the results of the last run, with the machine and the versions they ran on |
| `figures/`, `tables/` | the figures and tables of the paper |

## From the paper to the files

| in the paper | experiment (`results/`) | tables and figures |
| --- | --- | --- |
| two filtrations by hand: the torus and $S^2 \vee S^1 \vee S^1$ | `handmade` | `{torus,wedge}-filtration.pdf` (and `.png`): the drawings `{torus,wedge}-level{0,1,2}.pdf` of the levels, with LaTeX arrows; `bars-torus-lcq*.png`, `bars-wedge-lcq*.png` |
| link complements | `links` | `{unlink,hopf-chain,borromean}-complement.pdf` (and `.png`): the drawings `{unlink,chain,borromean}-level{0,1,2}.pdf` of the levels, with LaTeX arrows; `bars-{unlink,chain,borromean}-lcq*.png` |
| point clouds $X$, $Y$, from scale 45 (class 2) and 54 (class 3) | `X2`, `Y2`, `X3`, `Y3` | `rips-{torus,wedge}.png`, `bars-rips-{torus,wedge}-lcq*.png`, `table-rips.tex`, `table-rips-all.tex` |
| torsion: $T$, $K$, $P$ over $\mathbb{Q}$, $\mathbb{F}_2$, $\mathbb{F}_3$ | `torus`, `klein`, `rp2w`, `ph` | `torsion-barcodes.pdf`, `table-rips.tex`, `table-rips-all.tex` |
| molecular Borromean rings, and a [2]catenane | `molecules` | `molecule-*.pdf`, `bars-rings-*-lcq*.png`, `bars-catenane-*-lcq*.png` |
| performance: the stages, GUDHI, GAP | all the above, and `gap.json` | `table-stage-times.tex`, `table-baselines.tex` |
| bigger examples (only in the notes so far) | `bigger` | `table-bigger.tex` |

The drawings of the hand-made filtrations and of the links at each level
(`*-level{0,1,2}.pdf`) are drawn by hand. Every other figure is made by
`make_figures.py`. It sets these filtrations from the drawings of their
levels with LaTeX arrows between them, which needs `pdflatex` and
`pdftoppm`.

## The experiments

**Rips filtrations.** The 2-skeleton of the Vietoris–Rips complex, with one
level for every edge length between the first and the last scale, and every
simplex shorter than the first scale at the first level. All the clouds are
random with seed 0.

| name | example | points | scales | class |
| --- | --- | --- | --- | --- |
| `X2` | `examples.torus_rips()` | 350 on a torus in $\mathbb{R}^3$ (radii 100, 40) | 45–66 | 2 |
| `Y2` | `examples.wedge_rips()` | 340 on $S^2 \vee S^1 \vee S^1$ | 45–66 | 2 |
| `X3` | `examples.torus_rips(min_scale = 54)` | as `X2` | 54–66 | 3 |
| `Y3` | `examples.wedge_rips(min_scale = 54)` | as `Y2` | 54–66 | 3 |
| `torus` | `examples.torus_rips(n_points = 400, min_scale = 54, max_scale = 68)` | 400 on the torus | 54–68 | 3 |
| `klein` | `examples.klein_bottle_rips()` | 400 on a Klein bottle in $\mathbb{R}^4$, the angles of `torus` | 54–68 | 3 |
| `rp2w` | `examples.rp2_wedge_rips()` | 324 on $S^1 \vee \mathbb{R}P^2$ in $\mathbb{R}^5$ | 54–68 | 3 |

`torus`, `klein` and `rp2w` are the torsion experiment. The layers of the
Klein bottle group are $\mathbb{Z} \oplus \mathbb{Z}/2, \mathbb{Z}/2, \mathbb{Z}/2, \dots$,
and those of $\pi_1(S^1 \vee \mathbb{R}P^2) = \mathbb{Z} * \mathbb{Z}/2$ are
the groups $\mathbb{Z} \oplus \mathbb{Z}/2, \mathbb{Z}/2, (\mathbb{Z}/2)^2$. Their
2-torsion shows as extra infinite bars over $\mathbb{F}_2$ (`X.lcs_barcodes(p = 2)`),
and not over $\mathbb{Q}$ or $\mathbb{F}_3$. The Klein bottle and $S^1 \vee \mathbb{R}P^2$
have the same homology over every field, and only $\mathrm{lcq}_3$ over $\mathbb{F}_2$
tells them apart.

**`handmade`.** `examples.torus()` and `examples.wedge()`: hand-made CW
filtrations of the torus and of $S^2 \vee S^1 \vee S^1$ in three levels, up to
class 3.

**`links`.** `examples.unlink_complement()`, `examples.hopf_chain_complement()`
and `examples.borromean_complement()`: the complements of three rings, losing
a component at each level, up to classes 3 and 5.

**`molecules`.** `examples.borromean_molecule()` and `examples.detached_rings()`
filter the complement of the union of balls around the atoms of the molecular
Borromean rings (COD 1566755), and of the same rings pulled apart. The radius
shrinks from 1.62 to 1.47 Å, with one level per alpha value, up to class 3.
`examples.catenane_molecule()` and `examples.detached_catenane()` do the same
for a [2]catenane, two rings linked once (COD 1566753), with radii from 1.75
to 1.47 Å. The persistent homology of the complement comes from GUDHI's alpha
complex, by Alexander duality. The first run downloads the crystal structures,
about 5 MB each.

**`ph`.** Persistent homology, with GUDHI, of the Rips filtrations of `torus`,
`klein` and `rp2w` up to scale 68 over $\mathbb{F}_2$ and $\mathbb{F}_3$, and
of `X2` up to 66 over $\mathbb{F}_{46337}$, which stands in for
characteristic 0. These are the whole filtrations from scale 0, up to
dimension 3, so that $H_2$ is right.

**`bigger`.** The data sets of `bigger_examples.py`, with up to a million
cells and tens of thousands of levels. They run once each, without the
baseline, and their data (about 20 MB) is downloaded the first time:
- interlocked molecules from the Crystallography Open Database: a Solomon
  link, a Star of David catenane and 12 rings of a chainmail;
- protein links from the Protein Data Bank: a Hopf link and a Solomon link;
- five point clouds of the persistent homology benchmark of Otter et al.

The links come as found and pulled apart, which gives an unlink with the same
persistent homology. The docstring of `bigger_examples.py` says how each one
is built.

**`environment`.** Only the machine and the versions, including those of GAP
and its `nq` package if GAP is installed. Every other result records them too,
without GAP.

## What a result holds

For every filtration, the record has:

- the numbers of cells and of levels;
- the generators and relators of the first level and of all the levels;
- the number of levels where critical cells enter;
- how many levels were computed in each way (`steps`). The first level is a
  `full` nilpotent quotient. After that, a level is `unchanged` (its relators
  are already trivial), a `closure` (a normal closure of the new relators),
  or a `restart` (new free generators: Nickel's algorithm on the pc relations
  of the previous quotient);
- `h`, the largest number of pc generators of a quotient system;
- the layers at the first and the last level (abelian invariants), and at
  every level where the quotient changes (rank and torsion);
- the time of every stage in seconds: the median of 5 runs, each on a
  freshly built complex (one run for the bigger examples);
- the barcodes `bars["Q,k"]`, `bars["F2,k"]` and `bars["F3,k"]` of layer $k$,
  as `[birth, death]` in scale units: edge lengths, radii, or levels for the
  small examples. The death is `null` for a bar still alive at the last
  level.

## The two baselines

Both recompute the nilpotent quotient from scratch at every level where
critical cells enter, on the presentations of the same matching. Neither
computes the maps between the levels, which the barcodes need, so both are
lower bounds for recomputing the barcodes level by level.

- **`from_scratch`** (in every result but the bigger ones) uses Nickel's
  algorithm of this implementation.
- **GAP** (`gap_baseline.py`) runs one GAP session per filtration, with `nq`
  (`LowerCentralFactors`). The loop runs inside GAP and is timed by GAP's
  clock, with the time to build the presentations kept apart from the time
  inside `nq`. To be fair to GAP, it gets the relators that this package works
  with: freely and cyclically reduced, without the trivial and repeated ones.
  The 33,000 to 82,000 critical 2-cells of a Rips filtration leave about a
  thousand nontrivial relators.

  `gap.json` also gives the time of `nq` at the levels where that presentation
  changes alone. The same runs check `lcq-persistence` against GAP:
  - the layers at every one of these levels;
  - the barcodes over $\mathbb{Q}$, $\mathbb{F}_2$ and $\mathbb{F}_3$ of GAP's
    own layer maps, computed between the levels where GAP's layers change or
    new generators enter. At any other level, the map from the level before is
    onto between groups with the same invariants, so an isomorphism.

## Last run

The files in `results/` come from an Intel Core Ultra 5 245 (14 cores,
7.5 GB) running Ubuntu 24.04 under WSL2, with Python 3.12.12, NumPy 2.3.5,
SciPy 1.16.3, GUDHI 3.11.0, GAP 4.14.0 and nq 2.5.11. Every result file
records them, with the commit of the code. The tables made from them are in
`tables/tables.md`, and the checks in `results/checks.md`.

The commit that these files record, `8d8a660b8187-dirty`, was a working copy
with uncommitted changes, and is not in the history. Running
`run_experiments.py all` again with version 0.2.0 gives the same results
except for the timings: the same cells, levels, steps, layers and barcodes,
and the same checks pass. `gap.json` was not run again.
