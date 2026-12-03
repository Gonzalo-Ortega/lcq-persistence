# lcq-persistence

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24474871.svg)](https://doi.org/10.5281/zenodo.24474871)

Persistent lower central series quotients (lcq barcodes) of filtered
2-dimensional CW complexes, in pure Python.

A filtration of complexes $X_0 \subseteq X_1 \subseteq \dots \subseteq X_N$ induces a
sequence of fundamental groups $G_t = \pi_1(X_t)$. For every $k \geq 1$,
the layers $\gamma_k(G_t) / \gamma_{k+1}(G_t) \otimes \mathbb{F}$ of their
lower central series, with the maps induced by the inclusions, form a
persistence module, and this package computes its barcode. Layer 1 is $H_1$,
so its barcode is the $H_1$ barcode. The higher layers can tell apart
spaces that homology cannot: a torus from $S^2 \vee S^1 \vee S^1$, or the
complement of the Borromean rings from that of the unlink. Over $\mathbb{F}_p$,
the barcodes also see the $p\text{-torsion}$ of the layers: $\mathrm{lcq}_3$
over $\mathbb{F}_2$ tells a Klein bottle from $S^1 \vee \mathbb{R}P^2$, which
have the same homology over every field.

## Installation

Python 3.10 or later:

```bash
pip install lcq-persistence
```

or, to work on the code or reproduce the paper:

```bash
git clone https://github.com/Gonzalo-Ortega/lcq-persistence.git
cd lcq-persistence
pip install -e .
```

This also installs GUDHI, NumPy, SciPy and Matplotlib, which the examples,
the point cloud filtrations and the plots use. The computation of the
barcodes itself needs nothing beyond Python.

## Quick start

```python
import gudhi as gd
from lcq_persistence import C2CWComplex

# Two loops at level 0, filled in by one triangle at level 1 and another at
# level 2: pi_1 goes F_2 -> Z -> 1.
st = gd.SimplexTree()
for edge in ([0, 1], [1, 2], [0, 2], [1, 3], [0, 3]):
    st.insert(edge, filtration = 0)
st.insert([0, 1, 2], filtration = 1)
st.insert([0, 1, 3], filtration = 2)

X = C2CWComplex.from_simplex_tree(st)
barcodes = X.lcs_barcodes(max_layer = 3)
# {1: [(1, (0, 2)), (1, (0, 1))],
#  2: [(2, (0, 1))],
#  3: [(3, (0, 1)), (3, (0, 1))]}
```

The filtration values are the levels $0, 1, \dots, N$, and only the
2-skeleton is used. `lcs_barcodes` returns `{layer: barcode}`, each barcode
in GUDHI's format `[(layer, (birth, death)), ...]`, so
`gd.plot_persistence_barcode(barcodes[2])` draws one layer.
`X.plot_barcodes(max_layer = 3)` draws all of them on the same axis. With
`p = 2`, either call gives the barcodes over $\mathbb{F}_2$, and likewise
for any prime `p`.

## Tutorials

Two notebooks go further, with their outputs:

- [getting_started.ipynb](https://github.com/Gonzalo-Ortega/lcq-persistence/blob/main/notebooks/getting_started.ipynb)
  builds filtered complexes in each of the ways the package takes them: from
  a GUDHI simplex tree, by hand, as the Rips filtration of a point cloud, as
  the complement of a union of balls in $\mathbb{R}^3$, and from a filtered
  group presentation. It ends with `persistent_lcs`, which takes nested
  group presentations without any complex.
- [examples.ipynb](https://github.com/Gonzalo-Ortega/lcq-persistence/blob/main/notebooks/examples.ipynb)
  draws and computes the examples of `lcq_persistence.examples`, each a
  function that returns one filtered complex: the torus and $S^2 \vee S^1 \vee S^1$,
  link complements, Rips filtrations of point clouds, torsion over $\mathbb{F}_2$,
  and molecular rings.

The molecular examples download their crystal structure (about 5 MB each)
the first time, to `~/.cache/lcq_persistence`, or to the directory in the
environment variable `LCQ_PERSISTENCE_DATA`.

## Reproducing the paper

From a clone of the repository:

```bash
pip install -e .
experiments/run_all.sh        # about 15 minutes, under 3 GB of memory
```

This runs every experiment of the paper and writes its results, figures and
tables to
[experiments/](https://github.com/Gonzalo-Ortega/lcq-persistence/tree/main/experiments).
It then runs `check_results.py`, which compares the results with the values
that the paper states and prints PASS or FAIL for each. The experiments are:

- Rips filtrations of point clouds over $\mathbb{Q}$, $\mathbb{F}_2$ and $\mathbb{F}_3$,
  with thousands of levels;
- the hand-made filtrations, the link complements and the molecular rings;
- their persistent homology, with GUDHI;
- two baselines that recompute every level from scratch: this package's own
  nilpotent quotient algorithm, and GAP's `nq`. The GAP runs also check the
  layers and barcodes at every level where critical cells enter;
- bigger examples on real data, with up to a million cells.

Some parts need more than Python, and are skipped without it. The GAP
baseline needs SageMath with GAP's `nq`
([tests/gap/](https://github.com/Gonzalo-Ortega/lcq-persistence/tree/main/tests/gap)
says how to install it). The drawings of the hand-made and link filtrations
need `pdflatex` and `pdftoppm`. The molecular and bigger examples download
about 30 MB of data the first time.

The results of the last run are kept in `experiments/results/`, with the
machine and the versions they ran on. The
[README](https://github.com/Gonzalo-Ortega/lcq-persistence/tree/main/experiments/README.md)
of `experiments/` says what each script does, and which result, table and
figure goes with each part of the paper.

## How it works

1. **Discrete Morse matching.** The matching only pairs cells that enter at
   the same level. The fundamental groups of the levels then have nested
   presentations: each one is the previous one plus some generators and
   relators.
2. **Persistent nilpotent quotients.** Nickel's nilpotent quotient
   algorithm runs on the first level. Its consistent polycyclic
   presentation is then updated level by level: by Tietze moves, which
   eliminate the new generators that a new relator solves, and by normal
   closures of the new relators. When some new generators stay free, the
   level is a restart: Nickel's algorithm runs again, on the pc relations of
   the previous quotient, the new generators and the relators left. The
   layers of every level and the maps between them come from this single
   sweep, for all layers up to `max_layer` at once. All the arithmetic is
   exact.
3. **Barcodes.** Each layer becomes a presentation of a graded module over
   the polynomial ring $k[t]$, with $k = \mathbb{Q}$ or $\mathbb{F}_p$, whose
   barcode is computed by a sparse column reduction.

The cost grows quickly with the first Betti number $b_1$ of the early
levels. By Witt's formula, layer $k$ has about $b_1^k / k$ generators.
Start the filtration later (for example `min_edge_length` in
`rips_simplex_tree`), or ask for fewer layers, when $b_1$ is large.

The code is in `src/lcq_persistence/`:

| Step | Code |
|---|---|
| filtered CW complexes, from simplex trees, by hand or from presentations | `c2cw_complex.py` (`C2CWComplex`); Rips and ball-complement filtrations in `filtrations.py` |
| the filtered acyclic matching (a spanning tree built level by level, then pairs of 1-cells and 2-cells of the same level) | `algorithms/morse_matching.py` (`generate_matching`) |
| the nested presentations of the persistent fundamental group | `algorithms/persistent_fundamental_group.py` (`nested_filtrated_presentations`) |
| the single sweep of persistent nilpotent quotients | `algorithms/persistent_nilpotent_quotients/persistence.py` (`persistent_lcs`) |
| one step of the sweep: Tietze moves, normal closure and quotient, restart | `updates.py` (`update`, `tietze_eliminate`, `normal_closure`, `quotient`, `compressed_restart`) |
| Nickel's nilpotent quotient algorithm: class 1, then the layer step from class $c$ to $c + 1$ | `quotient_system.py` (`nilpotent_quotient`, `class_step`) |
| polycyclic presentations and collection | `pc_presentation.py` (`PcPresentation`) |
| the layers, the maps between them, and their barcodes over $\mathbb{Q}$ or $\mathbb{F}_p$ | `persistence.py` (`layer`, `layer_map`, `PersistentLCS.graded_presentation`), `algorithms/graded_smith_normal_form.py` (`graded_barcode`) |
| the whole pipeline, complex to barcodes | `lcs_pipelines.py` (`lcs_barcodes`), also `X.lcs_barcodes` |

The files `updates.py`, `quotient_system.py` and `pc_presentation.py` are in
`algorithms/persistent_nilpotent_quotients/`, like `persistence.py`. Each
file there only builds on the ones listed before it in its docstring.

## Tests

```bash
pytest
```

The tests are pure Python and take about 20 seconds. They check the
algorithm on worked examples and random filtrations against independent
computations. They also compare the barcodes of the example complexes with
stored ones, which agree with GAP's `nq`. The checks against GAP itself are
in
[tests/gap/](https://github.com/Gonzalo-Ortega/lcq-persistence/tree/main/tests/gap):
they need SageMath with GAP's `nq`, and `pytest` skips them without it.

## Use of AI tools

Parts of the code, tests and documentation in this repository were written with
the help of an AI coding assistant, under the author's direction and review.
The author is responsible for the code and its results,
which are checked by the tests in `tests/` and against GAP's nilpotent
quotient program `nq` in `tests/gap/` and `experiments/`.

## Citing

If you use this package in your work, please cite it. GitHub's "Cite this
repository" button gives the reference, from
[CITATION.cff](https://github.com/Gonzalo-Ortega/lcq-persistence/blob/main/CITATION.cff).
The DOI [10.5281/zenodo.24474871](https://doi.org/10.5281/zenodo.24474871)
cites all versions, and each release also has its own DOI on Zenodo:
version 0.2.0 is [10.5281/zenodo.24723574](https://doi.org/10.5281/zenodo.24723574),
and version 0.1.0 is [10.5281/zenodo.24474872](https://doi.org/10.5281/zenodo.24474872).

## License

GNU General Public License, version 3 or later: see
[LICENSE](https://github.com/Gonzalo-Ortega/lcq-persistence/blob/main/LICENSE).
