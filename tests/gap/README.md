# Checks against GAP

`lcq_persistence` is pure Python. The tests in this folder check it against
[GAP](https://www.gap-system.org/)'s nilpotent quotient program
[nq](https://gap-packages.github.io/nq/). They use a reference pipeline that
runs `nq` from scratch on every level of a filtration. None of it is needed to
use the package, and `pytest` leaves this folder out when SageMath is not
installed (`conftest.py`).

| File | What it does |
|---|---|
| `looping_reference.py` | The reference pipeline. It runs GAP's `nq` from scratch at every level (`looping_lcs_persistence.g`), with the original Morse matching (Sage's `DiGraph`) and Sage fp groups. |
| `looping_lcs_persistence.g` | The GAP code of the reference: the layers of a nilpotent quotient with explicit generators, and the maps that a homomorphism induces on them. |
| `test_looping_reference.py` | Checks the reference pipeline against barcodes worked out by hand. |
| `test_against_gap.py` | Checks `lcq_persistence` against GAP and the reference pipeline. It covers the layers, barcodes, matchings and presentations, and the stored link presentations, which must be HAP's. |

`experiments/gap_baseline.py` uses the same GAP code to compare every
filtration of the experiments with `nq`, at every level where critical cells
enter.

## Requirements

You need [SageMath](https://www.sagemath.org/), for example from
`conda create -n lcq-validation -c conda-forge sage gudhi`. Install
`lcq_persistence` in the same environment (`pip install -e .` at the root of
the repository), together with the GAP packages `nq` and `polycyclic`. One test
also uses `HAP`, and is skipped without it.

The GAP that comes with conda-forge's Sage includes `polycyclic`, but not `nq`
or `HAP`. GAP also loads packages from `~/.gap/pkg`, so you can install them
there:

1. Download [nq](https://gap-packages.github.io/nq/) and unpack it into
   `~/.gap/pkg`. It is a C program, so compile it against Sage's GAP (this
   needs a C compiler and GMP):

   ```bash
   cd ~/.gap/pkg/nq-*
   ./configure --with-gaproot=$CONDA_PREFIX/lib/gap
   make
   ```

2. For the HAP test only: unpack [HAP](https://gap-packages.github.io/hap/)
   and the packages it needs that Sage lacks
   ([aclib](https://gap-packages.github.io/aclib/),
   [cryst](https://gap-packages.github.io/cryst/),
   [crystcat](https://gap-packages.github.io/crystcat/) and
   [Polymaking](https://gap-packages.github.io/polymaking/)) into `~/.gap/pkg`.

3. Check that they load:

   ```bash
   python -c "from sage.all import libgap; print(libgap.LoadPackage('nq'), libgap.LoadPackage('hap'))"
   ```

## Running

From the root of the repository:

```bash
python tests/gap/test_looping_reference.py
python tests/gap/test_against_gap.py --quick    # without --quick: a few minutes
```

With SageMath installed, `pytest` runs these tests along with the others.
