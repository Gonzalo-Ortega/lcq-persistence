# Validation against GAP

`lcq_persistence` is pure Python. This folder checks it against
[GAP](https://www.gap-system.org/)'s nilpotent quotient program
[nq](https://gap-packages.github.io/nq/), and times it against running `nq`
on every level of a filtration. None of it is needed to use the package.

| File | What it does |
|---|---|
| `looping_reference.py` | The reference pipeline. It runs GAP's `nq` from scratch at every level (`looping_lcs_persistence.g`), with the original Morse matching (Sage's `DiGraph`) and Sage fp groups. |
| `test_looping_reference.py` | Checks the reference pipeline against barcodes worked out by hand. |
| `test_against_gap.py` | Checks `lcq_persistence` against GAP and the reference pipeline: layers, barcodes, matchings, presentations, and the stored link presentations. |
| `speed_test_against_nq.py` | Times `lcq_persistence` against the `nq` loop. |

## Requirements

You need [SageMath](https://www.sagemath.org/) (for example
`conda create -n lcq-validation -c conda-forge sage gudhi`), with
`lcq_persistence` installed in the same environment (`pip install -e .` at the
root of the repository) and the GAP packages `nq` and `polycyclic`. One test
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
python validation/test_looping_reference.py
python validation/test_against_gap.py --quick    # without --quick: a few minutes
python validation/speed_test_against_nq.py --quick
```

The tests also run with `pytest validation`, and from the notebook
`notebooks/run_tests.ipynb`. `notebooks/timings.ipynb` shows the timings of
`speed_test_against_nq.py` as tables.
