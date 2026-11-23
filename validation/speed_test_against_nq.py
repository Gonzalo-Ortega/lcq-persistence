"""
Times lcq_persistence against the looping pipeline of looping_reference.py,
which runs GAP's nq from scratch on every level, for the LCS layers 1, 2
and 3 (gamma_3 / gamma_4):

  GUDHI       ordinary persistent homology of the simplex tree, for
              reference (only for the datasets that come from one)
  nq loop     looping_reference.looping_lcs_persistence: Morse matching,
              one Sage fp group per level, GAP's nq from scratch on every
              level, graded barcode. It uses the same (pure Python)
              matching function as lcq_persistence, with cross-level
              pairs, so that only the rest of the pipelines differs.
  persistent  C2CWComplex.nested_lcs_persistence: matching of cells of the
              same level, nested presentations, one incremental sweep of
              persistent_nilpotent_quotients, graded barcode

Table 1 times the whole pipelines (with their stages: matching, pi1, LCQ
modules, graded barcode) and checks that they give the same barcodes.
Table 2 times only the LCQ-module step on the same input, the nested
presentations: GAP's nq on every level (lcs_persistence_module, the groups
built in GAP included) against persistent_lcs. It also times persistent_lcs
computing layers 1, 2 and 3 in a single sweep of class 3, which the nq loop
cannot share between layers.

Run with:  python3 validation/speed_test_against_nq.py [--quick]
(--quick skips the slowest cases). Needs Sage, with the GAP packages nq and
polycyclic.
"""

import contextlib
import io
import sys
from time import perf_counter

import looping_reference as ref
from sage.all import libgap

from lcq_persistence import C2CWComplex
from lcq_persistence.algorithms import morse_matching
from lcq_persistence.algorithms.graded_smith_normal_form import GradedSNF
from lcq_persistence.algorithms.persistent_nilpotent_quotients import persistent_lcs
from lcq_persistence.examples import complexes as cx
from lcq_persistence.examples import data_sets as ds

QUICK = '--quick' in sys.argv


def datasets():
    """(name, simplex tree or None, function building a fresh C2CWComplex,
    layers to time)."""
    def from_tree(tree):
        return lambda: C2CWComplex.from_simplex_tree(tree)

    def sublevel(points, n_levels):
        return ds.rips_simplex_tree(
            points, rips_type = 'sublevel', base_index = 0, max_edge_length = 56,
            n_levels = n_levels, max_value = 280, max_dimension = 3,
        )

    torus = ds.torus_grid_point_cloud(n_u = 24, n_v = 7, R = 100, r = 40)
    wedge = ds.sphere_wedge_bouquet_point_cloud()
    layers = (1, 2, 3)

    found = [
        ('Big torus (CW)', None, cx.big_torus_complex, layers),
        ('Simplicial RP2 (CW)', None, cx.simplicial_RP2_complex, layers),
        ('Borromean rings (links)', None, cx.borromean_filtration_complex, layers),
        ('Linked chain (links)', None, cx.linked_filtration_complex, layers),
    ]
    level_counts = (6, 12, 24) if QUICK else (6, 12, 24, 48)
    for n_levels in level_counts:
        for name, points in (('Torus cloud', torus), ('Sphere wedge cloud', wedge)):
            tree = sublevel(points, n_levels)
            found.append((f'{name}, {n_levels} levels', tree, from_tree(tree), layers))
    grid = ds.torus_grid_point_cloud(n_u = 16, n_v = 7, R = 100, r = 50)
    rips = ds.rips_simplex_tree(grid, max_edge_length = 80)
    # Level 0 is the free group of rank 49: its class-2 quotient has 1225
    # pc generators and gamma_3 / gamma_4 alone 39200, so layer 3 is out of
    # reach, and layer 2 only for the persistent pipeline (the nq loop does
    # not finish in 10 minutes).
    found.append(('Torus grid Rips, 5 levels', rips, from_tree(rips), (1, 2)))
    return found


# (dataset, layer) pairs where only the persistent pipeline is timed.
NQ_LOOP_TOO_SLOW = {('Torus grid Rips, 5 levels', 2)}


def nested(X, layer):
    return X.nested_lcs_persistence(lcq_level = layer)


def looping(X, layer):
    return ref.looping_lcs_persistence(
        X, lcq_level = layer, matching = morse_matching.generate_matching
    )


def time_gudhi(tree):
    if tree is None:
        return None
    start = perf_counter()
    tree.compute_persistence()
    tree.persistence_pairs()
    return perf_counter() - start


def time_pipeline(make, pipeline, layer):
    complex_ = make()
    start = perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        barcode = pipeline(complex_, layer)
    return perf_counter() - start, dict(complex_.timings), sorted(barcode)


def time_nq_step(generators, relators, layer):
    """The LCQ-module step on the nested presentations: GAP's nq on every
    level, and persistent_lcs. Returns (nq loop, persistent) in seconds and
    whether the graded SNF barcodes agree."""
    start = perf_counter()
    letters, rels, groups, images = [], [], [], []
    for gens, new_rels in zip(generators, relators):
        letters += gens
        rels += new_rels
        groups.append(ref.gap_group(letters, rels))
    for t in range(len(groups) - 1):
        target = libgap.GeneratorsOfGroup(groups[t + 1])
        n_source = int(libgap.Length(libgap.GeneratorsOfGroup(groups[t])))
        images.append([target[i] for i in range(n_source)])
    gap_input = ref.lcs_persistence_module(groups, images, layer, class_bound = layer)
    nq_time = perf_counter() - start

    start = perf_counter()
    module = persistent_lcs(generators, relators, class_bound = layer)
    new_input = module.graded_presentation(layer)
    new_time = perf_counter() - start

    def bars(snf_input):
        snf = GradedSNF(*snf_input)
        snf.run()
        return sorted(snf.barcode())
    return nq_time, new_time, bars(gap_input) == bars(new_input)


def time_all_layers(generators, relators):
    """persistent_lcs of class 3 with the graded presentations of layers
    1, 2 and 3: all three layers from one sweep."""
    start = perf_counter()
    module = persistent_lcs(generators, relators, class_bound = 3)
    for layer in (1, 2, 3):
        module.graded_presentation(layer)
    return perf_counter() - start


def fmt(seconds, width = 8):
    return ' ' * (width - 1) + '-' if seconds is None else f'{seconds:{width}.3f}'


def stages(total, timings):
    # 'total = matching pi1 lcq snf', or dashes for a pipeline not run
    return (f"{fmt(total)} = {fmt(timings.get('matching'), 6)}"
            f" {fmt(timings.get('pi1'), 6)} {fmt(timings.get('lcq'))}"
            f" {fmt(timings.get('snf'), 6)}")


def skipped(name, layer):
    # The nq loop takes over a minute on layer 3 of RP2: skipped by --quick.
    return QUICK and layer == 3 and name.startswith('Simplicial RP2')


def main():
    header = (f"{'dataset':30} {'cells':>6} {'lev':>3} {'L':>1}  {'GUDHI':>8}  |"
              f" {'nq loop':>8} = {'match':>6} {'pi1':>6} {'LCQ':>8} {'SNF':>6}  |"
              f" {'persist.':>8} = {'match':>6} {'pi1':>6} {'LCQ':>8} {'SNF':>6}  |"
              f" {'speed-up':>8} {'bars':>5}")
    print('Table 1: whole pipelines (seconds; - = not run, see NQ_LOOP_TOO_SLOW)')
    print(header)
    print('-' * len(header))
    presentations = []
    for name, tree, make, layers in datasets():
        complex_ = make()
        cells = sum(len(cells) for cells in complex_.cells_lists)
        levels = complex_.filtration_levels + 1
        gudhi = time_gudhi(tree)
        for layer in layers:
            if skipped(name, layer):
                continue
            new_total, new, new_bars = time_pipeline(make, nested, layer)
            if (name, layer) in NQ_LOOP_TOO_SLOW:
                old_total, old, same, speed_up = None, {}, '', '       -'
            else:
                old_total, old, old_bars = time_pipeline(make, looping, layer)
                same = 'same' if old_bars == new_bars else 'DIFF'
                speed_up = f'{old_total / new_total:7.1f}x'
            print(f'{name:30} {cells:6} {levels:3} {layer:1}  {fmt(gudhi)}  |'
                  f' {stages(old_total, old)}  | {stages(new_total, new)}  |'
                  f' {speed_up} {same:>5}', flush = True)
        complex_.generate_matching(same_level = True)
        presentations.append(
            (name, complex_.nested_filtrated_presentations(), layers)
        )
    print()

    header = (f"{'dataset':30} {'L':>1}  {'nq loop':>8} {'persist.':>8}"
              f" {'speed-up':>8} {'bars':>5}  |  {'layers 1-3 in one sweep':>23}")
    print('Table 2: LCQ-module step only, on the same nested presentations (seconds)')
    print(header)
    print('-' * len(header))
    for name, (generators, relators), layers in presentations:
        for layer in layers:
            if skipped(name, layer) or (name, layer) in NQ_LOOP_TOO_SLOW:
                continue
            nq_time, new_time, same = time_nq_step(generators, relators, layer)
            one_sweep = ''
            if layers == (1, 2, 3) and layer == 3:
                one_sweep = f'{time_all_layers(generators, relators):23.3f}'
            print(f'{name:30} {layer:1}  {nq_time:8.3f} {new_time:8.3f}'
                  f" {nq_time / new_time:7.1f}x {'same' if same else 'DIFF':>5}"
                  f'  |  {one_sweep}', flush = True)


if __name__ == '__main__':
    main()
