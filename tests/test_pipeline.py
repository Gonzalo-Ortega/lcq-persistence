"""
Tests for the pipeline, complex -> barcodes, in pure Python, on the
examples of lcq_persistence.examples and the complexes of complexes.py:

  - the Morse matchings are acyclic, checked on the whole modified Hasse
    diagram (independently of the local check of morse_matching), only pair
    cells of the same level when asked to, and leave one critical vertex
    per connected component;
  - the nested presentations are nested, and nested_filtrated_presentations
    refuses a matching across levels;
  - layer 1 is H_1: the same barcode as GUDHI's persistent homology in
    dimension 1, for the filtrations from simplex trees, over Q, F_2 and
    F_3;
  - the barcodes of layers 1, 2 and 3 are the ones the looping pipeline of
    tests/gap/ (GAP's nq at every level) gives;
  - over F_2 and F_3 they are those of the rank invariant, and see the
    2-torsion of the layers over F_2 only;
  - the pipeline gives the same barcodes when it runs again on the same
    complex;
  - the Rips and molecular examples have the expected numbers of bars
    (the molecular ones only once their crystal
    structure is downloaded), and the plotting functions draw them;
  - the examples of the README give what it says.

Run with  python3 tests/test_pipeline.py [--quick]  (--quick leaves out the
largest complex), or with pytest.
"""

import os
import sys
import time
import traceback
import unittest
from collections import Counter

import complexes as tc
from test_persistent_nilpotent_quotients import SMALL_FILTRATIONS, small_barcodes

from lcq_persistence import C2CWComplex, examples
from lcq_persistence.algorithms.persistent_nilpotent_quotients import persistent_lcs
from lcq_persistence.filtrations import rips_simplex_tree

INF = float('inf')
QUICK = '--quick' in sys.argv


def pipeline_complexes():
    """
    name -> (function building a fresh C2CWComplex, its simplex tree or
    None, the largest layer to compute): the complexes of the tests, here
    and in tests/gap/.
    """
    def from_tree(tree):
        return lambda: C2CWComplex.from_simplex_tree(tree)

    def sublevel(points, n_levels = 6):
        return rips_simplex_tree(
            points, rips_type = 'sublevel', base_index = 0, max_edge_length = 56,
            n_levels = n_levels, max_value = 280, max_dimension = 3,
        )

    complexes = {
        'big torus': (tc.big_torus_complex, None, 3),
        'small squared torus': (tc.small_squared_torus_complex, None, 3),
        'small squared (not) RP2': (tc.small_squared_not_RP2_complex, None, 3),
        'simplicial RP2': (tc.simplicial_RP2_complex, None, 3),
        'wedge filtration': (examples.wedge, None, 3),
        'torus filtration': (examples.torus, None, 3),
        'unlinked (handmade)': (tc.unlinked_handmade_filtration_complex, None, 3),
        'unlinked': (examples.unlink_complement, None, 3),
        'linked': (examples.hopf_chain_complement, None, 3),
        'borromean': (examples.borromean_complement, None, 3),
    }
    torus = tc.torus_grid_point_cloud(n_u = 24, n_v = 7, R = 100, r = 40)
    for name, tree in (
        ('torus cloud', sublevel(torus)),
        ('sphere wedge cloud', sublevel(tc.sphere_wedge_bouquet_point_cloud())),
        ('torus cloud, 12 levels', sublevel(torus, 12)),
    ):
        complexes[name] = (from_tree(tree), tree, 3)
    if not QUICK:
        # Level 0 is free of rank 49: layer 2 has 1176 generators there,
        # and layer 3 (39200) is out of reach.
        grid = tc.torus_grid_point_cloud(n_u = 16, n_v = 7, R = 100, r = 50)
        tree = rips_simplex_tree(grid, max_edge_length = 80)
        complexes['torus grid Rips'] = (from_tree(tree), tree, 2)
    return complexes


# The barcodes of the complexes of pipeline_complexes, as {layer: [((birth,
# death), number of bars), ...]}. tests/gap/test_against_gap.py checks that
# the looping pipeline gives the same ones, but for layer 2 of the torus
# grid Rips filtration, which GAP's nq does not finish.
EXPECTED = {
    'big torus': {
        1: [((0, 2), 2), ((0, 3), 1), ((0, INF), 2), ((1, 2), 3)],
        2: [((0, 2), 7), ((0, 3), 3), ((1, 2), 18)],
        3: [((0, 2), 32), ((0, 3), 8), ((1, 2), 128)],
    },
    'small squared torus': {
        1: [((0, 1), 3), ((0, INF), 2)],
        2: [((0, 1), 10)],
        3: [((0, 1), 40)],
    },
    'small squared (not) RP2': {
        1: [((0, 1), 4), ((0, INF), 1)],
        2: [((0, 1), 10)],
        3: [((0, 1), 40)],
    },
    'simplicial RP2': {
        1: [((0, 1), 10)],
        2: [((0, 1), 45)],
        3: [((0, 1), 330)],
    },
    'wedge filtration': {
        1: [((0, INF), 1), ((1, INF), 1)],
        2: [((1, INF), 1)],
        3: [((1, INF), 2)],
    },
    'torus filtration': {
        1: [((0, INF), 1), ((1, INF), 1)],
        2: [((1, 2), 1)],
        3: [((1, 2), 2)],
    },
    'unlinked (handmade)': {
        1: [((0, 1), 1), ((0, 2), 1), ((0, INF), 1)],
        2: [((0, 1), 2), ((0, 2), 1)],
        3: [((0, 1), 6), ((0, 2), 2)],
    },
    'unlinked': {
        1: [((0, 1), 1), ((0, 2), 1), ((0, INF), 1)],
        2: [((0, 1), 2), ((0, 2), 1)],
        3: [((0, 1), 6), ((0, 2), 2)],
    },
    'linked': {
        1: [((0, 1), 1), ((0, 2), 1), ((0, INF), 1)],
        2: [((0, 1), 1)],
        3: [((0, 1), 2)],
    },
    'borromean': {
        1: [((0, 1), 1), ((0, 2), 1), ((0, INF), 1)],
        2: [((0, 1), 2), ((0, 2), 1)],
        3: [((0, 1), 4), ((0, 2), 2)],
    },
    'torus cloud': {
        1: [((1, INF), 1), ((4, INF), 1)],
        2: [((4, 5), 1)],
        3: [((4, 5), 2)],
    },
    'sphere wedge cloud': {
        1: [((1, INF), 1), ((4, INF), 1)],
        2: [((4, INF), 1)],
        3: [((4, INF), 2)],
    },
    'torus cloud, 12 levels': {
        1: [((3, INF), 1), ((8, INF), 1)],
        2: [((8, 11), 1)],
        3: [((8, 11), 2)],
    },
    'torus grid Rips': {
        1: [((0, 1), 32), ((0, 3), 15), ((0, INF), 2), ((1, 2), 32), ((2, 3), 16)],
        2: [((0, 1), 1040), ((0, 3), 136), ((1, 2), 1040), ((2, 3), 392)],
    },
}


# The number of bars and of infinite bars of each layer over F_2 of the
# complexes with 2-torsion; over Q and F_3 their barcodes are the ones of
# EXPECTED, as are those of the other complexes over F_2. The (not) RP2
# square has pi_1 = Z * Z/2, with layers Z + Z/2, Z/2 and (Z/2)^2, and the
# simplicial RP2 pi_1 = Z/2, with layers Z/2, 0 and 0.
F2_BARS = {
    'small squared (not) RP2': {1: (5, 2), 2: (10, 1), 3: (40, 2)},
    'simplicial RP2': {1: (10, 1), 2: (45, 0), 3: (330, 0)},
}


def bar_counts(barcode):
    """[((birth, death), number of bars), ...] of a barcode in GUDHI's
    format, as in EXPECTED."""
    return sorted(Counter(bar for _, bar in barcode).items())


def check_matching(X, same_level):
    # The pairs: symmetric, a cell with a face that appears once in its
    # boundary, and of a single level for the (1, 2) pairs if same_level.
    for cells in X.cells_lists:
        for cell in cells:
            other = cell.matched
            if other is None:
                continue
            assert other.matched is cell, cell.name
            face, coface = (cell, other) if cell.dim < other.dim else (other, cell)
            assert coface.dim == face.dim + 1, cell.name
            assert [f for f, _ in coface.boundary_cells].count(face) == 1, cell.name
            if same_level and coface.dim == 2:
                assert face.filtration_level == coface.filtration_level, cell.name

    # The modified Hasse diagram between 1- and 2-cells is acyclic (Kahn's
    # algorithm): edges from each 2-cell to its faces, but from a matched
    # 1-cell to its 2-cell.
    successors = {}
    for cell in X.cells_lists[2]:
        for face in dict.fromkeys(f for f, _ in cell.boundary_cells):
            if cell.matched is face:
                successors.setdefault(face, []).append(cell)
            else:
                successors.setdefault(cell, []).append(face)
    indegree = Counter(v for vs in successors.values() for v in vs)
    nodes = X.cells_lists[1] + X.cells_lists[2]
    stack = [v for v in nodes if indegree[v] == 0]
    sorted_nodes = 0
    while stack:
        v = stack.pop()
        sorted_nodes += 1
        for w in successors.get(v, ()):
            indegree[w] -= 1
            if indegree[w] == 0:
                stack.append(w)
    assert sorted_nodes == len(nodes), 'the modified Hasse diagram has a cycle'

    # One critical vertex per connected component (of the whole complex).
    component = {v: v for v in X.cells_lists[0]}

    def find(v):
        while component[v] is not v:
            v = component[v]
        return v
    for edge in X.cells_lists[1]:
        a, b = (find(v) for v, _ in edge.boundary_cells)
        component[a] = b
    n_components = sum(1 for v in X.cells_lists[0] if find(v) is v)
    assert sum(1 for v in X.cells_lists[0] if v.matched is None) == n_components


def test_matchings():
    for name, (make, _, _) in pipeline_complexes().items():
        for same_level in (True, False):
            X = make()
            X.generate_matching(same_level = same_level)
            try:
                check_matching(X, same_level)
            except AssertionError as error:
                raise AssertionError(f'{name}, same_level = {same_level}: {error}') \
                    from error


def test_nested_presentations():
    for name, (make, _, _) in pipeline_complexes().items():
        X = make()
        X.generate_matching(same_level = True)
        generators, relators = X.nested_filtrated_presentations()
        # every generator enters once, and every relator only uses
        # generators of its level or earlier
        seen = set()
        for gens, rels in zip(generators, relators):
            assert not seen.intersection(gens), name
            seen.update(gens)
            assert all(x in seen for r in rels for x, _ in r), name

    # nested_filtrated_presentations refuses the default matching when it
    # pairs cells of different levels (the big torus complex does)
    X = tc.big_torus_complex()
    X.generate_matching()
    try:
        X.nested_filtrated_presentations()
    except ValueError:
        pass
    else:
        raise AssertionError('a matching across levels was accepted')


def test_layer_1_is_h1():
    for name, (make, tree, _) in pipeline_complexes().items():
        if tree is None:
            continue
        for p in (0, 2, 3):
            # GUDHI has no Q: a large prime stands for it
            persistence = tree.persistence(homology_coeff_field = p or 46337)
            h1 = sorted((birth, death) for dim, (birth, death) in persistence
                        if dim == 1)
            lcq1 = sorted(bar for _, bar in make().lcs_barcodes(max_layer = 1,
                                                                 p = p)[1])
            assert lcq1 == h1, (name, p, lcq1, h1)


def test_field_barcodes():
    # Over F_2 and F_3, the barcodes of the pipeline (graded_barcode modulo
    # p) against the rank invariant of the same layers.
    for name, (make, _, max_layer) in pipeline_complexes().items():
        if name == 'torus grid Rips': # the rank invariant of 1040 bars: slow
            continue
        for p in (2, 3):
            X = make()
            barcodes = X.lcs_barcodes(max_layer = max_layer, p = p)
            result = persistent_lcs(*X.nested_filtrated_presentations(), max_layer)
            for layer, barcode in barcodes.items():
                ranks = sorted((b - 1, d - 1) for b, d in result.barcode(layer, p))
                assert sorted(bar for _, bar in barcode) == ranks, (name, p, layer)
                if p == 2 and name in F2_BARS:
                    counts = (len(barcode),
                              sum(1 for _, (_, d) in barcode if d == INF))
                    assert counts == F2_BARS[name][layer], (name, layer, counts)
                else:
                    assert bar_counts(barcode) == EXPECTED[name][layer], \
                        (name, p, layer)


def test_small_presentations():
    # The two-level filtrations of test_persistent_nilpotent_quotients as
    # CW complexes (from_presentation, the relators at level 1): the whole
    # pipeline gives their barcodes over Q, F_2 and F_3.
    for name, ((generators, relators), _, _) in SMALL_FILTRATIONS.items():
        index = {x: i for i, x in enumerate(generators[0])}
        words = [([(index[x], e) for x, e in word], 1) for word in relators[1]]
        for p in (0, 2, 3):
            X = C2CWComplex.from_presentation(len(index), words)
            X._update_max_filtration_level(1) # a level 1 also without relators
            bars = X.lcs_barcodes(max_layer = 3, p = p)
            expected = small_barcodes(name, p, degrees = False)
            for k in (1, 2, 3):
                assert sorted(bar for _, bar in bars[k]) == expected[k], (name, p, k)


def test_rerun():
    # The pipeline can run again on the same complex, even after another
    # matching: generate_matching starts from scratch. (It used to follow
    # the stale pairs of the first run, which can form a cycle: an endless
    # loop that filled the memory.)
    for name, (make, _, max_layer) in pipeline_complexes().items():
        if name == 'torus grid Rips':
            continue
        X = make()
        first = X.lcs_barcodes(max_layer = max_layer)
        X.lcs_barcodes(max_layer = max_layer, p = 2)
        X.generate_matching() # pairs across levels
        assert X.lcs_barcodes(max_layer = max_layer) == first, name
        assert first == make().lcs_barcodes(max_layer = max_layer), name


def test_barcodes():
    for name, (make, _, max_layer) in pipeline_complexes().items():
        barcodes = make().lcs_barcodes(max_layer = max_layer)
        assert sorted(barcodes) == list(range(1, max_layer + 1)), name
        for layer, barcode in barcodes.items():
            assert all(dim == layer for dim, _ in barcode), (name, layer)
            assert bar_counts(barcode) == EXPECTED[name][layer], (name, layer)


# The number of bars and of infinite bars of each layer of the examples that
# test_barcodes does not cover: the Rips filtrations and the molecular
# rings.
RIPS_BARS = {
    'torus_rips': {1: (17, 2), 2: (136, 0)},
    'wedge_rips': {1: (15, 2), 2: (94, 1)},
    'klein_bottle_rips': {1: (6, 1), 2: (15, 0), 3: (70, 0)},
    'rp2_wedge_rips': {1: (3, 1), 2: (3, 0), 3: (8, 0)},
}
# Over F_2 the layers of the Klein bottle and of S^1 v RP^2 have more
# infinite bars: their 2-torsion.
RIPS_F2_BARS = {
    'klein_bottle_rips': {1: (6, 2), 2: (15, 1), 3: (70, 1)},
    'rp2_wedge_rips': {1: (3, 2), 2: (3, 1), 3: (8, 2)},
}
MOLECULAR_BARS = {
    'borromean_molecule': {1: (21, 3), 2: (66, 3), 3: (294, 6)},
    'detached_rings': {1: (21, 3), 2: (66, 3), 3: (296, 8)},
    'catenane_molecule': {1: (42, 2), 2: (136, 0), 3: (610, 0)},
    'detached_catenane': {1: (42, 2), 2: (137, 1), 3: (652, 2)},
}
# The crystal structure of each molecular example, and its number of atoms
MOLECULAR_DATA = {
    'borromean_molecule': ('cod_1566755.cif', 396),
    'detached_rings': ('cod_1566755.cif', 396),
    'catenane_molecule': ('cod_1566753.cif', 232),
    'detached_catenane': ('cod_1566753.cif', 232),
}


def skip(reason):
    # pytest's skip under pytest; otherwise unittest.SkipTest, which main()
    # reports
    if 'pytest' in sys.modules:
        import pytest
        pytest.skip(reason)
    raise unittest.SkipTest(reason)


def check_examples(expected, p = 0):
    for name, layers in expected.items():
        X = getattr(examples, name)()
        assert len(X.scales) == X.filtration_levels + 1, name
        bars = X.lcs_barcodes(max_layer = max(layers), p = p)
        counts = {layer: (len(barcode), sum(1 for _, (_, d) in barcode if d == INF))
                  for layer, barcode in bars.items()}
        assert counts == layers, (name, counts)


def test_rips_examples():
    check_examples(RIPS_BARS)
    check_examples(RIPS_F2_BARS, p = 2)
    # X.points are the vertices, in the order of the 0-cells: every edge is
    # at most as long as the scale of its level.
    for name in RIPS_BARS:
        X = getattr(examples, name)()
        assert len(X.points) == len(X.cells_lists[0]), name
        for edge in X.cells_lists[1]:
            a, b = (X.points[v.count] for v, _ in edge.boundary_cells)
            length = sum((p - q) ** 2 for p, q in zip(a, b)) ** 0.5
            assert length <= X.scales[edge.filtration_level] + 1e-9, (name, edge.name)


def test_molecular_examples():
    names = [name for name, (data, _) in MOLECULAR_DATA.items()
             if os.path.exists(os.path.join(examples.DATA_DIR, data))]
    if not names:
        skip('the crystal structures of the molecular examples are not downloaded')
    check_examples({name: MOLECULAR_BARS[name] for name in names})
    for name in names:
        n_atoms = MOLECULAR_DATA[name][1]
        assert getattr(examples, name)().points.shape == (n_atoms, 3), name


def test_plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np

    from lcq_persistence import plotting

    fig = examples.wedge().plot_barcodes(max_layer = 3, title = 'wedge')
    assert [ax.get_title() for ax in fig.axes] == [
        r'$\mathrm{lcq}_{1}$', r'$\mathrm{lcq}_{2}$', r'$\mathrm{lcq}_{3}$']
    plt.close(fig)

    # plot_complex: needs the coordinates of the 0-cells
    fig = examples.torus_rips().plot_complex(scale = 48)
    assert fig.axes[0].get_title() == 'Scale 48'
    plt.close(fig)
    try:
        examples.torus().plot_complex()
    except ValueError:
        pass
    else:
        raise AssertionError('a complex without points was drawn')

    # draw_stick_model: one colour per molecule (here, two triangles of
    # atoms 1 angstrom apart, 10 angstrom from each other)
    triangle = np.array([[0, 0, 0], [1, 0, 0], [0.5, 0.8, 0]])
    _, ax = plt.subplots()
    plotting.draw_stick_model(ax, np.vstack([triangle, triangle + 10]), ['red', 'blue'])
    colors = {tuple(c) for c in ax.collections[0].get_colors()}
    assert len(ax.collections[0].get_segments()) == 6 and len(colors) == 2
    plt.close('all')


def test_readme_examples():
    import gudhi as gd

    st = gd.SimplexTree()
    for edge in ([0, 1], [1, 2], [0, 2], [1, 3], [0, 3]):
        st.insert(edge, filtration = 0)
    st.insert([0, 1, 2], filtration = 1)
    st.insert([0, 1, 3], filtration = 2)
    assert C2CWComplex.from_simplex_tree(st).lcs_barcodes(max_layer = 3) == {
        1: [(1, (0, 2)), (1, (0, 1))],
        2: [(2, (0, 1))],
        3: [(3, (0, 1)), (3, (0, 1))],
    }

    X = C2CWComplex(
        cells_0 = [0],
        attaching_maps_1 = [((0, 0), 0), ((0, 0), 0)],
        attaching_maps_2 = [(((0, 1), (1, 1), (0, -1), (1, -1)), 1)],
    )
    assert X.lcs_barcodes(max_layer = 3) == {
        1: [(1, (0, INF)), (1, (0, INF))],
        2: [(2, (0, 1))],
        3: [(3, (0, 1)), (3, (0, 1))],
    }

    from lcq_persistence.algorithms.persistent_nilpotent_quotients import (
        persistent_lcs,
    )
    commutator = [('x', -1), ('y', -1), ('x', 1), ('y', 1)]
    result = persistent_lcs([['x', 'y'], []], [[], [commutator]], 3)
    assert result.barcode(2) == result.barcode(2, 2) == [(1, 2)]


TESTS = [
    test_matchings,
    test_nested_presentations,
    test_layer_1_is_h1,
    test_barcodes,
    test_field_barcodes,
    test_small_presentations,
    test_rerun,
    test_rips_examples,
    test_molecular_examples,
    test_plots,
    test_readme_examples,
]


def main(tests):
    failed = []
    for test in tests:
        start = time.perf_counter()
        try:
            test()
        except unittest.SkipTest as reason:
            print(f'skip  {test.__name__}: {reason}')
        except Exception: # noqa: BLE001 (report every failing test, then go on)
            failed.append(test.__name__)
            print(f'FAIL  {test.__name__}:')
            traceback.print_exc(limit = 4)
        else:
            print(f'ok    {test.__name__} ({time.perf_counter() - start:.1f} s)')
        sys.stdout.flush()
    print()
    if failed:
        print(f'{len(failed)} of {len(tests)} tests FAILED: {", ".join(failed)}')
        sys.exit(1)
    print(f'All {len(tests)} tests passed (or skipped).')


if __name__ == '__main__':
    main(TESTS)
