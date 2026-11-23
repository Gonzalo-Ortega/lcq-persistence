"""
Point cloud examples: Rips filtrations of the point clouds of data_sets.py,
and complements of unions of balls around them, with their GUDHI
persistence, LCS barcodes and plots. The real data sets are downloaded on
first use (see data_sets.DATA_DIR).

    python -m lcq_persistence.examples.point_cloud_examples             # list
    python -m lcq_persistence.examples.point_cloud_examples NAME [NAME ...]
    python -m lcq_persistence.examples.point_cloud_examples --no-plot NAME

The cost of the LCS barcodes grows quickly with the first Betti number b_1
of the early levels: layer 2 has about b_1^2 / 2 generators, layer 3 about
b_1^3 / 3. Start filtrations later (min_edge_length) or ask for fewer
layers when b_1 is large.
"""

import argparse
import time

import gudhi as gd
import matplotlib.pyplot as plt
import numpy as np

from lcq_persistence import c2cw_complex as cw
from lcq_persistence import plotting as pl
from lcq_persistence.examples import data_sets as ds


def _simplex_tree_example():
    # A graph with two independent loops at level 0, filled in by a
    # triangle at level 1 and another at level 2 (pi1: F2 -> Z -> 1), as a
    # GUDHI simplex tree.
    st = gd.SimplexTree()
    st.insert([0, 1], filtration = 0)
    st.insert([1, 2], filtration = 0)
    st.insert([0, 2], filtration = 0)
    st.insert([1, 3], filtration = 0)
    st.insert([0, 3], filtration = 0)
    st.insert([0, 1, 2], filtration = 1)
    st.insert([0, 1, 3], filtration = 2)

    print('PH bars:', st.persistence())
    X = cw.C2CWComplex.from_simplex_tree(st)
    for layer, bars in X.lcs_barcodes(max_layer = 3).items():
        print(f'LCQ{layer} bars:', bars)

def _point_cloud_example(points, rips_type = 'traditional', max_edge_length = 80,
                         max_dimension = 2, n_levels = 5, max_layer = 2,
                         verbose = False, plotting = True, show_rips = None,
                         title = None, save_as = None, **rips_options):
    # GUDHI persistence and the LCS barcodes of layers 1, ..., max_layer
    # (gamma_1 / gamma_2, ..., gamma_max_layer / gamma_max_layer+1) of the
    # Rips filtration of points. Prints the time of each part. The plot
    # shows the Rips
    # complex, or just the points if show_rips = False or (show_rips =
    # None) the complex is too big for matplotlib: see
    # plotting.plot_filtration_summary. save_as (a file path) also saves
    # the figure, for runs without a window (MPLBACKEND=Agg).
    # The filtration is ds.rips_simplex_tree(points, rips_type,
    # max_edge_length, max_dimension, n_levels, **rips_options): rips_type
    # 'traditional' (Rips scale) or 'sublevel' (grown from a base point),
    # n_levels = None for as many levels as needed, and rips_options
    # min_edge_length (traditional) or base_index and max_value (sublevel).
    st = ds.rips_simplex_tree(
        points, rips_type = rips_type, max_edge_length = max_edge_length,
        max_dimension = max_dimension, n_levels = n_levels, **rips_options
    )
    n_levels_st = 1 + int(max(fil for _, fil in st.get_filtration()))
    if title is None:
        title = f'{rips_type.capitalize()} Rips filtration of a point cloud'

    start = time.perf_counter()
    BarCodes_st = st.persistence()
    time_gudhi = time.perf_counter() - start
    if verbose:
        print("PH bars:")
        print(BarCodes_st)

    start = time.perf_counter()
    CwFil = cw.C2CWComplex.from_simplex_tree(st)
    time_conversion = time.perf_counter() - start

    start = time.perf_counter()
    BarCodes_lcs = CwFil.lcs_barcodes(max_layer = max_layer, verbose = verbose)
    time_lcs = time.perf_counter() - start
    if verbose:
        for layer, bars in BarCodes_lcs.items():
            print(f"LCQ{layer} bars:")
            print(bars)

    print(f"\n{len(points)} points, {st.num_simplices()} simplices, "
          f"{n_levels_st} levels")
    print(f"GUDHI persistence:        {time_gudhi:8.3f} s")
    print(f"Simplex tree -> CW:       {time_conversion:8.3f} s")
    print(f"LCS barcodes (layers 1-{max_layer}):{time_lcs:8.3f} s")
    print(f"  Generate matching:      {CwFil.timings['matching']:8.3f} s")
    print(f"  Persistent pi1:         {CwFil.timings['pi1']:8.3f} s")
    print(f"  LCQ modules:            {CwFil.timings['lcq']:8.3f} s")
    print(f"  Graded barcode:         {CwFil.timings['snf']:8.3f} s")

    if plotting:
        pl.plot_filtration_summary(
            points, st, BarCodes_st, lcs_barcodes = BarCodes_lcs,
            show_rips = show_rips, title = title,
        )
        if save_as is not None:
            plt.gcf().savefig(save_as, dpi = 150, bbox_inches = 'tight')
            print(f"Figure saved to {save_as}")
        plt.show()

def _torus_vs_wedge_example(min_edge_length = 45, max_edge_length = 66, n_levels = None,
                            plotting = False, save_as = None, legend_loc = 'best'):
    # The torus T^2 and the wedge S^2 v S^1 v S^1 have the same homology
    # (Z, Z^2, Z) but different fundamental groups, Z^2 and F2: the same
    # LCQ1 (= H1) and different LCQ2 (0, and Z for the commutator of the
    # two loops). Here as random point clouds, 350 points on a torus and
    # 300 + 2 x 20 on the wedge (ds.sphere_wedge_point_cloud), with the
    # same exact traditional Rips filtration (one level per edge length,
    # 3880 and 2984 levels) from scale 45 to 66, 2-skeleton:
    #   torus LCQ1  17 bars, two infinite; the last finite one dies at
    #               56.74 (the cloud is then a punctured torus, pi1 = F2)
    #   torus LCQ2  136 bars (16 distinct), the last dies at 57.78 (the
    #               torus closes, pi1 = Z^2): no infinite bar
    #   wedge LCQ1  15 bars, two infinite; the last finite one dies at
    #               60.39 (the last hole of the sphere closes)
    #   wedge LCQ2  94 bars (14 distinct), one infinite (the commutator of
    #               the two circles)
    # The torus cloud stays a torus until its tube loop dies at 69.9. With
    # r = 40, random torus clouds of 100 to 300 points are a torus (b1 = 2,
    # b2 = 1) at one integer scale at most, and 350 or 400 points from 58
    # to 69. The random wedge is the wedge from scale 62 on with 300 sphere
    # points (from 68 on with 250, 70 with 200, not before 72 with 150 or
    # less). min_edge_length = 45 leaves out the first loops: from where
    # the clouds connect (30.5 and 34.5) the torus has 63 LCQ1 bars and up
    # to C(33, 2) = 528 LCQ2 ones at the start. About a second (63k and 44k
    # simplices).
    # save_as saves the comparison figure (point clouds with the computing
    # times, and the GUDHI, LCQ1 and LCQ2 barcodes against the scale: H0
    # black, H1 and LCQ1 grey, LCQ2 red for the torus and blue for the
    # wedge, repeated LCQ2 bars drawn once). legend_loc places the legends
    # of the barcodes (see plotting.draw_barcode). Returns the results, (name,
    # points, st, ph, lcq1, lcq2) for each filtration, and the scales of
    # their levels, to draw the barcodes otherwise.
    datasets = [
        ('Torus', ds.torus_point_cloud(n_points = 350, R = 100, r = 40, seed = 0)),
        ('Sphere wedge', ds.sphere_wedge_point_cloud(
            n_sphere_points = 300, n_circle_points = 20, R = 100, circle_radius = 50,
            noise = 8, seed = 0,
        )),
    ]
    colors = ['#F54927', '#62A0EA'] # red torus, blue wedge
    results, scales, notes = [], [], []
    for name, points in datasets:
        # Same scales for both: both clouds are connected before min_edge_length.
        start = time.perf_counter()
        st, st_scales = ds.rips_simplex_tree(
            points, rips_type = 'traditional', min_edge_length = min_edge_length,
            max_edge_length = max_edge_length, n_levels = n_levels, max_dimension = 2,
            return_scales = True,
        )
        time_rips = time.perf_counter() - start

        start = time.perf_counter()
        BarCodes_st = st.persistence()
        time_gudhi = time.perf_counter() - start

        start = time.perf_counter()
        CwFil = cw.C2CWComplex.from_simplex_tree(st)
        time_conversion = time.perf_counter() - start

        # Both layers in one sweep (the same bars as two nested_lcs_persistence
        # calls, in half the time).
        start = time.perf_counter()
        BarCodes_lcs = CwFil.lcs_barcodes(max_layer = 2)
        time_lcs = time.perf_counter() - start
        BarCodes_lcq1, BarCodes_lcq2 = BarCodes_lcs[1], BarCodes_lcs[2]

        print(f"\n{name}: {len(points)} points, {st.num_simplices()} simplices, "
              f"{len(st_scales)} levels")
        print(f"  PH bars:   {BarCodes_st}")
        print(f"  LCQ1 bars: {BarCodes_lcq1}")
        print(f"  LCQ2 bars: {BarCodes_lcq2}")
        for layer, bars in ((1, BarCodes_lcq1), (2, BarCodes_lcq2)):
            deaths = [death for _, (_, death) in bars if death != float('inf')]
            print(f"  LCQ{layer}: {len(bars)} bars ({len(set(bars))} distinct), "
                  f"{len(bars) - len(deaths)} infinite, the last finite one dies "
                  f"at scale {st_scales[max(deaths)]:.2f}")
        timings = CwFil.timings
        print(f"  Rips {time_rips:.2f} s, GUDHI {time_gudhi:.2f} s, "
              f"CW {time_conversion:.2f} s, LCS layers 1-2 {time_lcs:.2f} s "
              f"(matching {timings['matching']:.2f} s, pi1 {timings['pi1']:.2f} s, "
              f"LCQ {timings['lcq']:.2f} s, barcodes {timings['snf']:.2f} s)")

        results.append(
            (name, points, st, BarCodes_st, BarCodes_lcq1, BarCodes_lcq2)
        )
        scales.append(st_scales)
        notes.append(
            f"{st.num_simplices()} simplices, {len(st_scales)} levels\n"
            f"Rips {time_rips:.2f} s, GUDHI {time_gudhi:.2f} s, "
            f"CW complex {time_conversion:.2f} s\n"
            f"LCQ1 and LCQ2 {time_lcs:.1f} s: Morse matching "
            f"{timings['matching']:.1f} s, $\\pi_1$ {timings['pi1']:.2f} s, "
            f"LCQ {timings['lcq']:.2f} s, barcodes {timings['snf']:.2f} s"
        )

    if plotting or save_as is not None:
        # H0 black, H1 and LCQ1 grey, LCQ2 the color of the cloud.
        bar_colors = [{0: 'black', 1: '#999999', 2: color} for color in colors]
        pl.plot_comparison_summary(
            results, title = 'Torus vs sphere wedge, Rips filtrations: the same '
                             'infinite PH and LCQ1 bars, different LCQ2',
            show_rips = False, colors = colors, scales = scales, notes = notes,
            collapse_lcq2 = True, bar_colors = bar_colors, legend_loc = legend_loc,
        )
        if save_as is not None:
            plt.gcf().savefig(save_as, dpi = 150, bbox_inches = 'tight')
            print(f"Figure saved to {save_as}")
        if plotting:
            plt.show()
        else:
            plt.close()
    return results, scales

def _torus_vs_wedge_rips_example(n_landmarks = 200, min_edge_length = 40,
                                 max_edge_length = 86, n_levels = 10,
                                 plotting = False):
    # The same comparison as _torus_vs_wedge_example, but the way real
    # data is treated (as _grid_cell_torus_example): random points with
    # noise, subsampled by farthest point sampling, and the Rips scale
    # (traditional) filtration. Both clouds have two long H1 bars and one
    # long H2 bar (the torus: H1 dies at 88, H2 is born at 58; the wedge:
    # 89 and 52), so PH does not tell them apart. LCQ2 does:
    #   level      0   1   2   3   4   5 ... 9
    #   torus H1  40  12   2   2   2   2     2    H2 born at level 4
    #   torus LCQ2 780 66  1   1   0   0     0    the commutator dies with it
    #   wedge H1   9   3   2   2   2   2     2    H2 born at level 2
    #   wedge LCQ2 36  3   1   1   1   1     1    the commutator never dies
    datasets = [
        ('Torus', ds.torus_point_cloud(n_points = 1200, R = 100, r = 50)),
        ('Sphere wedge', ds.sphere_wedge_point_cloud(
            n_sphere_points = 1000, n_circle_points = 100, noise = 4,
        )),
    ]
    results = []
    for name, points in datasets:
        distances = np.linalg.norm(points[:, None] - points[None], axis = 2)
        landmarks = ds.maxmin_landmarks(distances, n_landmarks)
        st = ds.rips_simplex_tree(
            distance_matrix = distances[np.ix_(landmarks, landmarks)],
            min_edge_length = min_edge_length, max_edge_length = max_edge_length,
            n_levels = n_levels, max_dimension = 3,
        )
        ph = st.persistence()
        bars = cw.C2CWComplex.from_simplex_tree(st).lcs_barcodes(max_layer = 2)
        _print_level_table(
            f'{name}: {n_landmarks} landmarks, {st.num_simplices()} simplices',
            ph, bars, n_levels,
        )
        results.append((name, points[landmarks], _barcode_rows(ph, bars)))

    if plotting:
        pl.plot_barcode_comparison(
            results, n_levels,
            title = 'Torus vs sphere wedge, Rips filtration of landmarks',
        )
        plt.show()

def _grid_cell_torus_example(recording = 'r_day1', module = 1, n_landmarks = 200,
                             min_edge_length = 3.0, max_edge_length = 8.1,
                             n_levels = 12, plotting = False):
    # Real data: the population activity of a grid cell module (Gardner et
    # al., Nature 2022; see ds.grid_cell_point_cloud), which is known to
    # lie on a torus. Persistent homology shows the Betti numbers of a
    # torus (two long H1 bars, one H2 bar), but the wedge S^2 v S^1 v S^1
    # has the same ones. LCQ2 = gamma_2 / gamma_3 tells them apart: over
    # Q it is the cokernel of H_2 -> Lambda^2 H_1 (the dual of the cup
    # product), so it has C(b1, 2) bars when there is no H_2, and the
    # commutator of the two loops dies exactly when the torus closes.
    # Rips (scale) filtration of n_landmarks farthest point samples, in
    # the fuzzy metric of the paper, from min_edge_length to just before
    # the first long H1 bar dies (found with ripser). With the defaults:
    #   level   0   1   2   3 ... 11
    #   H1     13   4   3   2      2
    #   H2      0   0   0   1      1
    #   LCQ2   78   6   3   0      0     = C(H1, 2) - (cup products)
    # The same happens in 7 of the 9 open field recordings with 100
    # landmarks, and in 8 of 9 with 200.
    points, distances = ds.grid_cell_point_cloud(recording, module)
    landmarks = ds.maxmin_landmarks(distances, n_landmarks)
    st = ds.rips_simplex_tree(
        distance_matrix = distances[np.ix_(landmarks, landmarks)],
        min_edge_length = min_edge_length, max_edge_length = max_edge_length,
        n_levels = n_levels, max_dimension = 3,
    )
    ph = st.persistence()
    X = cw.C2CWComplex.from_simplex_tree(st)
    bars = X.lcs_barcodes(max_layer = 2)
    _print_level_table(
        f'Grid cells {recording}, module {module}: {n_landmarks} landmarks, '
        f'{st.num_simplices()} simplices',
        ph, bars, n_levels,
    )

    if plotting:
        pl.plot_filtration_summary(
            points[landmarks, :3], st, ph, lcs_barcodes = bars, show_rips = False,
            title = f'Grid cells, rat {recording[0].upper()}, module {module}: '
                    'Rips filtration of landmarks (first 3 principal components)',
        )
        plt.show()

def _link_complement_example(links = ('unlink_3', 'chain', 'borromean'),
                             n_ring_points = 72, max_radius = 60, min_radius = 6,
                             n_levels = 10, max_layer = 3, plotting = False):
    # Points on links of rings (ds.linked_rings_point_cloud: seen from
    # above they are the same circles, only the crossings change), and
    # the complement of the union of balls around them, as the balls
    # shrink from max_radius to min_radius
    # (ds.alpha_complement_filtration). At the last levels the balls are
    # disjoint tubes around the rings, so the complement is the link
    # complement, whose homology (H1 = Z^3, H2 = Z^2) is the same for
    # every link of three rings (Alexander duality). With the defaults
    # the three links have the same PH barcode, bar for bar (checked
    # below), hence the same LCQ1 (= H1). At the last level:
    #   link       LCQ1  LCQ2  LCQ3
    #   unlink_3    3     3     8     free group F3
    #   chain       3     1     2     linking numbers 1, 1, 0
    #   borromean   3     3     6     linking numbers 0: only LCQ3 sees it
    # With links = ('unlink_2', 'hopf'): LCQ2 = 1 and 0 (Z^2).
    names = {
        'unlink_2': 'Unlink (2 rings)', 'hopf': 'Hopf link',
        'unlink_3': 'Unlink (3 rings)', 'chain': 'Chain',
        'borromean': 'Borromean rings',
    }
    results = []
    for link in links:
        points = ds.linked_rings_point_cloud(link, n_ring_points = n_ring_points)
        ph, bars = _complement_barcodes(
            points, max_radius, min_radius, n_levels, max_layer
        )
        _print_level_table(names[link], ph, bars, n_levels)
        results.append((names[link], points, _barcode_rows(ph, bars)))
    print('Radii:', np.linspace(max_radius, min_radius, n_levels).round(2))
    print('Same PH barcodes:', all(r[2][0] == results[0][2][0] for r in results))

    if plotting:
        pl.plot_barcode_comparison(
            results, n_levels, title = 'Complements of links: same PH, different LCQ'
        )
        plt.show()

def _molecular_link_example(cod_id = 1566755, n_rings = 3, max_radius = 1.62,
                            min_radius = 1.47, n_levels = None, max_layer = 3,
                            plotting = False, save_as = None):
    # Real data: the atoms of interlocked molecules in a crystal structure
    # (ds.molecular_rings_point_cloud), and the complement of the union of
    # balls around them as the radius goes from max_radius to min_radius
    # (A). Around 1.5 A the balls are disjoint solid tori around the
    # macrocycles. Compared with the same rings pulled apart (an unlink),
    # and for three rings also with two of them: for radii below half
    # the distance between the rings (3.1-3.5 A here) the union of the
    # balls is the same up to moving its pieces, so the PH of the
    # complement is the same (Alexander duality), bar for bar.
    #   COD 1566755 (Borromean rings, Chem. Sci. 2022), at every level where
    #   the balls form three tubes:
    #     Borromean rings    LCQ 3, 3, 6
    #     two of the rings   LCQ 2, 1, 2  (unlinked: Borromean rings are
    #                                      Brunnian)
    #     pulled apart       LCQ 3, 3, 8
    #   COD 1566753 ([2]catenane, same paper), max_radius = 1.475,
    #   min_radius = 1.455, n_levels = 3:
    #     catenane           LCQ 2, 0, 0  (Hopf link)
    #     pulled apart       LCQ 2, 1, 2
    # With the exact filtration (n_levels = None, one level per alpha
    # value: 98, 64 and 97 levels for COD 1566755) these are the infinite
    # bars; the finite ones are small loops of the molecules that open
    # and close (LCQ1 has 21, 14 and 21 bars, LCQ3 296, 110 and 294). A
    # few seconds.
    # save_as saves the comparison figure (the atoms of each point cloud
    # with the computing times, and a row per cloud with its PH, LCQ1,
    # ..., LCQ_max_layer barcodes against the radius; LCQ1 grey, LCQ2 grey
    # but for the two rings, in green, LCQ3 blue, green and red as the
    # clouds).
    datasets = [
        ('Pulled apart', ds.molecular_rings_point_cloud(cod_id, n_rings, spread = 40)),
    ]
    if n_rings == 3:
        datasets.append(('Two of the rings', ds.molecular_rings_point_cloud(
            cod_id, 3, rings = (0, 1)
        )))
    datasets.append(('Interlocked', ds.molecular_rings_point_cloud(cod_id, n_rings)))
    # Unlink blue, two rings green, link red.
    palette = {'Pulled apart': '#62A0EA', 'Two of the rings': '#2EC27E',
               'Interlocked': '#ED333B'}

    results, scales, notes = [], [], []
    for name, points in datasets:
        start = time.perf_counter()
        ph = ds.alpha_complement_persistence(points, max_radius, min_radius, n_levels)
        time_gudhi = time.perf_counter() - start

        start = time.perf_counter()
        cells, radii = ds.alpha_complement_filtration(
            points, max_radius, min_radius, n_levels, return_scales = True
        )
        time_complement = time.perf_counter() - start

        start = time.perf_counter()
        CwFil = cw.C2CWComplex(*cells)
        time_conversion = time.perf_counter() - start

        start = time.perf_counter()
        bars = CwFil.lcs_barcodes(max_layer = max_layer)
        time_lcs = time.perf_counter() - start

        timings = CwFil.timings
        print(f"\nCOD {cod_id}, {name}: {len(points)} atoms, "
              f"{sum(map(len, cells))} cells, {len(radii)} levels")
        for layer, barcode in sorted(bars.items()):
            infinite = sum(1 for _, (_, death) in barcode if death == float('inf'))
            print(f"  LCQ{layer}: {len(barcode)} bars ({len(set(barcode))} distinct), "
                  f"{infinite} infinite")
        print(f"  GUDHI {time_gudhi:.2f} s, complement {time_complement:.2f} s, "
              f"CW {time_conversion:.2f} s, LCS layers 1-{max_layer} {time_lcs:.2f} s "
              f"(matching {timings['matching']:.2f} s, pi1 {timings['pi1']:.2f} s, "
              f"LCQ {timings['lcq']:.2f} s, barcodes {timings['snf']:.2f} s)")

        results.append((name, points, _barcode_rows(ph, bars)))
        scales.append(radii)
        notes.append(
            f"{sum(map(len, cells))} cells, {len(radii)} levels\n"
            f"PH (GUDHI) {time_gudhi:.2f} s, complement {time_complement:.2f} s, "
            f"CW complex {time_conversion:.2f} s\n"
            f"LCQ {time_lcs:.2f} s: Morse matching {timings['matching']:.2f} s,\n"
            f"$\\pi_1$ {timings['pi1']:.2f} s, LCQ {timings['lcq']:.2f} s, "
            f"barcodes {timings['snf']:.2f} s"
        )

    # The PH of the interlocked and pulled apart rings, against the radius
    # (their levels are not the same: each cloud has its own alpha values).
    in_radii = [
        sorted((dim, round(radii[int(birth)], 6),
                death if death == float('inf') else round(radii[int(death)], 6))
               for dim, (birth, death) in rows[0][1])
        for (_, _, rows), radii in zip(results, scales)
    ]
    print('\nSame PH barcodes (interlocked, pulled apart):',
          in_radii[0] == in_radii[-1])

    if plotting or save_as is not None:
        grey = '#999999'
        colors = [palette[name] for name, _ in datasets]
        bar_colors = [
            {'PH': {0: 'black', 1: grey, 2: '#555555'}, 'LCQ1': {1: grey},
             'LCQ2': {2: palette[name] if name == 'Two of the rings' else grey},
             'LCQ3': {3: palette[name]}}
            for name, _ in datasets
        ]
        # \AA is LaTeX only; mathtext writes the symbol itself.
        r_label = r'$r$ (\AA)' if plt.rcParams['text.usetex'] else '$r$ (Å)'
        pl.plot_barcode_grid(
            results, title = f'Molecular rings of COD {cod_id}: complement of the '
                             'union of balls of radius $r$ around the atoms',
            colors = colors, notes = notes, scales = scales, bar_colors = bar_colors,
            collapse = ('LCQ2', 'LCQ3'), scale_label = r_label,
            scale_range = (max_radius, min_radius),
        )
        if save_as is not None:
            plt.gcf().savefig(save_as, dpi = 150, bbox_inches = 'tight')
            print(f"Figure saved to {save_as}")
        if plotting:
            plt.show()
        else:
            plt.close()

def _protein_catenane_example(max_radius = 40, min_radius = 8, n_levels = 9,
                              plotting = False):
    # Real data, coarse-grained: the two interlocked rings of 12 subunits
    # of peroxiredoxin III (PDB 1ZYE, ds.protein_catenane_point_cloud),
    # and the complement of the union of balls around them, against the
    # same rings pulled apart. Below a radius of about 15 A the balls
    # form two disjoint tubes, and PH is the same for both (two H1 bars,
    # one H2 bar), but LCQ2 = 0 for the catenane (Z^2, a Hopf link) and 1
    # for the pulled apart rings (F2). Above 15 A the balls of the two
    # rings merge, so there the PH differs too (geometry, not linking).
    datasets = [
        ('Catenane', ds.protein_catenane_point_cloud()),
        ('Pulled apart', ds.protein_catenane_point_cloud(spread = 250)),
    ]
    results = []
    for name, points in datasets:
        ph, bars = _complement_barcodes(points, max_radius, min_radius, n_levels, 2)
        _print_level_table(f'PDB 1ZYE, {name}', ph, bars, n_levels)
        results.append((name, points, _barcode_rows(ph, bars)))
    print('Radii:', np.linspace(max_radius, min_radius, n_levels).round(2))

    if plotting:
        pl.plot_barcode_comparison(
            results, n_levels, title = 'Peroxiredoxin III catenane (PDB 1ZYE), '
                                       'subunit centroids',
        )
        plt.show()

def _complement_barcodes(points, max_radius, min_radius, n_levels, max_layer):
    # PH (GUDHI, by Alexander duality) and LCS barcodes of layers 1, ...,
    # max_layer of the complement of the union of balls around points.
    ph = ds.alpha_complement_persistence(points, max_radius, min_radius, n_levels)
    X = cw.C2CWComplex(
        *ds.alpha_complement_filtration(points, max_radius, min_radius, n_levels)
    )
    return ph, X.lcs_barcodes(max_layer = max_layer)

def _barcode_rows(ph, lcs_barcodes):
    # [(label, barcode)] for pl.plot_barcode_comparison.
    return [('PH', ph)] + [
        (f'LCQ{layer}', barcode) for layer, barcode in sorted(lcs_barcodes.items())
    ]

def _print_level_table(name, ph, lcs_barcodes, n_levels):
    # Number of bars alive at each level: of PH in each dimension, and of
    # each LCS layer (the rank of the layer at that level).
    alive = lambda bars: [
        sum(1 for _, (birth, death) in bars if birth <= level < death)
        for level in range(n_levels)
    ]
    print(f'\n{name}')
    print('  level ' + ''.join(f'{level:6d}' for level in range(n_levels)))
    for dimension in range(3):
        counts = alive([bar for bar in ph if bar[0] == dimension])
        print(f'  H{dimension}    ' + ''.join(f'{count:6d}' for count in counts))
    for layer, bars in sorted(lcs_barcodes.items()):
        print(f'  LCQ{layer}  ' + ''.join(f'{count:6d}' for count in alive(bars)))

# name: (description, function of plotting = True or False)
EXAMPLES = {
    'simplex_tree': (
        'a small simplex tree, converted to a CW complex',
        lambda plotting: _simplex_tree_example(),
    ),
    # Seed 1 is one of the few random clouds whose last level is a torus;
    # starting at min_edge_length = 65 keeps b_1 <= 9 at every level, so
    # layer 3 takes a few seconds.
    'torus': (
        'Rips filtration of a random torus, LCS layers 1-3',
        lambda plotting: _point_cloud_example(
            ds.torus_point_cloud(n_points = 500, R = 100, r = 50, seed = 1),
            rips_type = 'traditional', max_edge_length = 80, min_edge_length = 65,
            max_dimension = 2, n_levels = 5, max_layer = 3, plotting = plotting,
        ),
    ),
    'sphere_wedge': (
        'sublevel Rips filtration of a sphere with circles attached, layer 1',
        lambda plotting: _point_cloud_example(
            ds.sphere_wedge_bouquet_point_cloud(
                n_sphere_points = 200, n_small_circle_points = 7,
                n_big_circle_points = 18, R = 140, r_small = 40, r_big = 100,
            ),
            rips_type = 'sublevel', max_edge_length = 60, max_dimension = 2,
            n_levels = 10, max_layer = 1, plotting = plotting,
        ),
    ),
    'torus_vs_wedge': (
        'torus vs sphere wedge: same PH, different LCQ2',
        lambda plotting: _torus_vs_wedge_example(plotting = plotting),
    ),
    'torus_vs_wedge_landmarks': (
        'the same, Rips filtrations of landmarks of noisy clouds',
        lambda plotting: _torus_vs_wedge_rips_example(plotting = plotting),
    ),
    'grid_cells': (
        'grid cell population activity (real data, downloaded), LCQ2',
        lambda plotting: _grid_cell_torus_example(plotting = plotting),
    ),
    'link_complements': (
        'complements of links of three rings, LCQ2 and LCQ3',
        lambda plotting: _link_complement_example(plotting = plotting),
    ),
    'molecular_borromean': (
        'molecular Borromean rings (real data, downloaded), LCQ3',
        lambda plotting: _molecular_link_example(plotting = plotting),
    ),
    'molecular_catenane': (
        'molecular [2]catenane (real data, downloaded), LCQ2',
        lambda plotting: _molecular_link_example(
            cod_id = 1566753, n_rings = 2, max_radius = 1.475, min_radius = 1.455,
            n_levels = 3, plotting = plotting,
        ),
    ),
    'protein_catenane': (
        'peroxiredoxin III catenane (real data, downloaded), LCQ2',
        lambda plotting: _protein_catenane_example(plotting = plotting),
    ),
}

def main():
    parser = argparse.ArgumentParser(
        description = 'Point cloud examples of LCS barcodes.',
        epilog = 'Examples: ' + ', '.join(EXAMPLES),
    )
    parser.add_argument('names', nargs = '*', metavar = 'NAME',
                        help = 'the examples to run (none: list them)')
    parser.add_argument('--no-plot', action = 'store_true',
                        help = 'print the barcodes only, without figures')
    args = parser.parse_args()
    unknown = [name for name in args.names if name not in EXAMPLES]
    if unknown:
        parser.error(f'unknown example(s) {", ".join(unknown)}')
    if not args.names:
        print('Examples (run them with their names as arguments):')
        for name, (description, _) in EXAMPLES.items():
            print(f'  {name:26} {description}')
        return
    for name in args.names:
        description, run = EXAMPLES[name]
        print(f'\n{name}: {description}')
        run(not args.no_plot)

if __name__ == "__main__":
    main()
