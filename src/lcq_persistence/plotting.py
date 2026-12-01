"""
Matplotlib plots of point clouds, their filtrations, barcodes and
persistence diagrams (GUDHI persistence and the LCS barcodes of
lcs_pipelines, same format).
"""
import shutil
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patheffects
from matplotlib.collections import LineCollection
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from matplotlib.widgets import Slider
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

# Render all plot text with LaTeX when it is installed (matplotlib needs
# latex, dvipng and ghostscript for it), with matplotlib's mathtext
# otherwise. Set here, before any figure exists: matplotlib fixes usetex
# per text object at creation, and GUDHI only switches it on inside its own
# plot calls, so otherwise only the text created after the first GUDHI plot
# would be LaTeX.
if all(shutil.which(tool) for tool in ('latex', 'dvipng', 'gs')):
    plt.rc('text', usetex = True)
plt.rc('font', family = 'serif')

# Largest Rips complex (in edges plus triangles) that plot_filtration_summary
# draws by default: matplotlib gets too slow beyond it.
MAX_RIPS_SIMPLICES = 20000


def _level_ticks(n_levels, max_ticks = 10):
    # Ticks and labels for levels 0, ..., n_levels - 1 plus infinity (at
    # n_levels): every level, or every step-th one when there are more
    # than max_ticks (as with rips_simplex_tree(n_levels = None)), leaving
    # out the ones that would run into the infinity label.
    step = -(-n_levels // max_ticks)
    ticks = [t for t in range(0, n_levels, step) if n_levels - t > step / 2]
    return [*ticks, n_levels], [*map(str, ticks), r'$\infty$']

def _level_limits(n_levels):
    # Axis limits for levels 0, ..., n_levels (infinity), with a margin
    # that grows with the number of levels.
    margin = max(0.3, 0.03 * n_levels)
    return -margin, n_levels + margin

def draw_barcode(ax, persistence, title, n_levels, legend_title = 'Dimension',
                 legend = True, collapse = False, scales = None, colors = None,
                 scale_label = r'$\varepsilon$', scale_range = None, rows = None,
                 legend_loc = 'best'):
    # Barcode of persistence (a list of (dimension, (birth, death)) with
    # integer levels) on the fixed x-range of levels 0, ..., n_levels - 1
    # plus an infinity tick: finite bars end at their death level, infinite
    # ones run up to the infinity tick. GUDHI's plot_persistence_barcode
    # fits its x-range to the bars instead, so side by side barcodes are
    # not comparable (a bar [4, 5) and a bar [4, inf) look the same). Same
    # colors as GUDHI (Set1 by dimension / lcq level, 60% opaque), or the
    # opaque colors of colors ({dimension: color}); empty barcodes get a
    # "no bars" note. legend = False leaves out the color legend. collapse
    # = True draws repeated bars once, labelled with their number (for
    # barcodes with hundreds of bars, as the higher LCS layers), and
    # collapse = 'finite' only the finite ones, drawing every infinite bar.
    # scales
    # (the scale of each level, as returned by
    # filtrations.rips_simplex_tree(return_scales = True)) puts the x-axis
    # in scale instead of levels, with the infinity tick past the last
    # scale, and scale_label under it. Decreasing scales (the radius of
    # filtrations.alpha_complement_filtration) give a decreasing axis.
    # scale_range = (first, last) sets the ends of the axis instead of the
    # first and last scale, so the barcodes of several filtrations line up.
    # rows leaves room for that many bars (at least the ones drawn), with
    # the bars centred vertically: barcodes drawn with the same rows on axes
    # of the same height have bars of the same width. legend_loc places the
    # legend (as matplotlib's loc).
    if colors is None:
        colors, alpha = plt.cm.Set1.colors, 0.6
    else:
        alpha = 1
    if scales is None:
        x = lambda level: level
        low, high = _level_limits(n_levels)
        x_inf, shift = n_levels, 0.1 # shift: of the bar counts, from the bar start
    else:
        x = lambda level: scales[int(level)] # GUDHI's levels are floats
        first, last = scale_range or (scales[0], scales[-1])
        x_inf = last + 0.1 * (last - first)
        margin = 0.03 * (x_inf - first)
        low, high = first - margin, x_inf + margin
        shift = 0.01 * (high - low)
    counts = Counter(persistence)
    if collapse == 'finite':
        once = lambda bar: bar[1][1] != float('inf')
    else:
        once = lambda bar: bool(collapse)
    bars = sorted([bar for bar in persistence if not once(bar)]
                  + [bar for bar in counts if once(bar)],
                  key = lambda bar: (bar[0], bar[1][0], -bar[1][1]))
    for row, (dim, (birth, death)) in enumerate(bars):
        end = x_inf if death == float('inf') else x(death)
        ax.barh(len(bars) - 1 - row, end - x(birth), left = x(birth), height = 0.8,
                color = colors[dim], alpha = alpha)
        if once((dim, (birth, death))) and counts[dim, (birth, death)] > 1:
            # Black with a white halo: readable on the bar and past its end.
            ax.text(x(birth) + shift, len(bars) - 1 - row,
                    str(counts[dim, (birth, death)]), va = 'center', fontsize = 8,
                    path_effects = [patheffects.withStroke(linewidth = 2,
                                                           foreground = 'white')])

    ax.set_xlim(low, high)
    if scales is None:
        ax.set_xticks(*_level_ticks(n_levels))
    else:
        lowest, highest = sorted((first, last))
        ticks = [t for t in MaxNLocator(6).tick_values(lowest, highest)
                 if lowest <= t <= highest]
        ax.set_xticks([*ticks, x_inf], [*(f'{t:g}' for t in ticks), r'$\infty$'])
        ax.set_xlabel(scale_label)
    ax.set_yticks([])
    if bars:
        # The bars are at 0, ..., len(bars) - 1; room for max(rows,
        # len(bars)) of them around their middle (without rows: -0.6 to
        # len(bars) - 0.4, as before).
        middle, half = (len(bars) - 1) / 2, (max(rows or 0, len(bars)) + 0.2) / 2
        ax.set_ylim(middle - half, middle + half)
    if bars and legend:
        dims = sorted({dim for dim, _ in bars})
        handles = [Patch(color = colors[dim], alpha = alpha, label = str(dim))
                   for dim in dims]
        ax.legend(handles = handles, title = legend_title, loc = legend_loc)
    if not bars:
        ax.text(0.5, 0.5, 'no bars', ha = 'center', va = 'center',
                transform = ax.transAxes)
    ax.set_title(title)

def draw_diagram(ax, persistence, title, n_levels, legend_title = 'Dimension'):
    # Persistence diagram of persistence (same input as draw_barcode) on the
    # same fixed axes as draw_barcode: levels 0, ..., n_levels - 1 plus an
    # infinity line, where the infinite bars go. Repeated points are
    # labelled with their multiplicity, and points of different dimensions
    # at the same place are shifted apart horizontally. Same colors as
    # draw_barcode; the legend goes in the empty corner under the diagonal.
    colors = plt.cm.Set1.colors
    low, high = _level_limits(n_levels)
    ax.fill_between([low, high], [low, high], low, color = '#D9D9D9', zorder = 0)
    ax.plot([low, high], [low, high], color = 'black', linewidth = 0.8)
    ax.axhline(n_levels, color = 'black', linestyle = '--', linewidth = 0.8)

    points = Counter(
        (dim, birth, n_levels if death == float('inf') else death)
        for dim, (birth, death) in persistence
    )
    dims = sorted({dim for dim, _, _ in points})
    for (dim, birth, death), count in points.items():
        x = birth + 0.15 * (dims.index(dim) - (len(dims) - 1) / 2)
        ax.scatter(x, death, s = 30, color = colors[dim], alpha = 0.8, zorder = 2)
        if count > 1:
            ax.annotate(f'{count}', (x, death), xytext = (3, -10),
                        textcoords = 'offset points', fontsize = 8)

    ticks, labels = _level_ticks(n_levels)
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_xticks(ticks, labels)
    ax.set_yticks(ticks, labels)
    ax.set_xlabel('Birth')
    ax.set_ylabel('Death')
    if points:
        handles = [Patch(color = colors[dim], alpha = 0.8, label = str(dim))
                   for dim in dims]
        ax.legend(handles = handles, title = legend_title, loc = 'lower right')
    else:
        ax.text(0.5, 0.5, 'no bars', ha = 'center', va = 'center',
                transform = ax.transAxes)
    ax.set_title(title)

def draw_point_cloud(ax, points, title = 'Point cloud', color = '#F54927'):
    # 3D scatter of an (n, 3) point cloud, with equal scale on the three
    # axes so the torus is not squashed.
    ax.scatter(points[:, 0], points[:, 1], points[:, 2], s = 8, color = color)
    ax.set_box_aspect(np.ptp(points, axis = 0))
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.set_zlabel('z')
    ax.set_title(title)

def draw_complex(ax, X, scale = None, level = None, color = '#ED333B', title = None):
    # The 2-skeleton of the C2CWComplex X at a level, on the 3D axis ax: its
    # vertices, edges and (faint) 2-cells, from the coordinates of its
    # 0-cells, X.points (as the Rips examples and from_simplex_tree(st,
    # points) keep them). The level is level, or the last one whose scale
    # (X.scales) is at most scale, or the last level. Points in more than
    # three dimensions are drawn by their first three coordinates.
    if X.points is None or len(X.points) != len(X.cells_lists[0]):
        raise ValueError('X.points must hold the coordinates of the 0-cells: build '
                         'X with from_simplex_tree(st, points)')
    points = np.asarray(X.points)[:, :3]
    if level is None:
        level = (X.filtration_levels if scale is None
                 else int(np.searchsorted(X.scales, scale, side = 'right')) - 1)
    edges = [points[[v.count for v, _ in edge.boundary_cells]]
             for edge in X.cells_lists[1] if edge.filtration_level <= level]
    # Each 2-cell as the polygon of its boundary word: the first vertex of
    # each edge, in the direction of its sign.
    polygons = [points[[edge.boundary_cells[0 if sign == 1 else 1][0].count
                        for edge, sign in cell.boundary_cells]]
                for cell in X.cells_lists[2] if cell.filtration_level <= level]
    ax.add_collection3d(Poly3DCollection(polygons, facecolor = color, alpha = 0.06,
                                         edgecolor = 'none'))
    ax.add_collection3d(Line3DCollection(edges, colors = color, linewidths = 0.3,
                                         alpha = 0.5))
    ax.scatter(*points.T, color = color, s = 5, depthshade = False)
    ax.set_box_aspect(np.ptp(points, axis = 0), zoom = 1.25)
    ax.set_axis_off()
    if title is None:
        title = f'Level {level}' if scale is None else f'Scale {scale}'
    ax.set_title(title)

def draw_stick_model(ax, points, colors, bond = 2.15, angle = 1.5):
    # A molecule as a stick model, on the 2D axis ax: a bond between atoms
    # closer than bond (angstrom), each
    # connected molecule (a ring of the molecular examples) in its colour
    # of colors, turned angle radians about the x axis, the far bonds drawn
    # first.
    points = np.asarray(points)
    pairs = cKDTree(points).query_pairs(bond, output_type = 'ndarray')
    bonds = coo_matrix((np.ones(len(pairs)), pairs.T), shape = (len(points),) * 2)
    _, molecule = connected_components(bonds, directed = False)
    p = points - points.mean(axis = 0)
    c, s = np.cos(angle), np.sin(angle)
    screen = np.column_stack([p[:, 0], -(p[:, 1] * c - p[:, 2] * s)])
    depth = p[:, 1] * s + p[:, 2] * c
    pairs = pairs[np.argsort(-depth[pairs].sum(axis = 1))]
    ax.add_collection(LineCollection(
        screen[pairs], linewidths = 1.6,
        colors = [colors[molecule[a] % len(colors)] for a, _ in pairs],
    ))
    ax.autoscale()
    ax.set_aspect('equal')
    ax.axis('off')

def draw_rips_complex(fig, ax, points, st, name = 'Rips complex', color = '#F54927'):
    # Point cloud (in color) plus the edges and triangles of the
    # (integer-level) filtration st (from filtrations). A slider under ax
    # picks the level: simplices added at that level are drawn in blue,
    # the ones from earlier levels in faded gray. Returns the slider,
    # which the caller must keep a reference to or it stops responding.
    edges, triangles = {}, {}
    for simplex, fil in st.get_filtration():
        if len(simplex) == 2:
            edges.setdefault(int(fil), []).append(points[simplex])
        elif len(simplex) == 3:
            triangles.setdefault(int(fil), []).append(points[simplex])
    max_level = max(list(edges) + list(triangles), default = 0)

    draw_point_cloud(ax, points, color = color)
    drawn = []

    def draw(level):
        for collection in drawn:
            collection.remove()
        drawn.clear()

        old_edges = [e for l in range(level) for e in edges.get(l, [])]
        old_triangles = [t for l in range(level) for t in triangles.get(l, [])]
        new_edges = edges.get(level, [])
        new_triangles = triangles.get(level, [])
        old, new = '#9A9A9A', '#1F6FB4'
        drawn.extend([
            Poly3DCollection(old_triangles, facecolor = old, alpha = 0.08),
            Line3DCollection(old_edges, colors = old, linewidths = 0.4, alpha = 0.4),
            Poly3DCollection(new_triangles, facecolor = new, alpha = 0.15),
            Line3DCollection(new_edges, colors = new, linewidths = 0.8),
        ])
        for collection in drawn:
            # The scatter already fixed the limits (autolim also fails on
            # empty collections).
            ax.add_collection3d(collection, autolim = False)

        ax.set_title(
            f'{name}, level {level}: '
            f'+{len(new_edges)} edges, +{len(new_triangles)} triangles'
        )
        fig.canvas.draw_idle()

    pos = ax.get_position()
    slider_ax = fig.add_axes(
        [pos.x0 + 0.15 * pos.width, pos.y0 - 0.02, 0.7 * pos.width, 0.02]
    )
    slider = Slider(slider_ax, 'Level', 0, max_level, valinit = 0, valstep = 1)
    slider.on_changed(lambda value: draw(int(value)))
    draw(0)
    return slider

def plot_filtration_summary(points, st, persistence, lcs_barcodes = None,
                             show_rips = None, title = None):
    # One window: on the left half, one 3D plot, the Rips complex (the
    # point cloud with its edges and triangles, and a level slider) or,
    # with show_rips = False, just the point cloud. By default (show_rips
    # = None) the Rips complex is drawn unless it has more than
    # MAX_RIPS_SIMPLICES edges and triangles, which matplotlib cannot
    # handle. On the right half, one row per barcode, with the
    # barcode on the left and its persistence diagram on the right. The
    # first row is the GUDHI persistence, then one row per LCS layer of
    # lcs_barcodes ({layer: barcode}, as lcs_pipelines.lcs_barcodes). All
    # rows share the x-range of the filtration levels, so they compare.
    lcs_barcodes = lcs_barcodes or {}
    n_rows = 1 + len(lcs_barcodes)
    n_levels = 1 + int(max(fil for _, fil in st.get_filtration()))

    fig = plt.figure(figsize = (18, max(9.5, 2.6 * n_rows)))
    outer = fig.add_gridspec(1, 2, wspace = 0.12, left = 0.03, right = 0.97)
    right = outer[1].subgridspec(n_rows, 2, hspace = 0.7, wspace = 0.3)

    n_drawn = sum(1 for simplex, _ in st.get_simplices() if len(simplex) in (2, 3))
    if show_rips is None:
        show_rips = n_drawn <= MAX_RIPS_SIMPLICES
    ax_3d = fig.add_subplot(outer[0], projection = '3d')
    if show_rips:
        # Keep a reference, or the slider stops responding.
        fig._level_slider = draw_rips_complex(fig, ax_3d, points, st)
    else:
        draw_point_cloud(
            ax_3d, points,
            title = f'Point cloud (Rips complex not drawn: {n_drawn} edges '
                    'and triangles)',
        )
    # Zoom in: 3D axes leave wide margins around the box.
    ax_3d.set_box_aspect(np.ptp(points, axis = 0), zoom = 1.05)

    rows = [('Homology (GUDHI)', persistence, 'Dimension')] + [
        (rf'LCS $\gamma_{{{layer}}} / \gamma_{{{layer + 1}}}$', barcode, 'Layer')
        for layer, barcode in sorted(lcs_barcodes.items())
    ]
    for row, (name, barcode, legend_title) in enumerate(rows):
        # The colors are in the diagram's legend, which does not cover
        # anything there.
        draw_barcode(fig.add_subplot(right[row, 0]), barcode, f'{name} barcode',
                     n_levels, legend = False)
        draw_diagram(fig.add_subplot(right[row, 1]), barcode, f'{name} diagram',
                     n_levels, legend_title = legend_title)

    if title is not None:
        fig.suptitle(title)

    # Non-blocking: the window stays open while the script keeps running.
    # The pause gives the GUI time to draw it; the next blocking
    # plt.show() keeps it open (and interactive) until closed.
    plt.show(block = False)
    plt.pause(0.1)

def plot_comparison_summary(results, title = None, show_rips = None, colors = None,
                            scales = None, notes = None, collapse_lcq2 = False,
                            bar_colors = None, legend_loc = 'best'):
    # One window comparing several filtrations. results is a list of
    # (name, points, st, ph, lcq1, lcq2): the top row has the Rips
    # filtration of each (with its own level slider), then one row per
    # filtration with its GUDHI (PH), lcq_1 and lcq_2 barcodes. As in
    # plot_filtration_summary, show_rips = False draws just the point
    # clouds, and by default (None) a Rips complex is drawn unless it has
    # more than MAX_RIPS_SIMPLICES edges and triangles. colors gives the
    # color of each point cloud (default: all red), scales the scale of
    # each level of each filtration, for barcodes against the scale (see
    # draw_barcode) instead of the levels, and notes a text (such as the
    # computing times) to write under each point cloud. collapse_lcq2 =
    # True draws repeated lcq_2 bars once, with their number (lcq_2 has about
    # C(b1, 2) bars for b1 loops), and bar_colors gives the bar colors of
    # each filtration, {dimension: color} (see draw_barcode; the lcq bars
    # have the dimension of their layer). Returns the barcode axes, (PH,
    # lcq_1, lcq_2) for each filtration, to save them one by one (save_axes).
    # legend_loc places the legends of the barcodes (see draw_barcode).
    n = len(results)
    scales = scales or [None] * n
    bar_colors = bar_colors or [None] * n
    colors = colors or ['#F54927'] * n
    fig = plt.figure(figsize = (16, 4 + 3 * n))
    grid = fig.add_gridspec(
        n + 1, 6, height_ratios = [1.4] + [1] * n, hspace = 0.45, wspace = 0.6
    )

    # Common x-range for all barcodes: the levels of the longest filtration.
    n_levels = 1 + max(
        int(max(fil for _, fil in st.get_filtration())) for _, _, st, *_ in results
    )

    sliders = []
    width = 6 // n
    for i, (name, points, st, _, _, _) in enumerate(results):
        ax = fig.add_subplot(grid[0, i * width:(i + 1) * width], projection = '3d')
        n_drawn = sum(1 for simplex, _ in st.get_simplices() if len(simplex) in (2, 3))
        if show_rips or (show_rips is None and n_drawn <= MAX_RIPS_SIMPLICES):
            sliders.append(
                draw_rips_complex(fig, ax, points, st, name = name, color = colors[i])
            )
        else:
            draw_point_cloud(ax, points, title = f'{name} ({len(points)} points)',
                             color = colors[i])
        if notes is not None:
            ax.text2D(0.5, -0.08, notes[i], transform = ax.transAxes, ha = 'center',
                      va = 'top', fontsize = 'small')
    fig._level_sliders = sliders # Keep references, or the sliders stop responding.

    barcode_axes = []
    for row, (name, _, _, ph, lcq1, lcq2) in enumerate(results, start = 1):
        axes = [fig.add_subplot(grid[row, 2 * k:2 * k + 2]) for k in range(3)]
        options = {'scales': scales[row - 1], 'colors': bar_colors[row - 1],
                   'legend_loc': legend_loc}
        draw_barcode(axes[0], ph, f'{name}: PH (GUDHI)', n_levels, **options)
        draw_barcode(axes[1], lcq1, rf'{name}: $\mathrm{{lcq}}_1$', n_levels,
                     legend_title = 'lcq level', **options)
        draw_barcode(axes[2], lcq2, rf'{name}: $\mathrm{{lcq}}_2$', n_levels,
                     legend_title = 'lcq level', collapse = collapse_lcq2, **options)
        barcode_axes.append(axes)

    if title is not None:
        fig.suptitle(title)

    # Non-blocking, as plot_filtration_summary.
    plt.show(block = False)
    plt.pause(0.1)
    return barcode_axes

def plot_barcode_comparison(results, n_levels, title = None):
    # One window comparing the barcodes of several filtrations of any
    # kind (plot_comparison_summary needs Rips filtrations to draw).
    # results is a list of (name, points, barcodes), barcodes a list of
    # (label, barcode) pairs such as
    # [('PH', ph), (r'$\mathrm{lcq}_1$', lcq1), ...]: the top row shows
    # each point cloud (its first three coordinates), then one row per
    # filtration has its barcodes side by side, all on
    # the levels 0, ..., n_levels - 1, with repeated bars drawn once and
    # labelled with their number, and one color key for the figure.
    n = len(results)
    n_columns = max(len(barcodes) for _, _, barcodes in results)
    fig = plt.figure(figsize = (max(4 * n_columns, 4 * n), 3.5 + 2.2 * n))
    outer = fig.add_gridspec(2, 1, height_ratios = [1.4, n], hspace = 0.25)
    top = outer[0].subgridspec(1, n)
    bottom = outer[1].subgridspec(n, n_columns, hspace = 0.8, wspace = 0.25)

    for i, (name, points, barcodes) in enumerate(results):
        points = np.asarray(points)[:, :3]
        draw_point_cloud(fig.add_subplot(top[0, i], projection = '3d'), points,
                         title = name)
        for column, (label, barcode) in enumerate(barcodes):
            # Equal bars are drawn once, with their number.
            draw_barcode(fig.add_subplot(bottom[i, column]), barcode,
                         f'{name}: {label}', n_levels, legend = False,
                         collapse = True)

    # One color key for all the barcodes, instead of a legend over the
    # bars of each one: the color is the dimension, or the LCS layer.
    colors = plt.cm.Set1.colors
    top = max(
        (k for _, _, barcodes in results for _, barcode in barcodes
         for k, _ in barcode),
        default = 2,
    )
    labels = ([r'$H_0$', r'$H_1$, $\mathrm{lcq}_1$', r'$H_2$, $\mathrm{lcq}_2$']
              + [rf'$\mathrm{{lcq}}_{{{k}}}$' for k in range(3, top + 1)])
    fig.legend(
        handles = [Patch(color = colors[k], alpha = 0.6, label = label)
                   for k, label in enumerate(labels)],
        loc = 'upper right',
    )
    if title is not None:
        fig.suptitle(title)

    # Non-blocking, as plot_filtration_summary.
    plt.show(block = False)
    plt.pause(0.1)

def plot_barcode_grid(results, title = None, colors = None, notes = None,
                      scales = None, bar_colors = None, collapse = (),
                      scale_label = r'$\varepsilon$', scale_range = None):
    # One window comparing the barcodes of several filtrations of any kind,
    # laid out as plot_barcode_comparison: results is a list of (name,
    # points, barcodes), barcodes a list of (label, barcode) pairs, such as
    # [('PH', ph), (r'$\mathrm{lcq}_1$', lcq1), ...]; on top, one column
    # per filtration: its point cloud (its first three coordinates, in
    # colors[i]) with the text notes[i] under it, and below, one row per
    # filtration with its
    # barcodes side by side. scales[i] (the scale of each level of
    # filtration i) puts the barcodes against the scale, labelled
    # scale_label, between the ends scale_range (see draw_barcode);
    # bar_colors[i][label] gives the colors of the bars of a barcode
    # ({dimension: color}), and the barcodes with a label in collapse have
    # their repeated finite bars drawn once, with their number (and every
    # infinite bar). Only the PH
    # barcodes get a color legend. Returns the barcode axes, a list per
    # filtration with one per label, to save them one by one (save_axes).
    n = len(results)
    n_columns = max(len(barcodes) for _, _, barcodes in results)
    colors = colors or ['#F54927'] * n
    scales = scales or [None] * n
    bar_colors = bar_colors or [{}] * n
    # Common x-range in levels (without scales): the longest filtration.
    n_levels = 1 + max(
        (int(value) for _, _, barcodes in results for _, barcode in barcodes
         for _, bar in barcode for value in bar if value != float('inf')),
        default = 0,
    )

    # The point clouds and their notes (a row of their own, clear of the
    # tick labels of the 3D axes), then the barcodes. Margins in inches:
    # the default ones, fractions of the figure, leave inches of blank
    # under the title.
    width, height = 16, 4.5 + 2.8 * n
    fig = plt.figure(figsize = (width, height))
    outer = fig.add_gridspec(2, 1, height_ratios = [4.5, 2.8 * n], hspace = 0.05,
                             top = 1 - 0.9 / height, bottom = 0.6 / height,
                             left = 0.4 / width, right = 1 - 0.4 / width)
    top = outer[0].subgridspec(2, n, height_ratios = [3.5, 1], wspace = 0.1)
    bottom = outer[1].subgridspec(n, n_columns, hspace = 0.5, wspace = 0.3)
    axes = []
    for i, (name, points, barcodes) in enumerate(results):
        points = np.asarray(points)[:, :3]
        draw_point_cloud(fig.add_subplot(top[0, i], projection = '3d'), points,
                         title = f'{name} ({len(points)} points)', color = colors[i])
        if notes is not None:
            note_ax = fig.add_subplot(top[1, i])
            note_ax.axis('off')
            note_ax.text(0.5, 0.5, notes[i], ha = 'center', va = 'center',
                         fontsize = 'small')
        axes.append([fig.add_subplot(bottom[i, column])
                     for column in range(len(barcodes))])
        for ax, (label, barcode) in zip(axes[i], barcodes):
            draw_barcode(ax, barcode, f'{name}: {label}', n_levels,
                         legend = label == 'PH',
                         collapse = 'finite' if label in collapse else False,
                         scales = scales[i], scale_label = scale_label,
                         scale_range = scale_range,
                         colors = bar_colors[i].get(label))

    if title is not None:
        fig.suptitle(title, y = 1 - 0.3 / height)

    # Non-blocking, as plot_filtration_summary.
    plt.show(block = False)
    plt.pause(0.1)
    return axes

def save_axes(ax, path, dpi = 200):
    # Saves the part of the figure of ax that it covers, with its title,
    # tick labels and legend, to path: one panel of a figure (as the
    # barcodes of plot_comparison_summary) drawn exactly as in the figure.
    fig = ax.figure
    fig.canvas.draw() # place everything first (legends with loc = 'best')
    box = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(
        fig.dpi_scale_trans.inverted()
    )
    fig.savefig(path, dpi = dpi, bbox_inches = box.expanded(1.02, 1.04))
