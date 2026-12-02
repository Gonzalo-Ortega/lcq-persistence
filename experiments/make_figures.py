"""
The figures of the experiments, computed with the code of this repository.
From the repository root:

    python experiments/make_figures.py

writes, in experiments/figures (the file names of the paper):

    bars-EXAMPLE-lcqK.png   the lcq_K barcode of each example: the hand-made
                            torus and wedge, the link complements (unlink,
                            chain, borromean), the Rips filtrations
                            (rips-torus, rips-wedge) and the molecular rings
                            (rings-interlocked, rings-apart,
                            catenane-interlocked, catenane-apart)
    bars-free-model-{torus,wedge}-lcqK.png
                            lcq_1, lcq_2 and lcq_3 of the Rips filtrations
                            from scale 54 (the runs X3 and Y3), the layers
                            2 and 3 over their free model (light grey)
    rips-torus.png, rips-wedge.png
                            the Rips complexes of the two point clouds at
                            scale 54, in perspective, on a transparent
                            background
    torus-filtration.pdf, wedge-filtration.pdf (and .png)
                            the hand-made CW filtrations of the torus and
                            of the wedge: the drawings of their three
                            levels, with LaTeX arrows between them (needs
                            pdflatex and pdftoppm)
    unlink-complement.pdf, hopf-chain-complement.pdf,
    borromean-complement.pdf (and .png)
                            the link filtrations, in the same way, as on
                            the poster
    molecule-*.pdf          stick models of the molecular rings, cropped to
                            the drawing
    torsion-barcodes.pdf    the torsion experiment: lcq_1, lcq_2 and lcq_3
                            over F_2 of the torus, the Klein bottle and
                            S^1 v RP^2 (and a .png)

Every barcode is drawn by plotting.draw_barcode, in LaTeX when it is
installed, with its layer as the title (lcq_K) and no legend. The layers
that the compared examples share are grey, and the ones that tell them
apart are in the colour of the example. The complexes of the Rips
filtrations of the torus and of the wedge are drawn in the perspective of
the interactive slides.

The same folder holds the figures that are drawn, not computed: each level
of the hand-made filtrations (torus-level0.pdf, ..., wedge-level2.pdf, from
the drawings of the slides), and the links at each level of their
filtrations, which lose a component at each level (unlink-level0.pdf, ...,
chain-level2.pdf, ..., borromean-level2.pdf).
"""

import math
import os
import shutil
import subprocess
import sys
import tempfile

import matplotlib
import numpy as np

matplotlib.use('Agg')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
# run_experiments puts src/ on the path, before lcq_persistence is imported
import matplotlib.pyplot as plt
import run_experiments as rx
from PIL import Image, ImageDraw

from lcq_persistence import examples, plotting

FIGURES = os.path.join(rx.ROOT, 'experiments', 'figures')
GREY, RED, BLUE, GREEN = '#999999', '#ED333B', '#62A0EA', '#2EC27E'

# file name: (example, largest layer, colour, the layers drawn in colour,
# collapse repeated bars: the finite ones are drawn once with their number,
# for the filtrations with hundreds of bars)
BARCODES = {
    'torus': (examples.torus, 2, RED, {2}, False),
    'wedge': (examples.wedge, 2, BLUE, {2}, False),
    'unlink': (examples.unlink_complement, 3, BLUE, {3}, False),
    'chain': (examples.hopf_chain_complement, 3, GREEN, {2, 3}, False),
    'borromean': (examples.borromean_complement, 3, RED, {3}, False),
    'rings-interlocked': (examples.borromean_molecule, 3, RED, {3}, True),
    'rings-apart': (examples.detached_rings, 3, BLUE, {3}, True),
    'catenane-interlocked': (examples.catenane_molecule, 3, RED, {2, 3}, True),
    'catenane-apart': (examples.detached_catenane, 3, BLUE, {2, 3}, True),
}
SIZES = {False: (3.4, 2.6), True: (4.4, 3.0)} # by collapse: small or large
ROWS = {False: 8, True: None} # room for 8 bars: the same width in all panels
MOLECULES = {
    'interlocked': (examples.borromean_molecule, ['#960f19', '#e1323c', '#f59696']),
    'detached': (examples.detached_rings, ['#144696', '#3c82dc', '#96bef0']),
    'catenane': (examples.catenane_molecule, ['#960f19', '#f59696']),
    'catenane-detached': (examples.detached_catenane, ['#144696', '#96bef0']),
}

# The Rips filtrations of the torus and of the wedge: name: (example,
# colour). Each barcode on its own panel of RIPS_PANEL inches, its text at
# RIPS_TEXT pt (panel_style).
RIPS = {'rips-torus': (examples.torus_rips, RED),
        'rips-wedge': (examples.wedge_rips, BLUE)}
RIPS_PANEL = (4.6, 2.33)
RIPS_TEXT = 16
RIPS_SCALE = 54 # of the drawings of the complexes: the first scale of X3, Y3

# The filtrations drawn level by level: figure: (the stem of the drawings of
# its levels, stem-level0.pdf, stem-level1.pdf and stem-level2.pdf, and
# their scale against the 10 pt arrows). The links (level 0: the three
# rings, ..., level 2: one ring) as on the poster: scale 0.78 against 28 pt
# text, here 10 pt. The hand-made CW filtrations at 0.7, where their labels
# are about as large as the arrows.
LINK_SCALE = 0.78 * 10 / 28
CW_SCALE = 0.7
DRAWN_FILTRATIONS = {
    'torus-filtration': ('torus', CW_SCALE),
    'wedge-filtration': ('wedge', CW_SCALE),
    'unlink-complement': ('unlink', LINK_SCALE),
    'hopf-chain-complement': ('chain', LINK_SCALE),
    'borromean-complement': ('borromean', LINK_SCALE),
}
DRAWN_DPI = 800 # of the .png versions

# The torsion experiment: name in RIPS of run_experiments, row label, colour
TORSION = [('torus', 'torus', RED), ('klein', 'Klein bottle', GREEN),
           ('rp2w', r'$S^1 \vee \mathbb{R}P^2$', BLUE)]


def save(fig, name):
    path = os.path.join(FIGURES, name)
    fig.savefig(path, dpi = 200, bbox_inches = 'tight')
    plt.close(fig)
    print('saved', path, flush = True)


def barcodes():
    usetex = plt.rcParams['text.usetex']
    for name, (make, max_layer, colour, coloured, collapse) in BARCODES.items():
        X = make()
        bars = X.lcs_barcodes(max_layer = max_layer)
        options = {'legend': False, 'collapse': 'finite' if collapse else False,
                   'scales': X.scales, 'rows': ROWS[collapse]}
        if X.scale_label is not None: # a radius, in angstrom
            options['scale_label'] = r'$r$ (\AA)' if usetex else '$r$ (Å)'
        for k in range(1, max_layer + 1):
            fig, ax = plt.subplots(figsize = SIZES[collapse])
            plotting.draw_barcode(
                ax, bars[k], rf'$\mathrm{{lcq}}_{{{k}}}$', X.filtration_levels + 1,
                colors = {k: colour if k in coloured else GREY}, **options)
            save(fig, f'bars-{name}-lcq{k}.png')


def panel_style():
    # matplotlib settings of the Rips panels: the fonts of the other
    # barcodes (LaTeX, when it is installed), at RIPS_TEXT pt.
    return {'font.size': RIPS_TEXT}


def rips_barcodes():
    # Against the scale, lcq_1 in grey (the same as H_1 for both), lcq_2 in
    # the colour of the example, with its repeated bars drawn once.
    for name, (make, colour) in RIPS.items():
        X = make()
        bars = X.lcs_barcodes(max_layer = 2)
        for k in (1, 2):
            with plt.rc_context(panel_style()):
                fig, ax = plt.subplots(figsize = RIPS_PANEL)
                plotting.draw_barcode(
                    ax, bars[k], rf'$\mathrm{{lcq}}_{{{k}}}$', X.filtration_levels + 1,
                    legend = False, collapse = k == 2, scales = X.scales,
                    colors = {1: GREY, 2: colour})
                path = os.path.join(FIGURES, f'bars-{name}-lcq{k}.png')
                plotting.save_axes(ax, path)
                plt.close(fig)
            print('saved', path, flush = True)


# The free model of the Rips filtrations from scale 54 (the runs X3 and Y3
# of run_experiments), drawn as rips_barcodes(): each layer k >= 2 over its
# free model (light grey); for the torus, a dashed line where its last lcq_2
# bar ends (the class of the torus is born in H_2 there).
FREE_MODEL_LIGHT = '#dddddd'


def basic_commutators(n, k):
    # The basic commutators of weight k in the letters 0 < ... < n - 1
    # (M. Hall), each as the tuple of letters that it involves.
    by_weight = {1: [((i,), None, None) for i in range(n)]}
    order = list(by_weight[1])
    for w in range(2, k + 1):
        by_weight[w] = []
        for wl in range(w - 1, 0, -1):
            for c in by_weight[wl]:
                for d in by_weight[w - wl]:
                    if order.index(c) <= order.index(d):
                        continue # [c, d] needs c > d
                    if c[2] is not None and order.index(c[2]) > order.index(d):
                        continue # c = [x, y] needs y <= d
                    by_weight[w].append((c[0] + d[0], c, d))
        order += by_weight[w]
    return [letters for letters, _, _ in by_weight[k]]


def free_model_bars(bars1, k):
    # Free_k of an lcq_1 barcode [(1, (birth, death)), ...]: one bar per basic
    # commutator of weight k in its bars, the intersection of their bars.
    letters = [bar for _, bar in bars1]
    out = []
    for word in basic_commutators(len(letters), k):
        birth = max(letters[i][0] for i in word)
        death = min(letters[i][1] for i in word)
        if birth < death:
            out.append((k, (birth, death)))
    return out


def free_model():
    # The two point clouds from scale 54: X3 (torus, red) and Y3 (wedge, blue)
    for run, tag, colour in (('X3', 'torus', RED), ('Y3', 'wedge', BLUE)):
        make, arguments, _ = rx.RIPS[run]
        X = make(**arguments)
        bars = X.lcs_barcodes(max_layer = 3)
        n = X.filtration_levels + 1
        finite = [d for _, (b, d) in bars[2] if d != float('inf')]
        for k in (1, 2, 3):
            with plt.rc_context(panel_style()):
                fig, ax = plt.subplots(figsize = RIPS_PANEL)
                if k > 1:
                    plotting.draw_barcode(
                        ax, free_model_bars(bars[1], k), '', n, legend = False,
                        collapse = True, scales = X.scales,
                        colors = {k: FREE_MODEL_LIGHT})
                plotting.draw_barcode(
                    ax, bars[k], rf'$\mathrm{{lcq}}_{{{k}}}$', n, legend = False,
                    collapse = True, scales = X.scales,
                    colors = {1: GREY, 2: colour, 3: colour})
                if k > 1 and run == 'X3': # where the class of the torus is born in H_2
                    ax.axvline(X.scales[int(max(finite))], color = 'black', lw = 1,
                               ls = (0, (4, 3)))
                path = os.path.join(FIGURES, f'bars-free-model-{tag}-lcq{k}.png')
                plotting.save_axes(ax, path)
                plt.close(fig)
            print('saved', path, flush = True)


def rips_complexes():
    for name, (make, colour) in RIPS.items():
        rgb = tuple(int(colour[i:i + 2], 16) for i in (1, 3, 5))
        render_complex(make(), RIPS_SCALE, rgb, os.path.join(FIGURES, f'{name}.png'),
                       ax = 0.5)


# The perspective drawing of the interactive slides of the package (their
# points-render.js and rips-filtration.js), rendered SS times larger and
# then shrunk, for antialiasing.
SS = 3


def _project(points, zoom, ax, ay, W, H, f):
    # Rotation about x by ax, then about y by ay, then perspective, on a
    # W x H canvas (the constants are in canvas pixels), scaled by f.
    # Returns screen x, y, depth z and the perspective scale.
    x, y, z = (zoom * points).T
    y1 = y * math.cos(ax) - z * math.sin(ax)
    z1 = y * math.sin(ax) + z * math.cos(ax)
    x2 = x * math.cos(ay) + z1 * math.sin(ay)
    z2 = -x * math.sin(ay) + z1 * math.cos(ay)
    s = 700 / (700 + z2 + 300)
    return f * (x2 * s + W / 2), f * (y1 * s + H / 2), z2, s


def _band_layer(size, polygons_by_band, opacities, rgb):
    # Each band is the union of its polygons, filled with its opacity; the
    # bands are combined keeping the most opaque (MAX blending).
    alpha = np.zeros((size[1], size[0]), dtype = np.float32)
    for polygons, opacity in zip(polygons_by_band, opacities):
        mask = Image.new('L', size, 0)
        draw = ImageDraw.Draw(mask)
        for polygon in polygons:
            draw.polygon(polygon, fill = 255)
        alpha = np.maximum(alpha, np.asarray(mask, dtype = np.float32) / 255 * opacity)
    layer = np.zeros((size[1], size[0], 4), dtype = np.uint8)
    layer[..., :3] = rgb
    layer[..., 3] = np.round(alpha * 255).astype(np.uint8)
    return Image.fromarray(layer)


def _line_layer(size, segments, rgba, width):
    layer = Image.new('RGBA', size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(layer)
    for segment in segments:
        draw.line(segment, fill = rgba, width = width)
    return layer


def _point_layer(size, xs, ys, zs, radii, rgba):
    # far points first
    layer = Image.new('RGBA', size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(layer)
    for i in np.argsort(zs):
        r = radii[i]
        draw.ellipse([xs[i] - r, ys[i] - r, xs[i] + r, ys[i] + r], fill = rgba)
    return layer


def render_complex(X, scale, rgb, path, ax = 0.0, ay = 0.0, W = 420, H = 300, f = 4):
    """
    The complex X (with X.points and X.scales, as the Rips examples) at the
    last level whose scale is at most scale, in perspective: its triangles
    faint (the farther the fainter), its edges and its points, in the colour
    rgb, on a transparent background cropped to the drawing, to path.
    """
    size = (W * f * SS, H * f * SS)
    points = np.asarray(X.points, dtype = float)
    radius = np.max(np.linalg.norm(points, axis = 1))
    zoom = 0.46 * min(W, H) / (0.7 * radius)
    xs, ys, zs, perspective = _project(points, zoom, ax, ay, W, H, f * SS)
    level = int(np.searchsorted(X.scales, scale + 1e-9, side = 'right')) - 1

    vertex = lambda cell: cell.count
    edges = [[vertex(v) for v, _ in edge.boundary_cells]
             for edge in X.cells_lists[1] if edge.filtration_level <= level]
    triangles = np.array([
        sorted({vertex(v) for edge, _ in cell.boundary_cells
                for v, _ in edge.boundary_cells})
        for cell in X.cells_lists[2] if cell.filtration_level <= level
    ])
    depth = (zs[triangles].mean(axis = 1) / (zoom * radius) + 1) / 2 # 0: nearest
    opacities = [0.24, 0.18, 0.12, 0.06]
    band = np.minimum(len(opacities) - 1, (depth * len(opacities)).astype(int))
    by_band = [[[(xs[v], ys[v]) for v in t] for t in triangles[band == b]]
               for b in range(len(opacities))]
    segments = [[(xs[a], ys[a]), (xs[b], ys[b])] for a, b in edges]

    image = Image.new('RGBA', size, (0, 0, 0, 0))
    for layer in (
        _band_layer(size, by_band, opacities, rgb),
        _line_layer(size, segments, (*rgb, 150), round(0.35 * f * SS)),
        _point_layer(size, xs, ys, zs, 1.4 * f * SS * perspective, (*rgb, 255)),
    ):
        image = Image.alpha_composite(image, layer)
    image = image.resize((size[0] // SS, size[1] // SS), Image.LANCZOS)
    image.crop(image.getbbox()).save(path)
    print('saved', path, flush = True)


def drawn_filtrations():
    """
    The filtrations drawn level by level (the hand-made CW filtrations and
    the links): the drawings of the three levels side by side, with LaTeX
    arrows between them (\\, $\\to$ \\, as on the poster), in a standalone
    LaTeX document, as PDF and PNG. Skipped without pdflatex and pdftoppm.
    """
    if not (shutil.which('pdflatex') and shutil.which('pdftoppm')):
        print('no pdflatex or pdftoppm: the drawn filtrations are left as they are')
        return
    for name, (stem, scale) in DRAWN_FILTRATIONS.items():
        vimg = (r'\newcommand{\vimg}[1]{$\vcenter{\hbox{'
                rf'\includegraphics[scale={scale:.4f}]{{#1}}}}}}$}}')
        drawings = [f'{stem}-level{t}.pdf' for t in range(3)]
        body = r'\,$\to$\,'.join(rf'\vimg{{{drawing}}}' for drawing in drawings)
        lines = [r'\documentclass[border=1pt]{standalone}', r'\usepackage{graphicx}',
                 vimg, r'\begin{document}', body, r'\end{document}']
        tex = '\n'.join(lines) + '\n'
        with tempfile.TemporaryDirectory() as folder:
            for drawing in drawings:
                shutil.copy(os.path.join(FIGURES, drawing), folder)
            with open(os.path.join(folder, f'{name}.tex'), 'w') as file:
                file.write(tex)
            subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error',
                            f'{name}.tex'], cwd = folder, check = True,
                           capture_output = True)
            shutil.copy(os.path.join(folder, f'{name}.pdf'), FIGURES)
        path = os.path.join(FIGURES, name)
        subprocess.run(['pdftoppm', '-png', '-r', str(DRAWN_DPI), '-singlefile',
                        f'{path}.pdf', path], check = True)
        print('saved', f'{path}.pdf', 'and .png', flush = True)


def molecules():
    # The stick models without their blank margins, so that they can sit next
    # to their barcodes: then cropped to the drawing with pdfcrop (TeX Live),
    # if present.
    for name, (make, colours) in MOLECULES.items():
        X = make()
        width = 4 if np.ptp(X.points[:, 0]) < 40 else 10 # the rings apart are wide
        fig, ax = plt.subplots(figsize = (width, 4))
        plotting.draw_stick_model(ax, X.points, colours)
        ax.set_axis_off()
        ax.margins(0)
        path = os.path.join(FIGURES, f'molecule-{name}.pdf')
        fig.savefig(path, bbox_inches = 'tight', pad_inches = 0)
        plt.close(fig)
        if shutil.which('pdfcrop'): # the margins inside the axes, too
            subprocess.run(['pdfcrop', path, path], check = True,
                           stdout = subprocess.DEVNULL)
        print('saved', path, flush = True)


def torsion():
    # Rows: the spaces; columns: lcq_1, lcq_2, lcq_3 over F_2, from the
    # first to the last scale of the runs, with their repeated bars drawn
    # once and room for the same number of bars in every panel.
    bars = {}
    for name, _, _ in TORSION:
        make, arguments, _ = rx.RIPS[name]
        X = make(**arguments)
        bars[name] = (X, X.lcs_barcodes(max_layer = 3, p = 2))
    first = min(X.scales[0] for X, _ in bars.values())
    last = max(X.scales[-1] for X, _ in bars.values())
    rows = max(len(set(barcode)) for _, layers in bars.values()
               for barcode in layers.values())
    # \mathbb needs amssymb when the text is LaTeX
    with plt.rc_context({'text.latex.preamble': r'\usepackage{amssymb}'}):
        fig, axes = plt.subplots(3, 3, figsize = (10, 6.4))
        for i, (name, label, colour) in enumerate(TORSION):
            X, layers = bars[name]
            for j, k in enumerate((1, 2, 3)):
                ax = axes[i][j]
                title = rf'$\mathrm{{lcq}}_{k}$ over $\mathbb{{F}}_2$' if i == 0 else ''
                plotting.draw_barcode(
                    ax, layers[k], title, X.filtration_levels + 1, legend = False,
                    collapse = True, scales = X.scales, colors = {k: colour},
                    scale_range = (first, last), rows = rows)
                if i < 2:
                    ax.set_xlabel('')
                if j == 0:
                    ax.set_ylabel(label)
        fig.tight_layout()
        for extension in ('pdf', 'png'):
            path = os.path.join(FIGURES, f'torsion-barcodes.{extension}')
            fig.savefig(path, dpi = 200)
            print('saved', path, flush = True)
        plt.close(fig)


def main():
    os.makedirs(FIGURES, exist_ok = True)
    barcodes()
    rips_barcodes()
    free_model()
    rips_complexes()
    drawn_filtrations()
    molecules()
    torsion()


if __name__ == '__main__':
    main()
