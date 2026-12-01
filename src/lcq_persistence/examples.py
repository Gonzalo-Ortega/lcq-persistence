"""
The examples of lcq_persistence, each a function that returns one filtered
C2CWComplex. Compute its barcodes with X.lcs_barcodes(max_layer = 3) and
plot them with X.plot_barcodes(max_layer = 3):

    from lcq_persistence import examples
    X = examples.borromean_complement()
    X.plot_barcodes(max_layer = 3)

    torus, wedge             hand-made filtrations of the torus and of
                             S^2 v S^1 v S^1: the same homology, but lcq_2
                             tells them apart
    unlink_complement, hopf_chain_complement, borromean_complement
                             complements of links of three rings, losing a
                             component at each level: only lcq_3 tells the
                             Borromean rings from the unlink
    torus_rips, wedge_rips   Rips filtrations of point clouds on a torus
                             and on S^2 v S^1 v S^1
    klein_bottle_rips, rp2_wedge_rips
                             Rips filtrations of point clouds on a Klein
                             bottle (in R^4) and on S^1 v RP^2 (in R^5):
                             the 2-torsion of their layers shows in the
                             barcodes over F_2 (X.lcs_barcodes(p = 2))
    borromean_molecule, detached_rings
                             complements of the union of balls around the
                             atoms of the molecular Borromean rings (COD
                             1566755), and of the same rings pulled apart
    catenane_molecule, detached_catenane
                             the same for a [2]catenane, two rings linked
                             once (COD 1566753): only lcq_2 tells it from
                             the rings pulled apart

The Rips and molecular examples keep the scale (edge length or radius) of
each level in X.scales, which X.plot_barcodes puts on the x-axis, and their
point cloud in X.points (the vertices, or the atoms). The
molecular examples download their crystal structure (about 5 MB) the first
time, to DATA_DIR: the directory in the environment variable
LCQ_PERSISTENCE_DATA, or ~/.cache/lcq_persistence.
"""

import itertools
import os
import re
import shutil
import urllib.request

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from lcq_persistence.c2cw_complex import C2CWComplex
from lcq_persistence.filtrations import alpha_complement_filtration, rips_simplex_tree

# Downloaded crystal structures.
DATA_DIR = os.path.abspath(os.path.expanduser(os.environ.get(
    'LCQ_PERSISTENCE_DATA', os.path.join('~', '.cache', 'lcq_persistence')
)))
_COD_URL = 'https://www.crystallography.net/cod/{}.cif'


# ---------------------------------------------------------------------
# Hand-made filtrations
# ---------------------------------------------------------------------

def torus():
    """
    A hand-made filtration T of the torus in three levels: the torus is
    complete at the last level. lcq_1 is its H_1, and lcq_2 has a single bar,
    [1, 2): the commutator of the two loops dies when the torus closes.
    """
    cells_0 = [0, 0, 0, 0]
    attaching_maps_1 = [ ((0, 1), 0), # e1 -> 0
                        ((0, 1), 0), # e2 -> 1
                        ((0, 2), 0), # e3 -> 2
                        ((1, 3), 0), # e5 -> 3
                        ((2, 3), 0), # e6 -> 4

                        ((0, 2), 1), # e4 -> 5
                        ((1, 3), 1), # e8 -> 6

                        ((2, 3), 2), # e7 -> 7
                        ]
    attaching_maps_2 = [ (((0, 1), (3, 1), (4, -1), (2, -1)), 0), # c1 -> 0
                        (((4, 1), (6, -1), (0, -1), (5, 1)), 1), # c2 -> 1
                        (((1, -1), (2, 1), (7, 1), (3, -1)), 2), # c3 -> 2
                        (((7, -1), (5, -1), (1, 1), (6, 1)), 2), # c4 -> 3
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def wedge():
    """
    A hand-made filtration X of S^2 v S^1 v S^1 in three levels. It has the
    homology of the torus at the last level, and the same lcq_1 as torus(),
    but its lcq_2 bar, [1, inf), never dies: the commutator of the two
    circles survives.
    """
    cells_0 = [0, 0, 0]
    attaching_maps_1 = [ ((0, 1), 0), # e1 -> 0
                        ((0, 1), 0), # e2 -> 1
                        ((0, 2), 0), # e3 -> 2
                        ((1, 2), 0), # e4 -> 3

                        ((0, 1), 1), # e5 -> 4
                        ((0, 2), 1), # e6 -> 5

                        ((1, 2), 2), # e7 -> 6
                        ]
    attaching_maps_2 = [ (((0, -1), (2, 1), (3, -1)), 0), # c1 -> 0
                        (((3, 1), (5, -1), (0, 1)), 1), # c2 -> 1
                        (((0, 1), (6, 1), (2, -1)), 2), # c3 -> 2
                        (((6, -1), (0, -1), (5, 1)), 2), # c4 -> 3
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


# ---------------------------------------------------------------------
# Link complements
# ---------------------------------------------------------------------

def unlink_complement():
    """
    S^3 minus the 3-component unlink, then minus the 2-component unlink,
    then minus the unknot: a component less at each level. The groups are
    the free groups F_3, F_2 and F_1.
    """
    return _link_complement('unlinked')


def hopf_chain_complement():
    """
    S^3 minus a chain of three rings (each linked with the next), then
    minus the Hopf link, then minus the unknot. The linking numbers make
    its lcq_2 smaller than that of unlink_complement().
    """
    return _link_complement('linked')


def borromean_complement():
    """
    S^3 minus the Borromean rings, then minus the 2-component unlink, then
    minus the unknot. Its lcq_1 and lcq_2 are those of unlink_complement()
    (the linking numbers are 0): only lcq_3 tells the Borromean rings
    apart.
    """
    return _link_complement('borromean')


# ---------------------------------------------------------------------
# Rips filtrations of point clouds
# ---------------------------------------------------------------------

def torus_rips(n_points = 350, min_scale = 45, max_scale = 66):
    """
    The Rips filtration of n_points random points on a torus (radii 100
    and 40), from scale min_scale to max_scale with one level per edge
    length. By default 350 points from 45 to 66 (3880 levels): lcq_1 ends
    with two infinite bars, as H_1, but no lcq_2 bar is infinite: the
    commutator dies when the torus closes, at scale 57.78. With n_points =
    400, its points have the angles of klein_bottle_rips(), and from 54 to
    68 (3810 levels) lcq_1, lcq_2 and lcq_3 have 6, 15 and 70 bars, with 2, 0
    and 0 infinite ones, over every field. X.scales holds the scale of each
    level.
    """
    return _rips(_torus_point_cloud(n_points = n_points, R = 100, r = 40, seed = 0),
                 min_scale, max_scale)


def wedge_rips(min_scale = 45, max_scale = 66):
    """
    The Rips filtration of S^2 v S^1 v S^1: 300 random points on a sphere
    of radius 100, and 20 noisy points on each of two circles of radius 50
    that touch it, from scale min_scale to max_scale with one level per
    edge length (from 45 to 66 by default: 2984 levels). lcq_1 ends with two
    infinite bars, as for torus_rips(), but one lcq_2 bar is infinite: the
    commutator of the two circles. X.scales holds the scale of each level.
    """
    return _rips(_sphere_wedge_point_cloud(
        n_sphere_points = 300, n_circle_points = 20, R = 100, circle_radius = 50,
        noise = 8, seed = 0,
    ), min_scale, max_scale)


def klein_bottle_rips(n_points = 400, min_scale = 54, max_scale = 68):
    """
    The Rips filtration of n_points random points on a Klein bottle in
    R^4 (radii 100 and 40, the tube turning half a turn in the last two
    coordinates around the core circle), from scale min_scale to max_scale
    with one level per edge length. By default 400 points from 54 to 68
    (3801 levels): the angles of the points of torus_rips(n_points = 400),
    and over Q the same bars (6, 15 and 70 in lcq_1, lcq_2 and lcq_3) but
    fewer infinite ones: 1, 0 and 0, as H_1 = Z + Z/2 has rank 1. Over F_2
    (X.lcs_barcodes(p = 2)) 2, 1 and 1 bars are infinite: the layers of the
    Klein bottle group are Z + Z/2, Z/2, Z/2, ... X.scales holds the scale
    of each level, X.points the points (in R^4).
    """
    return _rips(_klein_bottle_point_cloud(n_points = n_points, R = 100, r = 40,
                                           seed = 0),
                 min_scale, max_scale)


def rp2_wedge_rips(n_points = 300, min_scale = 54, max_scale = 68):
    """
    The Rips filtration of S^1 v RP^2 in R^5: n_points random points on
    RP^2 (the image of the unit sphere by (x, y, z) -> 100 (xy, xz, y^2 -
    z^2, 2yz), in R^4), and a circle of radius 50 of 24 evenly spaced
    points, in the plane of the third and fifth coordinates, through one of
    them. From scale min_scale to max_scale with one level per edge length:
    by default 324 points from 54 to 68 (2832 levels). Its group Z * Z/2
    has the layers Z + Z/2, Z/2 and (Z/2)^2: over Q, lcq_1, lcq_2 and lcq_3
    have 3, 3 and 8 bars, 1, 0 and 0 of them infinite, and over F_2
    (X.lcs_barcodes(p = 2)) 2, 1 and 2. X.scales holds the scale of each
    level, X.points the points (in R^5).
    """
    return _rips(_rp2_wedge_point_cloud(n_points = n_points, seed = 0),
                 min_scale, max_scale)


# ---------------------------------------------------------------------
# Molecular rings
# ---------------------------------------------------------------------

def borromean_molecule():
    """
    The complement of the union of balls of radius r around the 396 heavy
    atoms of the molecular Borromean rings (COD 1566755, Chem. Sci. 2022),
    as r shrinks from 1.62 to 1.47 angstrom, with one level per alpha value
    (97 levels). At the last levels the balls form three solid tori around
    the rings: lcq_1, lcq_2 and lcq_3 end with 3, 3 and 6 infinite bars (8
    for detached_rings()). X.scales holds the radius of each level.
    """
    return _ball_complement(_molecular_rings_point_cloud(1566755, 3))


def detached_rings():
    """
    The rings of borromean_molecule(), pulled apart (ring i moved i x 40
    angstrom along the x axis): an unlink, with the same filtration (98
    levels). For radii below half the distance between the rings, its
    complement has the same persistent homology as borromean_molecule(),
    bar for bar, but lcq_3 ends with 8 infinite bars instead of 6.
    """
    return _ball_complement(_molecular_rings_point_cloud(1566755, 3, spread = 40))


def catenane_molecule():
    """
    The complement of the union of balls of radius r around the 232 heavy
    atoms of a [2]catenane, two interlocked Rh_4 metallarectangles (COD
    1566753, from the same paper as borromean_molecule: Chem. Sci. 2022,
    doi 10.1039/D2SC00437B), as r shrinks from 1.75 to 1.47 angstrom, with
    one level per alpha value (289 levels). At the last levels the balls
    form two solid tori around the rings, linked once (a Hopf link, whose
    group Z^2 is abelian): lcq_1, lcq_2 and lcq_3 end with 2, 0 and 0
    infinite bars. X.scales holds the radius of each level.
    """
    return _ball_complement(_molecular_rings_point_cloud(1566753, 2),
                            max_radius = 1.75)


def detached_catenane():
    """
    The rings of catenane_molecule(), pulled apart (the second one moved 40
    angstrom along the x axis): a 2-component unlink, with the same number
    of levels (289). Its complement has the same persistent homology and
    lcq_1 as catenane_molecule(), bar for bar, but its group is free, and
    lcq_2 and lcq_3 end with 1 and 2 infinite bars instead of 0 and 0.
    """
    return _ball_complement(_molecular_rings_point_cloud(1566753, 2, spread = 40),
                            max_radius = 1.75)


# ---------------------------------------------------------------------
# Data and helpers
# ---------------------------------------------------------------------

# The link-complement filtrations. For each one: its links, from the
# finest (with the most components) to the unknot, in the notation of
# HAP's PureCubicalKnot; the number of generators of the group of each
# level; and the Wirtinger relators of the finest link's group, in its
# generators f_1, f_2, ... (i for f_i and -i for its inverse). Both as
# HAP's KnotGroup(PureCubicalKnot(coords)) computes them (GAP 4.14, HAP
# 1.75: tests/gap/test_against_gap.py checks them). HAP names the
# generators of each coarser link a prefix of the finer one's, so each
# level kills (caps) the generators that drop out: the meridians of the
# removed components.
_UNKNOT = [[1, 2], [1, 2]]

_UNLINK_2 = [[1, 2], [1, 2], [3, 4], [3, 4]]

_UNLINK_3 = [[1, 2], [1, 2], [3, 4], [3, 4], [5, 6], [5, 6]]

_HOPF_LINK = [[1, 3], [2, 4], [1, 3], [2, 4]]

_CHAIN_LINK = [[1, 3], [2, 5], [1, 3], [4, 6], [2, 5], [4, 6]]

_BORROMEAN_RINGS = [[2, 8], [1, 4], [3, 7], [5, 8], [4, 6], [2, 5], [3, 7], [1, 6]]

LINK_FILTRATIONS = {
    'unlinked': ([_UNLINK_3, _UNLINK_2, _UNKNOT], [3, 2, 1], []),
    'linked': (
        [_CHAIN_LINK, _HOPF_LINK, _UNKNOT], [3, 2, 1],
        [[-2, -3, 2, 3], [1, -3, -2, -1, 2, 3]],
    ),
    'borromean': (
        [_BORROMEAN_RINGS, _UNLINK_2, _UNKNOT], [3, 2, 1],
        [[3, -2, -3, -1, 3, 2, -3, -2, 1, 2], [3, 2, -3, 1, 3, -1, -2, 1, -3, -1]],
    ),
}


def _link_complement(name):
    # The filtered presentation complex of LINK_FILTRATIONS[name]: every
    # generator and the relators of the finest link at level 0, and at
    # each level t > 0 a cap on the generators that level t no longer has.
    _, n_generators, relators = LINK_FILTRATIONS[name]
    words = [
        ([(abs(letter) - 1, 1 if letter > 0 else -1) for letter in relator], 0)
        for relator in relators
    ]
    caps = [
        (generator, t)
        for t in range(1, len(n_generators))
        for generator in range(n_generators[t], n_generators[t - 1])
    ]
    return C2CWComplex.from_presentation(n_generators[0], words, caps)


def _rips(points, min_scale, max_scale):
    # The Rips filtration of the examples: by scale, from min_scale (where
    # the clouds are already connected; everything shorter is at level 0)
    # to max_scale, one level per edge length, 2-skeleton.
    st, scales = rips_simplex_tree(
        points, rips_type = 'traditional', min_edge_length = min_scale,
        max_edge_length = max_scale, n_levels = None, max_dimension = 2,
        return_scales = True,
    )
    X = C2CWComplex.from_simplex_tree(st, points)
    X.scales = scales
    return X


def _ball_complement(points, max_radius = 1.62, min_radius = 1.47):
    # The complement of the union of balls around the atoms of the
    # molecular examples: radius from max_radius down to min_radius
    # angstrom (1.62 to 1.47 for the Borromean rings), one level per alpha
    # value.
    cells, radii = alpha_complement_filtration(
        points, max_radius = max_radius, min_radius = min_radius, n_levels = None,
        return_scales = True,
    )
    X = C2CWComplex(*cells)
    X.scales, X.scale_label, X.points = radii, '$r$', points
    return X


def _torus_point_cloud(n_points = 100, R = 100, r = 50, seed = 0):
    # n_points random points on a torus
    # of radii R (center to tube center) and r (tube),
    # with both angles drawn uniformly in [0, 2pi).
    rng = np.random.default_rng(seed)
    u = rng.uniform(0, 2 * np.pi, n_points)
    v = rng.uniform(0, 2 * np.pi, n_points)

    x = (R + r * np.cos(v)) * np.cos(u)
    y = (R + r * np.cos(v)) * np.sin(u)
    z = r * np.sin(v)

    return np.column_stack((x, y, z))


def _sphere_wedge_point_cloud(n_sphere_points = 100, n_circle_points = 20,
                              R = 100, circle_radius = 50, noise = 8, seed = 0):
    # Wedge of a sphere and two circles: n_sphere_points uniformly on the
    # sphere of radius R centered at the origin, and n_circle_points evenly
    # spaced (plus uniform noise in [-noise/2, noise/2] per coordinate) on
    # each of two circles of radius circle_radius in the xy-plane, centered
    # at (+-(R + circle_radius), 0, 0) so they touch the sphere.
    rng = np.random.default_rng(seed)

    u = rng.uniform(0, 2 * np.pi, n_sphere_points)
    v = np.arccos(rng.uniform(-1, 1, n_sphere_points))
    sphere = np.column_stack((
        R * np.sin(v) * np.cos(u),
        R * np.sin(v) * np.sin(u),
        R * np.cos(v),
    ))

    t = np.linspace(0, 2 * np.pi, n_circle_points, endpoint = False)
    circles = []
    for center_x in (R + circle_radius, -(R + circle_radius)):
        circle = np.column_stack((
            center_x + circle_radius * np.cos(t),
            circle_radius * np.sin(t),
            np.zeros(n_circle_points),
        ))
        circles.append(circle + rng.uniform(-noise / 2, noise / 2, circle.shape))

    return np.vstack([sphere] + circles)


def _klein_bottle_point_cloud(n_points = 400, R = 100, r = 40, seed = 0):
    # n_points random points on a Klein bottle in R^4: the angles u, v of
    # _torus_point_cloud (the same ones for the same seed), with the tube
    # coordinate r sin(v) turning in the last two coordinates by half the
    # angle u, so that it comes back reversed after a turn around the core
    # circle.
    rng = np.random.default_rng(seed)
    u = rng.uniform(0, 2 * np.pi, n_points)
    v = rng.uniform(0, 2 * np.pi, n_points)

    return np.column_stack((
        (R + r * np.cos(v)) * np.cos(u),
        (R + r * np.cos(v)) * np.sin(u),
        r * np.sin(v) * np.cos(u / 2),
        r * np.sin(v) * np.sin(u / 2),
    ))


def _rp2_wedge_point_cloud(n_points = 300, n_circle_points = 24, scale = 100,
                           circle_radius = 50, noise = 0, seed = 0):
    # S^1 v RP^2 in R^5. RP^2: n_points random points of the unit sphere
    # (normalized Gaussian vectors), mapped by (x, y, z) -> scale (xy, xz,
    # y^2 - z^2, 2yz), an embedding of RP^2 in R^4 (the last coordinate is
    # 0). The circle: n_circle_points evenly spaced points (plus Gaussian
    # noise of standard deviation noise) of radius circle_radius, in the
    # plane of the third and fifth coordinates, through the image (0, 0,
    # scale, 0, 0) of (0, 1, 0): it touches RP^2 there. That point comes
    # once, after the points of RP^2, and the circle points after it.
    rng = np.random.default_rng(seed)
    sphere = rng.normal(size = (n_points, 3))
    sphere /= np.linalg.norm(sphere, axis = 1)[:, None]
    x, y, z = sphere.T
    rp2 = scale * np.column_stack((x * y, x * z, y * y - z * z, 2 * y * z,
                                   np.zeros(n_points)))

    t = np.linspace(0, 2 * np.pi, n_circle_points, endpoint = False)[1:]
    circle = np.zeros((n_circle_points - 1, 5))
    circle[:, 2] = scale + circle_radius * (1 - np.cos(t))
    circle[:, 4] = circle_radius * np.sin(t)
    if noise:
        circle += rng.normal(scale = noise, size = circle.shape)
    base = np.array([[0, 0, scale, 0, 0.0]])
    return np.vstack([rp2, base, circle])


# Covalent radii (Cordero et al., Dalton Trans. 2008, 2832), in angstrom,
# for the bonds of _molecular_rings_point_cloud. Other elements get 1.5.
_COVALENT_RADII = {
    'H': 0.31, 'B': 0.84, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57,
    'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39, 'Cu': 1.32,
    'Zn': 1.22, 'Ru': 1.46, 'Rh': 1.42, 'Pd': 1.39, 'Ag': 1.45, 'Ir': 1.41,
}


def _molecular_rings_point_cloud(cod_id = 1566755, n_rings = 3, rings = None,
                                spread = 0, max_centroid_distance = 4):
    # The heavy atoms (all but hydrogen) of n_rings interlocked macrocycles
    # in a crystal structure of the Crystallography Open Database (COD),
    # such as the molecular Borromean rings and [2]catenanes made of Rh or
    # Ir metallarectangles (COD 1566755 and 1566753, Chem. Sci. 2022). The
    # CIF file
    # is downloaded on first use. The crystal is built from its symmetry
    # operations (3 x 3 x 3 unit cells, main disorder component), two
    # atoms are bonded when closer than the sum of their covalent radii
    # plus 0.45 A, and the macrocycles are the largest connected molecules
    # with at least 4 metal atoms (Rh, Ir or Ru). Interlocked rings are
    # nested, so the n_rings returned are the ones whose centroids are
    # within max_centroid_distance (A) of each other, the group nearest to
    # the middle of the block.
    #
    # The atoms of ring i come after those of rings 0, ..., i-1. rings
    # keeps only some of them (e.g. rings = (0, 1): two rings of the
    # Borromean rings, which are not linked), and ring i is moved by i *
    # spread along the x axis, which pulls the rings apart (an unlink of
    # the same molecules) once spread is larger than a ring (about 30 A).
    # Made for alpha_complement_filtration: at radii around 1.5 A the
    # balls around the atoms are disjoint solid tori around the rings (the
    # bonds are shorter than 2.2 A, and atoms of different rings are at
    # least 3 A apart).
    path = _download(_COD_URL.format(cod_id), f'cod_{cod_id}.cif')
    points, elements = _crystal_block(path)
    components = _bonded_components(points, elements)
    sizes = np.bincount(components)
    n_metals = np.bincount(components, weights = np.isin(elements, ('Rh', 'Ir', 'Ru')))
    size = sizes[n_metals >= 4].max()
    macrocycles = np.flatnonzero((n_metals >= 4) & (sizes == size))
    centroids = np.array([points[components == c].mean(axis = 0) for c in macrocycles])

    middle = points.mean(axis = 0)
    group = None
    for i in np.argsort(np.linalg.norm(centroids - middle, axis = 1)):
        distances = np.linalg.norm(centroids - centroids[i], axis = 1)
        near = distances < max_centroid_distance
        if near.sum() == n_rings:
            group = macrocycles[near]
            break
    if group is None:
        raise ValueError(f'no {n_rings} nested macrocycles in COD {cod_id}')

    rings = range(n_rings) if rings is None else rings
    return np.vstack([
        points[components == group[ring]] + [position * spread, 0, 0]
        for position, ring in enumerate(rings)
    ])


def _crystal_block(path, cells = (-1, 0, 1)):
    # Cartesian coordinates (A) and elements of the non-hydrogen atoms of
    # the main disorder component of a CIF file, in the block of
    # len(cells)^3 unit cells made by all its symmetry operations.
    cell, loops = _read_cif(path)
    a, b, c = (_cif_number(cell[f'_cell_length_{axis}']) for axis in 'abc')
    alpha, beta, gamma = (
        np.radians(_cif_number(cell[f'_cell_angle_{angle}']))
        for angle in ('alpha', 'beta', 'gamma')
    )
    volume = np.sqrt(
        1 - np.cos(alpha) ** 2 - np.cos(beta) ** 2 - np.cos(gamma) ** 2
        + 2 * np.cos(alpha) * np.cos(beta) * np.cos(gamma)
    )
    to_cartesian = np.array([
        [a, b * np.cos(gamma), c * np.cos(beta)],
        [0, b * np.sin(gamma),
         c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)],
        [0, 0, c * volume / np.sin(gamma)],
    ])

    operations, fractional, elements = [], [], []
    for tags, rows in loops:
        column = {tag: index for index, tag in enumerate(tags)}
        for tag in ('_symmetry_equiv_pos_as_xyz', '_space_group_symop_operation_xyz'):
            if tag in column:
                operations += [
                    _symmetry_operation(_cif_fields(row)[column[tag]]) for row in rows
                ]
        if '_atom_site_fract_x' not in column:
            continue
        for row in rows:
            fields = _cif_fields(row)
            element = fields[
                column.get('_atom_site_type_symbol', column['_atom_site_label'])
            ]
            element = re.match(r'[A-Z][a-z]?', element).group()
            group = fields[column['_atom_site_disorder_group']] \
                if '_atom_site_disorder_group' in column else '.'
            if element in ('H', 'D') or group.lstrip('-') not in ('.', '?', '0', '1'):
                continue
            fractional.append([
                _cif_number(fields[column[f'_atom_site_fract_{axis}']])
                for axis in 'xyz'
            ])
            elements.append(element)

    fractional = np.vstack([
        (np.array(fractional) @ rotation.T + translation) % 1
        for rotation, translation in operations
    ])
    elements = np.tile(elements, len(operations))
    # Atoms on special positions are their own images: keep one copy.
    _, unique = np.unique(np.round(fractional, 3) % 1, axis = 0, return_index = True)
    fractional, elements = fractional[unique], elements[unique]

    shifts = np.array(list(itertools.product(cells, repeat = 3)))
    fractional = (fractional[None] + shifts[:, None]).reshape(-1, 3)
    return fractional @ to_cartesian.T, np.tile(elements, len(shifts))


def _bonded_components(points, elements, tolerance = 0.45):
    # Connected component (molecule) of each atom, with a bond between two
    # atoms closer than the sum of their covalent radii plus tolerance.
    radii = np.array([_COVALENT_RADII.get(element, 1.5) for element in elements])
    pairs = cKDTree(points).query_pairs(
        2 * radii.max() + tolerance, output_type = 'ndarray'
    )
    lengths = np.linalg.norm(points[pairs[:, 0]] - points[pairs[:, 1]], axis = 1)
    pairs = pairs[lengths < radii[pairs[:, 0]] + radii[pairs[:, 1]] + tolerance]
    bonds = coo_matrix(
        (np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
        shape = (len(points), len(points)),
    )
    return connected_components(bonds, directed = False)[1]


def _read_cif(path):
    # The single values of the _cell_ tags and the loops of a CIF file:
    # ({tag: value}, [(tags, rows)]), rows as unsplit lines.
    with open(path, errors = 'replace') as cif:
        lines = [line.strip() for line in cif]
    cell, loops, i = {}, [], 0
    while i < len(lines):
        if lines[i].startswith('_cell_') and len(lines[i].split()) > 1:
            tag, value = lines[i].split()[:2]
            cell[tag] = value
        if lines[i] != 'loop_':
            i += 1
            continue
        tags, rows = [], []
        i += 1
        while i < len(lines) and lines[i].startswith('_'):
            tags.append(lines[i])
            i += 1
        while i < len(lines) and lines[i] and lines[i][0] not in '_#' \
                and lines[i] != 'loop_' and not lines[i].startswith('data_'):
            if lines[i].startswith(';'): # multi-line text field: skip it
                i += 1
                while i < len(lines) and not lines[i].startswith(';'):
                    i += 1
            else:
                rows.append(lines[i])
            i += 1
        loops.append((tags, rows))
    return cell, loops


def _cif_fields(row):
    # The fields of a CIF loop row: separated by spaces, and quoted when
    # they contain spaces.
    return [
        quoted or double or bare
        for quoted, double, bare in re.findall(
            r"(?:^|\s)'(.*?)'(?=\s|$)|(?:^|\s)\"(.*?)\"(?=\s|$)|(\S+)", row
        )
    ]


def _cif_number(text):
    # A CIF number, without its standard uncertainty: '1.234(5)' -> 1.234.
    return float(text.split('(')[0])


def _symmetry_operation(text):
    # A symmetry operation such as '-x+1/2, y, -z' as (rotation,
    # translation), acting on fractional coordinates.
    rotation, translation = np.zeros((3, 3)), np.zeros(3)
    for row, expression in enumerate(text.lower().replace(' ', '').split(',')):
        for sign, number, axis in re.findall(
            r'([+-]?)(\d+/\d+|\d*\.?\d+)?\*?([xyz])?', expression
        ):
            if not number and not axis:
                continue
            value = -1 if sign == '-' else 1
            if number:
                numerator, _, denominator = number.partition('/')
                value *= float(numerator) / float(denominator or 1)
            if axis:
                rotation[row, 'xyz'.index(axis)] += value
            else:
                translation[row] += value
    return rotation, translation


def _download(url, file_name):
    # Path of file_name in DATA_DIR, downloaded from url if it is not
    # there yet.
    path = os.path.join(DATA_DIR, file_name)
    if not os.path.exists(path):
        os.makedirs(DATA_DIR, exist_ok = True)
        print(f'Downloading {url} to {path}')
        request = urllib.request.Request(url, headers = {'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(request) as response, \
                open(path + '.part', 'wb') as file:
            shutil.copyfileobj(response, file)
        os.replace(path + '.part', path)
    return path
