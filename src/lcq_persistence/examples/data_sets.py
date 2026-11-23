"""
Point clouds and their filtrations, with integer levels:

    rips_simplex_tree            Rips filtrations (by scale, or grown from a
                                 base point), as GUDHI simplex trees ready
                                 for c2cw_complex.C2CWComplex.from_simplex_tree
    alpha_complement_filtration  the complement of the union of balls around
                                 the points, as the arguments of
                                 c2cw_complex.C2CWComplex

The real data sets (protein structures, crystal structures, neural
recordings) are downloaded on first use and kept in DATA_DIR: the
directory in the environment variable LCQ_PERSISTENCE_DATA, or
~/.cache/lcq_persistence. Their sources are cited in the functions that
load them.
"""
import itertools
import os
import re
import shutil
import urllib.request
import zipfile

import gudhi as gd
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

# Downloaded files, and the point clouds computed from them.
DATA_DIR = os.path.abspath(os.path.expanduser(os.environ.get(
    'LCQ_PERSISTENCE_DATA', os.path.join('~', '.cache', 'lcq_persistence')
)))

GRID_CELL_URL = 'https://ndownloader.figshare.com/files/35078602'
CONJUNCTIVE_URL = (
    'https://raw.githubusercontent.com/erikher/GridCellTorus/main/'
    'is_conjunctive_all.npz'
)
COD_URL = 'https://www.crystallography.net/cod/{}.cif'
PDB_URL = 'https://files.rcsb.org/download/{}.pdb'


def torus_point_cloud(n_points = 100, R = 100, r = 50, seed = 0):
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

def torus_grid_point_cloud(n_u = 16, n_v = 7, R = 100, r = 50,
                            noise = 0, seed = 0):
    # n_u * n_v points on an evenly spaced grid of angles on the torus:
    # n_u around the central hole (angle u), n_v around the tube (angle v),
    # plus optional uniform noise in [-noise/2, noise/2] per coordinate.
    # Unlike torus_point_cloud, the spacing is regular, so the Rips
    # complex reliably becomes a torus: with the defaults, for
    # max_edge_length in [70, 94] the last level has pi1 = Z^2 (checked
    # with an independent spanning-tree presentation in GAP), so exactly
    # two infinite H1 / LCQ1 bars, with ~2000 (at 70) to ~6000 (at 94)
    # simplices. Random clouds (torus_point_cloud) of up to 120 points
    # never get there: they end as a punctured torus, pi1 = F2, which has
    # the same H1 = Z^2 but one extra infinite LCQ2 bar.
    u, v = np.meshgrid(
        np.linspace(0, 2 * np.pi, n_u, endpoint = False),
        np.linspace(0, 2 * np.pi, n_v, endpoint = False),
    )
    u, v = u.ravel(), v.ravel()

    x = (R + r * np.cos(v)) * np.cos(u)
    y = (R + r * np.cos(v)) * np.sin(u)
    z = r * np.sin(v)

    points = np.column_stack((x, y, z))
    if noise > 0:
        rng = np.random.default_rng(seed)
        points += rng.uniform(-noise / 2, noise / 2, points.shape)
    return points

def sphere_wedge_point_cloud(n_sphere_points = 100, n_circle_points = 20,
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

def sphere_wedge_grid_point_cloud(n_sphere_points = 60, n_circle_points = 12,
                                   R = 100, circle_radius = 50):
    # Same wedge of a sphere and two circles as sphere_wedge_point_cloud,
    # but with evenly spread points and no noise: the sphere points form a
    # Fibonacci lattice, the circle points are evenly spaced. As for
    # torus_grid_point_cloud, the regular spacing makes the Rips complex
    # reliably become the wedge: with the defaults, for any edge length in
    # [67, 86] it is connected, the sphere is filled in and the circles
    # are not, so pi1 = F2 (free group on the two circles) and H1 = Z^2
    # (checked with an independent spanning-tree presentation in GAP).
    k = np.arange(n_sphere_points) + 0.5
    z = 1 - 2 * k / n_sphere_points
    phi = np.pi * (1 + 5 ** 0.5) * k # golden angle steps
    rho = np.sqrt(1 - z ** 2)
    sphere = R * np.column_stack((rho * np.cos(phi), rho * np.sin(phi), z))

    t = np.linspace(0, 2 * np.pi, n_circle_points, endpoint = False)
    circles = [
        np.column_stack((
            center_x + circle_radius * np.cos(t),
            circle_radius * np.sin(t),
            np.zeros(n_circle_points),
        ))
        for center_x in (R + circle_radius, -(R + circle_radius))
    ]

    return np.vstack([sphere] + circles)

def sphere_wedge_bouquet_point_cloud(n_sphere_points = 200,
                                     n_small_circle_points = 7,
                                     n_big_circle_points = 18, R = 140,
                                     r_small = 40, r_big = 100):
    # Wedge S^2 v S^1 v S^1 with all three pieces glued at ONE point, the
    # origin, which is points[0]: a sphere of radius R sitting on it (south
    # pole at the origin, Fibonacci lattice) and two vertical circles of
    # radii r_small and r_big hanging below it (evenly spaced, in the xz-
    # and yz-planes, top point at the origin). Made for
    # rips_simplex_tree(rips_type = 'sublevel') with the origin as base
    # point: seen from the origin the small circle closes at distance
    # 2 * r_small, the big one at 2 * r_big and the sphere at 2 * R. With
    # the defaults these are
    # 80, 200 and 280, as for torus_grid_point_cloud(24, 7, 100, 40) seen
    # from its outer equator point (tube loop, loop around the hole, whole
    # torus).
    k = np.arange(n_sphere_points) + 0.5
    z = 1 - 2 * k / n_sphere_points
    phi = np.pi * (1 + 5 ** 0.5) * k # golden angle steps
    rho = np.sqrt(1 - z ** 2)
    sphere = R * np.column_stack((rho * np.cos(phi), rho * np.sin(phi), z + 1))

    # Circles without their top point, which is the origin itself.
    t = np.linspace(0, 2 * np.pi, n_small_circle_points, endpoint = False)[1:]
    small_circle = np.column_stack((
        r_small * np.sin(t), np.zeros_like(t), -r_small * (1 - np.cos(t)),
    ))
    t = np.linspace(0, 2 * np.pi, n_big_circle_points, endpoint = False)[1:]
    big_circle = np.column_stack((
        np.zeros_like(t), r_big * np.sin(t), -r_big * (1 - np.cos(t)),
    ))

    return np.vstack(([0, 0, 0], sphere, small_circle, big_circle))

def double_torus_point_cloud(n_points = 1500, R = 100, r = 40, seed = 0):
    # A closed surface of genus 2: the boundary of the union of two solid
    # tori (radii R and r, in the xy-plane) centered at (+-(R + r) * 0.9,
    # 0, 0), which overlap near the origin. n_points random points,
    # uniform on the area of each torus, without the ones inside the other
    # solid torus.
    rng = np.random.default_rng(seed)
    centers = [((R + r) * 0.9, 0, 0), (-(R + r) * 0.9, 0, 0)]
    kept = []
    while sum(len(points) for points in kept) < n_points:
        center = centers[len(kept) % 2]
        other = centers[(len(kept) + 1) % 2]
        u = rng.uniform(0, 2 * np.pi, 4 * n_points)
        v = rng.uniform(0, 2 * np.pi, 4 * n_points)
        # Area element (R + r cos v): keep v with that probability.
        v = v[rng.uniform(0, R + r, len(v)) < R + r * np.cos(v)]
        u = u[:len(v)]
        points = np.column_stack((
            (R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u),
            r * np.sin(v),
        )) + center
        offset = points - other
        radial = np.hypot(offset[:, 0], offset[:, 1])
        inside = (radial - R) ** 2 + offset[:, 2] ** 2 < r ** 2
        kept.append(points[~inside][:n_points // 2])
    return np.vstack(kept)[:n_points]

def bouquet_point_cloud(n_base_points = 1000, n_circle_points = 100,
                        n_circles = 4, base = 'sphere', R = 100, r = 40,
                        circle_radius = 45, noise = 4, seed = 0):
    # A sphere of radius R (base = 'sphere') or a torus of radii R and r
    # (base = 'torus', in the xy-plane) with n_circles circles attached,
    # each touching it at one point: the wedges S^2 v S^1 v ... v S^1 and
    # T^2 v S^1 v ... v S^1. n_base_points random points on the base,
    # uniform on its area, and n_circle_points evenly spaced points on
    # each circle (radius circle_radius) plus uniform noise in
    # [-noise/2, noise/2] per coordinate. The circles stand in vertical
    # planes, at equal angles around the z-axis, touching the base at its
    # outer equator.
    rng = np.random.default_rng(seed)
    u = rng.uniform(0, 2 * np.pi, n_base_points)
    if base == 'sphere':
        v = np.arccos(rng.uniform(-1, 1, n_base_points))
        points = R * np.column_stack(
            (np.sin(v) * np.cos(u), np.sin(v) * np.sin(u), np.cos(v))
        )
        outer = R
    else:
        v = rng.uniform(0, 2 * np.pi, 4 * n_base_points)
        v = v[rng.uniform(0, R + r, len(v)) < R + r * np.cos(v)][:n_base_points]
        points = np.column_stack((
            (R + r * np.cos(v)) * np.cos(u), (R + r * np.cos(v)) * np.sin(u),
            r * np.sin(v),
        ))
        outer = R + r

    t = np.linspace(0, 2 * np.pi, n_circle_points, endpoint = False)
    circles = []
    for angle in 2 * np.pi * np.arange(n_circles) / n_circles:
        # In the vertical plane through the z-axis at this angle, with
        # its innermost point on the base.
        radial = outer + circle_radius * (1 - np.cos(t))
        circle = np.column_stack((
            radial * np.cos(angle), radial * np.sin(angle), circle_radius * np.sin(t),
        ))
        circles.append(circle + rng.uniform(-noise / 2, noise / 2, circle.shape))
    return np.vstack([points] + circles)

# Links of two or three rings, by their crossings: for each pair of rings
# (i, j), whether ring i passes over (+1) or under (-1) ring j at their two
# crossings (for three rings: the inner one, then the outer one).
LINK_CROSSINGS = {
    'unlink_2': {(0, 1): (1, 1)},
    'hopf': {(0, 1): (1, -1)},
    'unlink_3': {(0, 1): (1, 1), (1, 2): (1, 1), (0, 2): (1, 1)},
    'chain': {(0, 1): (1, -1), (1, 2): (1, -1), (0, 2): (1, 1)},
    'borromean': {(0, 1): (1, 1), (1, 2): (1, 1), (0, 2): (-1, -1)},
}

def linked_rings_point_cloud(link = 'borromean', n_ring_points = 72, R = 100,
                             h = 10, noise = 0, seed = 0):
    # A link of two or three rings, n_ring_points evenly spaced points on
    # each (ring i is points[i * n_ring_points:(i + 1) * n_ring_points]),
    # plus optional uniform noise in [-noise/2, noise/2] per coordinate.
    # link is a key of LINK_CROSSINGS:
    #   'unlink_2', 'hopf'               two rings
    #   'unlink_3', 'chain', 'borromean' three rings ('chain' links ring 0
    #                                    with 1 and 1 with 2)
    # Seen from above, every link with the same number of rings is the
    # SAME picture: circles of radius R whose centers are at distance R
    # from each other (two side by side, or three on an equilateral
    # triangle), so each circle crosses each other one twice. Only the
    # heights differ: around a crossing, the ring that passes over rises
    # to height h and the other one goes down to -h. So the links differ
    # by crossing changes only: each ring has the same heights in all of
    # them up to sign, and every crossing looks the same up to a
    # reflection. Made for alpha_complement_filtration: the balls around
    # the points form disjoint tubes around the rings for radii between
    # about pi * R / n_ring_points (half the spacing of the points) and
    # about h.
    crossings = LINK_CROSSINGS[link]
    n_rings = 1 + max(j for _, j in crossings)
    if n_rings == 2:
        centers = np.array([[-R / 2, 0], [R / 2, 0]])
    else:
        angles = np.pi / 2 + 2 * np.pi * np.arange(3) / 3
        centers = R / 3 ** 0.5 * np.column_stack((np.cos(angles), np.sin(angles)))

    theta = np.linspace(0, 2 * np.pi, n_ring_points, endpoint = False)
    heights = np.zeros((n_rings, n_ring_points))
    for (i, j), signs in crossings.items():
        middle = (centers[i] + centers[j]) / 2
        across = centers[j] - centers[i]
        normal = 3 ** 0.5 / 2 * np.array([-across[1], across[0]])
        points = sorted((middle + normal, middle - normal), key = np.linalg.norm)
        for point, sign in zip(points, signs):
            for ring, ring_sign in ((i, sign), (j, -sign)):
                x, y = point - centers[ring]
                delta = (theta - np.arctan2(y, x) + np.pi) % (2 * np.pi) - np.pi
                # A bump of width 60 degrees around the crossing: the
                # crossings of a ring are at least 60 degrees apart, so
                # the bumps do not overlap.
                bump = np.where(np.abs(delta) < np.pi / 6, np.cos(3 * delta) ** 2, 0)
                heights[ring] += ring_sign * h * bump

    points = np.vstack([
        np.column_stack((
            center[0] + R * np.cos(theta), center[1] + R * np.sin(theta), height,
        ))
        for center, height in zip(centers, heights)
    ])
    if noise > 0:
        rng = np.random.default_rng(seed)
        points += rng.uniform(-noise / 2, noise / 2, points.shape)
    return points

# Open field sessions of Gardner et al. (2022): data file, start and end of
# the session (s), the parts of it to keep (None: all of it), and the key
# of the module's conjunctive cell flags in is_conjunctive_all.npz.
GRID_CELL_RECORDINGS = {
    'r_day1': (
        'rat_r_day1_grid_modules_1_2_3.npz', (7457, 16045),
        ((7457, 14778), (14890, 16045)), 'R{}_day1',
    ),
    'r_day2': ('rat_r_day2_grid_modules_1_2_3.npz', (10617, 13004), None, 'R{}_day2'),
    'q': ('rat_q_grid_modules_1_2.npz', (27826, 31223), None, 'Q{}'),
    's': ('rat_s_grid_modules_1.npz', (9939, 12363), None, 'S{}'),
}

def grid_cell_point_cloud(recording = 'r_day1', module = 1, n_points = 1200):
    # Population activity of a grid cell module while the rat forages in
    # an open field, from Gardner et al., "Toroidal topology of
    # population activity in grid cells", Nature 602 (2022), with their
    # preprocessing (github.com/erikher/GridCellTorus, "Persistent
    # homology analysis.ipynb" and utils.py):
    #   - the spikes of the pure grid cells (not conjunctive with head
    #     direction) in 10 ms bins, smoothed with a Gaussian of 50 ms;
    #   - the bins where the rat runs faster than 2.5 cm/s, every 5th one,
    #     and the 15000 of these with the most activity;
    #   - each cell z-scored, then the first 6 principal components;
    #   - n_points of these population vectors, taken greedily where the
    #     density is highest (the sum of the fuzzy memberships of UMAP's
    #     graph of the 1000 nearest neighbours, cosine distance), each
    #     pick lowering the density of its neighbours;
    #   - the metric -log(membership) of UMAP's graph of the 800 nearest
    #     neighbours of these points (cosine distance), inf between points
    #     that are not neighbours.
    # Returns (points, distance_matrix): the n_points x 6 principal
    # components and that metric, in which the activity lies on a torus.
    # recording is 'r_day1' or 'r_day2' (rat R, modules 1-3), 'q'
    # (modules 1, 2) or 's' (module 1). The data (320 MB, CC0,
    # doi:10.6084/m9.figshare.16764508) is downloaded on first use, and
    # the result (about 20 s and 2 GB of memory) is kept in DATA_DIR.
    cache = os.path.join(DATA_DIR, f'grid_cells_{recording}_{module}_{n_points}.npz')
    if os.path.exists(cache):
        with np.load(cache) as saved:
            return saved['points'], saved['distance_matrix']

    rates = _grid_cell_rates(recording, module)[::5]
    rates = rates[np.sort(np.argsort(rates.sum(axis = 1))[-15000:])].astype(float)
    rates = (rates - rates.mean(axis = 0)) / rates.std(axis = 0)
    _, eigenvectors = np.linalg.eigh(np.cov(rates, rowvar = False))
    components = rates @ eigenvectors[:, ::-1][:, :6]

    memberships = _fuzzy_memberships(components, 1000)
    density = np.asarray(memberships.sum(axis = 1)).ravel()
    available = np.ones(len(components), dtype = bool)
    chosen = []
    for _ in range(n_points):
        point = int(np.argmax(np.where(available, density, -np.inf)))
        chosen.append(point)
        available[point] = False
        row = memberships.getrow(point)
        density[row.indices] -= row.data
    points = components[chosen]

    with np.errstate(divide = 'ignore'):
        distance_matrix = -np.log(_fuzzy_memberships(points, 800).toarray())
    np.fill_diagonal(distance_matrix, 0)
    np.savez_compressed(cache, points = points, distance_matrix = distance_matrix)
    return points, distance_matrix

def maxmin_landmarks(distance_matrix, n_landmarks, start = 0):
    # Indices of n_landmarks points picked by farthest point sampling
    # from start: each new one is the farthest from the ones already
    # picked. Subsamples a point cloud evenly, e.g. to keep a Rips complex
    # small.
    chosen = [start]
    distances = np.asarray(distance_matrix[start], dtype = float).copy()
    for _ in range(n_landmarks - 1):
        chosen.append(int(np.argmax(distances)))
        distances = np.minimum(distances, distance_matrix[chosen[-1]])
    return np.array(chosen)

def _grid_cell_rates(recording, module):
    # Smoothed spike counts (10 ms bins, Gaussian of 50 ms) of the pure
    # grid cells of a module, at the times when the rat runs faster than
    # 2.5 cm/s: a (time bins, cells) array.
    file_name, (start, end), keep_times, key = GRID_CELL_RECORDINGS[recording]
    path = os.path.join(DATA_DIR, 'Toroidal_topology_grid_cell_data', file_name)
    if not os.path.exists(path):
        archive = _download(GRID_CELL_URL, 'Toroidal_topology_grid_cell_data.zip')
        with zipfile.ZipFile(archive) as files:
            files.extract('Toroidal_topology_grid_cell_data/' + file_name, DATA_DIR)
    with np.load(_download(CONJUNCTIVE_URL, 'is_conjunctive_all.npz')) as flags:
        cells = np.flatnonzero(~flags['is_conj_' + key.format(module)])
    # The spike times of each cell are stored as a pickled dict.
    with np.load(path, allow_pickle = True) as data:
        spikes = data[f'spikes_mod{module}'][()]
        t, x, y = data['t'], data['x'], data['y']

    n_bins = round((end - start) / 0.01)
    counts = np.zeros((n_bins, len(cells)), dtype = np.float32)
    for column, cell in enumerate(cells):
        times = spikes[cell][(spikes[cell] >= start) & (spikes[cell] < end)]
        bins = ((times - start) / 0.01).astype(int)
        counts[:, column] = np.bincount(bins, minlength = n_bins)[:n_bins]
    rates = gaussian_filter1d(
        counts, sigma = 5, axis = 0, mode = 'constant', truncate = 5
    )

    # Position at the middle of each bin, then speed (smoothed over 1 s).
    times = start + 0.01 * (np.arange(n_bins) + 0.5)
    known = ~(np.isnan(x) | np.isnan(y))
    x, y = np.interp(times, t[known], x[known]), np.interp(times, t[known], y[known])
    keep = np.ones(n_bins, dtype = bool)
    if keep_times is not None:
        keep = np.any([(times >= a) & (times < b) for a, b in keep_times], axis = 0)
    x, y, rates = x[keep], y[keep], rates[keep]
    speed = np.hypot(
        np.diff(gaussian_filter1d(x, 100)), np.diff(gaussian_filter1d(y, 100))
    ) * 100 / 0.01 # m per bin -> cm/s
    speed = np.concatenate(([speed[0]], speed))
    return rates[speed > 2.5]

def _fuzzy_memberships(data, n_neighbors):
    # UMAP's fuzzy graph of the n_neighbors nearest neighbours (cosine
    # distance, local_connectivity = 0), as in GridCellTorus: a sparse
    # symmetric matrix of memberships in [0, 1].
    n = len(data)
    unit = data / np.linalg.norm(data, axis = 1, keepdims = True)
    indices = np.empty((n, n_neighbors), dtype = int)
    distances = np.empty((n, n_neighbors))
    for start in range(0, n, 1000):
        block = np.maximum(1 - unit[start:start + 1000] @ unit.T, 0)
        nearest = np.argpartition(block, n_neighbors - 1, axis = 1)[:, :n_neighbors]
        nearest_distances = np.take_along_axis(block, nearest, axis = 1)
        order = np.argsort(nearest_distances, axis = 1)
        indices[start:start + 1000] = np.take_along_axis(nearest, order, axis = 1)
        distances[start:start + 1000] = np.take_along_axis(
            nearest_distances, order, axis = 1
        )

    # Bandwidths: the sum over the neighbours (but the first, the point
    # itself) of exp(-distance / sigma) is log2(n_neighbors), found by
    # bisection.
    target = np.log2(n_neighbors)
    others = distances[:, 1:]
    low, high, sigma = np.zeros(n), np.full(n, np.inf), np.ones(n)
    for _ in range(64):
        total = np.where(others > 0, np.exp(-others / sigma[:, None]), 1).sum(axis = 1)
        done = np.abs(total - target) < 1e-5
        above = total > target
        high = np.where(above & ~done, sigma, high)
        low = np.where(~above & ~done, sigma, low)
        halfway = (low + high) / 2
        sigma = np.where(
            done, sigma,
            np.where(above | np.isfinite(high), halfway, 2 * sigma),
        )
    sigma = np.maximum(sigma, 1e-3 * distances.mean())

    values = np.where(distances > 0, np.exp(-distances / sigma[:, None]), 1)
    rows = np.repeat(np.arange(n), n_neighbors)
    values = np.where(indices.ravel() == rows, 0, values.ravel())
    graph = coo_matrix((values, (rows, indices.ravel())), shape = (n, n)).tocsr()
    graph.eliminate_zeros()
    # Fuzzy union: a + b - ab.
    return (graph + graph.T - graph.multiply(graph.T)).tocsr()

# Covalent radii (Cordero et al., Dalton Trans. 2008, 2832), in angstrom,
# for the bonds of molecular_rings_point_cloud. Other elements get 1.5.
COVALENT_RADII = {
    'H': 0.31, 'B': 0.84, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57,
    'P': 1.07, 'S': 1.05, 'Cl': 1.02, 'Br': 1.20, 'I': 1.39, 'Cu': 1.32,
    'Zn': 1.22, 'Ru': 1.46, 'Rh': 1.42, 'Pd': 1.39, 'Ag': 1.45, 'Ir': 1.41,
}

def molecular_rings_point_cloud(cod_id = 1566755, n_rings = 3, rings = None,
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
    path = _download(COD_URL.format(cod_id), f'cod_{cod_id}.cif')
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
    radii = np.array([COVALENT_RADII.get(element, 1.5) for element in elements])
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

def protein_catenane_point_cloud(n_edge_points = 3, spread = 0):
    # Bovine mitochondrial peroxiredoxin III forms a catenane: two
    # interlocked rings of 12 subunits (Cao et al., "Bovine mitochondrial
    # peroxiredoxin III forms a two-ring catenane", Structure 13 (2005);
    # PDB 1ZYE, downloaded on first use). Coarse-grained: each subunit is
    # the centroid of its C-alpha atoms, and each ring the closed polygon
    # through the centroids of its subunits (chains A-L, in their order
    # around the ring), with n_edge_points points per side: the centroid
    # and n_edge_points - 1 points between it and the next one. The
    # asymmetric unit of 1ZYE is one ring; the other one is its image by
    # the symmetry operations of the biological assembly (BIOMT). The
    # polygons are about 100 A wide and 31 A apart at their closest;
    # spread moves the second one by that distance along the x axis: from
    # 150 A on they are unlinked, and from 200 A on also more than 60 A
    # apart. Made for alpha_complement_filtration: with the defaults the
    # balls around the points are disjoint solid tori around the two
    # polygons for radii between about 6 and 15 A.
    path = _download(PDB_URL.format('1ZYE'), 'pdb_1zye.pdb')
    chains, operations, biomolecule = {}, [], None
    with open(path) as pdb:
        for line in pdb:
            if line.startswith('ATOM') and line[12:16].strip() == 'CA' \
                    and line[16] in ' A':
                chains.setdefault(line[21], []).append(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])]
                )
            elif line.startswith('REMARK 350 BIOMOLECULE:'):
                biomolecule = int(line.split()[-1])
            elif line.startswith('REMARK 350   BIOMT') and biomolecule == 1:
                if line[18] == '1':
                    operations.append([])
                operations[-1].append([float(value) for value in line.split()[4:8]])

    centroids = np.array([np.mean(chains[chain], axis = 0) for chain in sorted(chains)])
    fractions = np.arange(n_edge_points)[:, None, None] / n_edge_points
    polygon = (
        (1 - fractions) * centroids + fractions * np.roll(centroids, -1, axis = 0)
    ).transpose(1, 0, 2).reshape(-1, 3)
    return np.vstack([
        polygon @ np.array(operation)[:, :3].T + np.array(operation)[:, 3]
        + [position * spread, 0, 0]
        for position, operation in enumerate(operations)
    ])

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

def rips_simplex_tree(points = None, rips_type = 'traditional',
                      max_edge_length = 100, max_dimension = 2, n_levels = 5,
                      min_edge_length = None, base_index = None, max_value = None,
                      distance_matrix = None, return_scales = False):
    # Vietoris-Rips complex of the point cloud at scale max_edge_length, up
    # to dimension max_dimension (3 also adds the tetrahedra, for GUDHI's
    # H2; the CW conversion only uses the 2-skeleton), with integer
    # filtration levels, as C2CWComplex needs. With distance_matrix (a
    # full square matrix, where inf means never joined) the distances are
    # taken from it instead of from the points, which are then not used.
    # Two filtrations (rips_type):
    #
    #   'traditional'  the Rips scale: each simplex enters at its longest
    #                  edge. Values in [min_edge_length, max_edge_length]
    #                  make the levels (everything below min_edge_length
    #                  goes to level 0). By default min_edge_length is
    #                  where the complex becomes connected (last finite H0
    #                  death), the earliest possible start: before that,
    #                  the complex has several components and pi1 is not
    #                  defined.
    #   'sublevel'     grows the space from a base point instead: the
    #                  complex at the fixed scale max_edge_length, filtered
    #                  by the distance of each point to points[base_index]
    #                  (default 0; each simplex enters with its farthest
    #                  vertex: the lower-star / sublevel set filtration).
    #                  Distances in [0, max_value] (default: the largest
    #                  one) make the levels. Level t is the complex of the
    #                  points closest to the base point, so the space is
    #                  built piece by piece and is complete only at the
    #                  last level, as in the handmade CW filtrations (a
    #                  Rips scale filtration of an evenly sampled space
    #                  builds it all at once, at the scale of the
    #                  sampling).
    #
    # n_levels equal-width bins give the levels 0, ..., n_levels - 1; with
    # n_levels = None there are as many levels as needed: one per distinct
    # value (rounded to 9 decimals, so that equal distances computed in
    # floating point stay equal), which is the exact filtration. With
    # return_scales = True, also returns the scale of each level (see
    # _level_scales), to plot barcodes against the scale.
    if rips_type not in ('traditional', 'sublevel'):
        raise ValueError(
            f"rips_type must be 'traditional' or 'sublevel', not {rips_type!r}"
        )
    if rips_type == 'traditional' and (base_index, max_value) != (None, None):
        raise ValueError("base_index and max_value are for rips_type = 'sublevel'")
    if rips_type == 'sublevel' and min_edge_length is not None:
        raise ValueError("min_edge_length is for rips_type = 'traditional'")

    if distance_matrix is None:
        rips = gd.RipsComplex(points = points, max_edge_length = max_edge_length)
    else:
        rips = gd.RipsComplex(
            distance_matrix = distance_matrix, max_edge_length = max_edge_length
        )
    st = rips.create_simplex_tree(max_dimension = max_dimension)

    if rips_type == 'traditional':
        st.compute_persistence()
        deaths_0 = [death for _, death in st.persistence_intervals_in_dimension(0)]
        if deaths_0.count(float('inf')) > 1:
            raise ValueError(
                'Rips complex is not connected: increase max_edge_length'
            )
        connected_at = max((d for d in deaths_0 if d != float('inf')), default = 0)
        if min_edge_length is None:
            min_edge_length = connected_at
        elif min_edge_length < connected_at:
            raise ValueError(
                f'Rips complex is not connected at min_edge_length = '
                f'{min_edge_length}: it connects at {connected_at:.2f}'
            )

        simplices, values = zip(*st.get_filtration())
        levels = _filtration_levels(
            np.array(values), min_edge_length, max_edge_length, n_levels
        )
        for simplex, level in zip(simplices, levels):
            st.assign_filtration(simplex, level)
        scales = _level_scales(
            np.array(values), min_edge_length, max_edge_length, n_levels
        )
    else:
        base_index = 0 if base_index is None else base_index
        if distance_matrix is None:
            distances = np.linalg.norm(points - points[base_index], axis = 1)
        else:
            distances = np.asarray(distance_matrix)[base_index]
        if max_value is None:
            max_value = distances.max()
        point_levels = _filtration_levels(distances, 0, max_value, n_levels)
        for simplex, _ in list(st.get_simplices()):
            st.assign_filtration(simplex, max(point_levels[v] for v in simplex))
        scales = _level_scales(distances, 0, max_value, n_levels)
    st.make_filtration_non_decreasing()

    return (st, scales) if return_scales else st

def _filtration_levels(values, low, high, n_levels):
    # Integer levels of the values, clamped to [low, high]: n_levels
    # equal-width bins 0, ..., n_levels - 1, or, with n_levels = None, one
    # level per distinct value (rounded to 9 decimals), in increasing order.
    values = np.clip(values, low, high)
    if n_levels is None:
        return np.unique(np.round(values, 9), return_inverse = True)[1]
    if high <= low:
        return np.zeros(len(values), dtype = int)
    step = (high - low) / n_levels
    return np.minimum(np.floor((values - low) / step), n_levels - 1).astype(int)

def _level_scales(values, low, high, n_levels):
    # The scale of each level of _filtration_levels(values, low, high,
    # n_levels), where its complex is complete: the value of the level with
    # n_levels = None (so the first one is low, everything below it), the
    # upper end of its bin otherwise.
    if n_levels is None:
        return np.unique(np.round(np.clip(values, low, high), 9))
    if high <= low:
        return np.array([low])
    return low + (high - low) / n_levels * np.arange(1, n_levels + 1)

def alpha_complement_filtration(points, max_radius, min_radius = 0, n_levels = 5,
                                return_scales = False):
    # The complement of the union of the balls of radius r around the
    # points of a cloud in R^3, as r shrinks from max_radius to
    # min_radius: a growing space, since the balls shrink. Returns
    # (cells_0, attaching_maps_1, attaching_maps_2), the arguments of
    # c2cw_complex.C2CWComplex.
    #
    # The union of the balls has the homotopy type of the alpha complex
    # of radius r, a subcomplex of the Delaunay triangulation. Adding a
    # vertex at infinity (joined to the convex hull) makes the
    # triangulation one of S^3, and the complement of a subcomplex K of a
    # triangulated 3-manifold retracts onto the dual cells of the
    # simplices that are not in K: a vertex for each tetrahedron, an edge
    # for each triangle (joining its two tetrahedra), a polygon for each
    # edge (the ring of tetrahedra around it) and a 3-cell for each
    # vertex. Every point is in the alpha complex, so the only 3-cell is
    # the one of the vertex at infinity, which does not change pi1: the
    # complement is the 2-complex returned here. A simplex leaves the
    # alpha complex, and its dual cell enters the complement, when r goes
    # below its alpha value.
    #
    # Level t is the complement at radius r_t: n_levels radii evenly
    # spaced from r_0 = max_radius down to min_radius, or, with n_levels
    # = None, max_radius and then every alpha value (rounded to 9
    # decimals) down to min_radius, which is the exact filtration. With
    # max_radius above the largest alpha value, level 0 is the outside of
    # the convex hull (a ball, in S^3). A level with several components
    # (the balls can enclose voids) gets the free product of their pi1.
    #
    # For points sampled on a link, the balls form disjoint tubes around
    # its components for r between half the spacing of the points and
    # half the distance between the strands: there the complement is the
    # link complement. The points must not all lie on a plane. With
    # return_scales = True, also returns the radius of each level (see
    # _alpha_complex_levels), decreasing, to plot barcodes against it.
    levels, scales = _alpha_complex_levels(points, max_radius, min_radius, n_levels)
    infinity = len(points)

    # The triangulation of S^3: the Delaunay simplices that enter, and
    # the cones from infinity over the convex hull, all at level 0.
    tetrahedra = [simplex for simplex in levels if len(simplex) == 4]
    n_cofaces = {}
    for tetrahedron in tetrahedra:
        for triangle in itertools.combinations(tetrahedron, 3):
            n_cofaces[triangle] = n_cofaces.get(triangle, 0) + 1
    levels = {s: level for s, level in levels.items() if level is not None}
    for triangle, count in n_cofaces.items():
        if count == 1:
            for size in (1, 2, 3):
                for face in itertools.combinations(triangle, size):
                    levels[face + (infinity,)] = 0

    # Cells in filtration order, as C2CWComplex.from_simplex_tree.
    by_level = lambda simplex: (levels[simplex], simplex)
    tetrahedra = sorted((s for s in levels if len(s) == 4), key = by_level)
    triangles = sorted((s for s in levels if len(s) == 3), key = by_level)
    edges = sorted((s for s in levels if len(s) == 2), key = by_level)
    tetrahedron_index = {s: index for index, s in enumerate(tetrahedra)}
    triangle_index = {s: index for index, s in enumerate(triangles)}

    triangle_tetrahedra, edge_tetrahedra = {}, {}
    for tetrahedron in tetrahedra:
        for triangle in itertools.combinations(tetrahedron, 3):
            triangle_tetrahedra.setdefault(triangle, []).append(tetrahedron)
        for edge in itertools.combinations(tetrahedron, 2):
            edge_tetrahedra.setdefault(edge, []).append(tetrahedron)

    cells_0 = [levels[tetrahedron] for tetrahedron in tetrahedra]
    attaching_maps_1 = [
        (
            tuple(tetrahedron_index[t] for t in triangle_tetrahedra[triangle]),
            levels[triangle],
        )
        for triangle in triangles
    ]

    attaching_maps_2 = []
    for edge in edges:
        # The tetrahedra around the edge, in order: each one has two
        # vertices outside the edge, and these pairs form a cycle (the
        # link of the edge).
        neighbors = {}
        for tetrahedron in edge_tetrahedra[edge]:
            u, v = (vertex for vertex in tetrahedron if vertex not in edge)
            neighbors.setdefault(u, []).append(v)
            neighbors.setdefault(v, []).append(u)
        cycle = [min(neighbors)]
        cycle.append(neighbors[cycle[0]][0])
        while len(cycle) < len(neighbors):
            a, b = neighbors[cycle[-1]]
            cycle.append(b if a == cycle[-2] else a)

        # The dual polygon: its sides are the triangles (edge, v), each
        # joining the tetrahedra before and after v in the cycle.
        boundary = []
        for position, vertex in enumerate(cycle):
            triangle = tuple(sorted(edge + (vertex,)))
            before = tuple(sorted(edge + (cycle[position - 1], vertex)))
            start = triangle_tetrahedra[triangle][0]
            boundary.append((triangle_index[triangle], 1 if start == before else -1))
        attaching_maps_2.append((tuple(boundary), levels[edge]))

    cells = (cells_0, attaching_maps_1, attaching_maps_2)
    return (cells, scales) if return_scales else cells

def alpha_complement_persistence(points, max_radius, min_radius = 0, n_levels = 5):
    # Persistent homology of the filtration of alpha_complement_filtration
    # (the complement in S^3, with field coefficients), in GUDHI's format
    # and order: [(dimension, (birth, death)), ...]. It is computed by
    # GUDHI on the alpha complex itself, through Alexander duality: the
    # reduced H_i of the complement of K is the reduced H^(2 - i) of K,
    # naturally in K. So it carries the same information as the
    # persistent homology of the alpha complex of the point cloud, and
    # its H_1 is an independent check of the LCQ1 barcode of the
    # complement.
    levels, _ = _alpha_complex_levels(points, max_radius, min_radius, n_levels)
    n_levels = 1 + max(level for level in levels.values() if level is not None)

    # The alpha complex of level t has the simplices that enter the
    # complement after t, or never: a sublevel set of minus the level.
    st = gd.SimplexTree()
    for simplex in sorted(levels, key = len):
        level = levels[simplex]
        st.insert(simplex, filtration = -(n_levels if level is None else level))

    # A class of the alpha complex that lives in [birth, death) is dual
    # to a class of the complement that lives in [-death, -birth).
    barcode = [(0, (0.0, float('inf')))]
    reduced = False
    for dimension, (birth, death) in st.persistence():
        if dimension == 0 and death == float('inf') and not reduced:
            reduced = True # reduced homology: drop one component
            continue
        bar = (
            0.0 if death == float('inf') else 0.0 - death, # not -0.0
            float('inf') if -birth == n_levels else 0.0 - birth,
        )
        barcode.append((2 - dimension, bar))
    return sorted(
        barcode, key = lambda bar: (-bar[0], -(bar[1][1] - bar[1][0]), bar[1][0])
    )

def alpha_complement_voronoi(points, box, max_radius, min_radius = 0, n_levels = 5):
    # The cells of alpha_complement_filtration (with the same levels)
    # realized in R^3 and cut to box = (low, high), its opposite corners,
    # to draw them. The dual cell of a Delaunay simplex is a face of the
    # Voronoi diagram of the points: the circumcenter of a tetrahedron; the
    # segment between the circumcenters of the two tetrahedra of a
    # triangle, or the ray out of the convex hull from the circumcenter of
    # its tetrahedron for a triangle on the hull; the polygon of the
    # circumcenters of the tetrahedra around an edge, unbounded (between
    # two such rays) for an edge on the hull. The face of a cell of level t
    # lies in the complement of the balls of radius r_t: its points are at
    # least the alpha value of its simplex away from the points. The cells
    # at infinity have no points in R^3. Returns (vertices, edges,
    # polygons): the corners of the faces in the box, an (n, 3) array, and
    # edges, a list of ((i, j), level), and polygons, a list of (cycle,
    # level), with indices into vertices, each cycle in order around its
    # polygon.
    points = np.asarray(points, dtype = float)
    low, high = (np.asarray(corner, dtype = float) for corner in box)
    levels, _ = _alpha_complex_levels(points, max_radius, min_radius, n_levels)
    # The faces of a simplex enter no later than it (alpha values grow
    # with the simplices), so its tetrahedra have levels too.
    levels = {s: level for s, level in levels.items() if level is not None}
    tetrahedra = [s for s in levels if len(s) == 4]
    corners = points[np.array(tetrahedra, dtype = int).reshape(-1, 4)]
    a, b, c = (corners[:, k] - corners[:, 0] for k in (1, 2, 3))
    dot = lambda u, v: np.einsum('ij,ij->i', u, v)[:, None]
    center = dict(zip(tetrahedra, corners[:, 0] + (
        dot(a, a) * np.cross(b, c) + dot(b, b) * np.cross(c, a)
        + dot(c, c) * np.cross(a, b)
    ) / (2 * dot(a, np.cross(b, c)))))

    # Along a ray from x, beyond reach(x) is out of the box.
    middle, diagonal = (low + high) / 2, np.linalg.norm(high - low)
    reach = lambda x: np.linalg.norm(x - middle) + diagonal

    def outward(triangle, tetrahedron):
        # The unit normal of a triangle of the convex hull, out of it (away
        # from the fourth vertex of its tetrahedron): the direction of its
        # Voronoi ray.
        p, q, r = points[list(triangle)]
        normal = np.cross(q - p, r - p)
        apex = points[next(v for v in tetrahedron if v not in triangle)]
        normal = -normal if normal @ (apex - p) > 0 else normal
        return normal / np.linalg.norm(normal)

    vertices, index = [], {}
    def vertex(x):
        # The index of point x, the same for the corners shared by faces.
        key = tuple(np.round(x, 6))
        if key not in index:
            index[key] = len(vertices)
            vertices.append(x)
        return index[key]

    triangle_tetrahedra, edge_tetrahedra = {}, {}
    for tetrahedron in tetrahedra:
        for triangle in itertools.combinations(tetrahedron, 3):
            triangle_tetrahedra.setdefault(triangle, []).append(tetrahedron)
        for edge in itertools.combinations(tetrahedron, 2):
            edge_tetrahedra.setdefault(edge, []).append(tetrahedron)

    edges = []
    for triangle, around in triangle_tetrahedra.items():
        if triangle not in levels:
            continue
        start = center[around[0]]
        if len(around) == 2:
            end = center[around[1]]
        else: # on the hull
            end = start + reach(start) * outward(triangle, around[0])
        segment = _clip_segment(start, end, low, high)
        if segment is not None:
            ends = tuple(vertex(x) for x in segment)
            if ends[0] != ends[1]:
                edges.append((ends, levels[triangle]))

    polygons = []
    for edge, around in edge_tetrahedra.items():
        if edge not in levels:
            continue
        # The link of the edge: a cycle, or a path for an edge on the hull,
        # whose ends span the two triangles of the hull at the edge.
        neighbors = {}
        for tetrahedron in around:
            u, v = (vertex for vertex in tetrahedron if vertex not in edge)
            neighbors.setdefault(u, []).append(v)
            neighbors.setdefault(v, []).append(u)
        ends = [u for u, next_to in neighbors.items() if len(next_to) == 1]
        path = [min(ends or neighbors)]
        path.append(neighbors[path[0]][0])
        while len(path) < len(neighbors):
            u, v = neighbors[path[-1]]
            path.append(v if u == path[-2] else u)
        pairs = list(zip(path, path[1:] + ([] if ends else path[:1])))
        ring = [tuple(sorted(edge + pair)) for pair in pairs]
        polygon = [center[tetrahedron] for tetrahedron in ring]
        if ends:
            # The two rays, cut far out of the box, on the lines across them
            # at the distance reach from their starts (in the plane of the
            # polygon, normal to the edge), which meet at a corner unless
            # the rays are parallel.
            rays = [outward(tuple(sorted(edge + (path[k],))), ring[k])
                    for k in (0, -1)]
            far = max(reach(x) for x in polygon)
            first, last = polygon[0] + far * rays[0], polygon[-1] + far * rays[1]
            closing = [last, first]
            if np.linalg.norm(np.cross(*rays)) > 1e-6:
                normal = points[edge[1]] - points[edge[0]]
                closing.insert(1, np.linalg.solve(
                    np.array([rays[0], rays[1], normal]),
                    [rays[0] @ first, rays[1] @ last, normal @ polygon[0]],
                ))
            polygon = polygon + closing
        polygon = _clip_polygon(polygon, low, high)
        cycle = [vertex(x) for x in polygon]
        cycle = [i for k, i in enumerate(cycle) if i != cycle[k - 1]]
        if len(set(cycle)) >= 3:
            polygons.append((cycle, levels[edge]))
    return np.array(vertices).reshape(-1, 3), edges, polygons

def _clip_segment(start, end, low, high):
    # The part of the segment from start to end in the box [low, high], as
    # its two ends, or None (Liang-Barsky).
    first, last = 0.0, 1.0
    step = end - start
    for axis in range(3):
        if step[axis] == 0:
            if not low[axis] <= start[axis] <= high[axis]:
                return None
            continue
        ends = sorted((bound - start[axis]) / step[axis]
                      for bound in (low[axis], high[axis]))
        first, last = max(first, ends[0]), min(last, ends[1])
        if first > last:
            return None
    return start + first * step, start + last * step

def _clip_polygon(polygon, low, high):
    # The part of a planar polygon (a list of points in order) in the box
    # [low, high], cutting it by each face in turn (Sutherland-Hodgman).
    for axis in range(3):
        for bound, side in ((low[axis], 1), (high[axis], -1)):
            polygon = _clip_by_plane(polygon, axis, bound, side)
            if not polygon:
                return []
    return polygon

def _clip_by_plane(polygon, axis, bound, side):
    # The part of the polygon where side * (x[axis] - bound) >= 0.
    def inside(p):
        return side * (p[axis] - bound) >= 0

    def crossing(p, q):
        return p + (q - p) * (bound - p[axis]) / (q[axis] - p[axis])

    clipped = []
    for k, point in enumerate(polygon):
        before = polygon[k - 1]
        if inside(point) != inside(before):
            clipped.append(crossing(before, point))
        if inside(point):
            clipped.append(point)
    return clipped

def _alpha_complex_levels(points, max_radius, min_radius, n_levels):
    # For each simplex of the Delaunay triangulation (as a sorted tuple
    # of point indices), the level at which its dual cell enters the
    # complement of the alpha complex: the first t with alpha > r_t, or
    # None if there is none (alpha <= min_radius). Also returns the radius
    # of each level: max_radius for level 0, and then, with n_levels =
    # None, the alpha value whose cells enter at the level (the radius
    # the balls shrink past), or r_t with n_levels bins.
    st = gd.AlphaComplex(points = points).create_simplex_tree()
    simplices, values = zip(*st.get_simplices())
    alphas = np.sqrt(values) # GUDHI's values are squared radii

    if n_levels is None:
        inside = np.round(alphas[(alphas > min_radius) & (alphas <= max_radius)], 9)
        radii = np.concatenate(([max_radius], np.unique(inside)[::-1][1:]))
        radii = np.append(radii, min_radius) if len(inside) else radii
        scales = np.concatenate(([max_radius], np.unique(inside)[::-1]))
    else:
        radii = scales = np.linspace(max_radius, min_radius, n_levels)
    # radii is decreasing, so the radii below alpha are its last ones.
    first = len(radii) - np.searchsorted(
        radii[::-1], np.round(alphas, 9), side = 'left'
    )
    levels = {
        tuple(sorted(simplex)): int(level) if level < len(radii) else None
        for simplex, level in zip(simplices, first)
    }
    return levels, scales
