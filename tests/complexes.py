"""
Complexes and point clouds that only the tests use, besides the examples
of lcq_persistence.examples: hand-made filtrations of tori, projective
planes and unlinks, and point clouds for sublevel Rips filtrations.
"""

import numpy as np

from lcq_persistence import C2CWComplex


def big_torus_complex():
    cells_0 = [0, 0, 0, 0]
    attaching_maps_1 = [((0, 1), 0),
                        ((0, 1), 0),
                        ((3, 1), 0),
                        ((3, 1), 0),
                        ((2, 3), 0),
                        ((2, 1), 0),
                        ((2, 1), 0),
                        ((2, 0), 0),
                        ((2, 1), 0),
                        ((2, 0), 1),
                        ((2, 1), 1),
                        ((2, 3), 1),
                        ]
    attaching_maps_2 = [(((4, 1), (2, 1), (8, -1)), 0),
                        (((0, 1), (8, -1), (7, 1)), 2),
                        (((7, -1), (6, 1), (1, -1)), 2),
                        (((6, 1), (2, -1), (11, -1)), 2),
                        (((11, 1), (3, 1), (10, -1)), 2),
                        (((10, 1), (1, -1), (9, -1)), 2),
                        (((9, 1), (0, 1), (5, -1)), 3),
                        (((5, 1), (3, -1), (4, -1)), 3),
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def small_squared_torus_complex():
    cells_0 = [0, 0, 0, 0]
    attaching_maps_1 = [((1, 3), 0),
                        ((0, 1), 0),
                        ((0, 1), 0),
                        ((0, 2), 0),
                        ((0, 2), 0),
                        ((2, 3), 0),
                        ((1, 3), 0),
                        ((2, 3), 0),
                        ]
    attaching_maps_2 = [(((6, 1), (1, 1), (3, -1), (7, -1)), 1),
                        (((7, 1), (4, 1), (1, -1), (0, -1)), 1),
                        (((0, 1), (2, 1), (4, -1), (5, -1)), 1),
                        (((5, 1), (3, 1), (2, -1), (6, -1)), 1),
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def small_squared_not_RP2_complex():
    cells_0 = [0, 0, 0, 0]
    attaching_maps_1 = [((1, 3), 0),
                        ((0, 1), 0),
                        ((0, 1), 0),
                        ((0, 2), 0),
                        ((0, 2), 0),
                        ((2, 3), 0),
                        ((1, 3), 0),
                        ((2, 3), 0),
                        ]
    attaching_maps_2 = [(((6, 1), (1, 1), (3, -1), (7, -1)), 1),
                        (((7, 1), (4, 1), (2, -1), (0, -1)), 1),
                        (((0, 1), (1, 1), (3, -1), (5, -1)), 1),
                        (((5, 1), (4, 1), (2, -1), (6, -1)), 1),
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2, )


def simplicial_RP2_complex():
    cells_0 = [0, 0, 0, 0, 0, 0]
    attaching_maps_1 = [((1, 3), 0),
                        ((0, 4), 0),
                        ((0, 5), 0),
                        ((0, 1), 0),
                        ((0, 2), 0),
                        ((0, 3), 0),
                        ((3, 4), 0),
                        ((2, 3), 0),
                        ((1, 2), 0),
                        ((1, 5), 0),
                        ((4, 5), 0),
                        ((3, 5), 0),
                        ((2, 5), 0),
                        ((2, 4), 0),
                        ((1, 4), 0),
                        ]
    attaching_maps_2 = [(((0, 1), (11, 1), (9, -1)), 1),
                        (((9, 1), (2, 1), (3, -1)), 1),
                        (((10, 1), (1, 1), (2, -1)), 1),
                        (((6, 1), (5, 1), (1, -1)), 1),
                        (((7, 1), (4, 1), (5, -1)), 1),
                        (((8, 1), (3, 1), (4, -1)), 1),
                        (((7, 1), (12, 1), (11, -1)), 1),
                        (((12, 1), (10, 1), (13, -1)), 1),
                        (((8, 1), (14, 1), (13, -1)), 1),
                        (((14, 1), (6, 1), (0, -1)), 1),
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def unlinked_handmade_filtration_complex():
    # The complement groups of the 3-component unlink, the 2-component
    # unlink and the unknot (F3 -> F2 -> F1, as in
    # unlinked_filtration_complex) as a presentation complex: a "star" graph (one
    # center vertex x0, three leaves x1,x2,x3) with, per leaf i, a tree
    # edge t_i = x0-xi and a parallel "companion" edge g_i = x0-xi. Each
    # tree edge collapses onto its leaf during Morse matching, leaving
    # each companion edge g_i as the free generator fi. Unlink groups
    # have no relators, so the group at level 0 is just the
    # free group on f1,f2,f3 -- capping (killing) f3 then f2 at levels 1
    # and 2 reproduces the F3 -> F2 -> F1 sequence of HAP's KnotGroup.
    cells_0 = [0, 0, 0, 0]
    attaching_maps_1 = [((0, 1), 0), # t1 -> 0
                        ((0, 2), 0), # t2 -> 1
                        ((0, 3), 0), # t3 -> 2
                        ((0, 1), 0), # g1 (= f1) -> 3
                        ((0, 2), 0), # g2 (= f2) -> 4
                        ((0, 3), 0), # g3 (= f3) -> 5
                        ]
    attaching_maps_2 = [(((2, 1), (5, -1)), 1), # cap f3: t3 - g3
                        (((1, 1), (4, -1)), 2), # cap f2: t2 - g2
                        ]
    return C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def torus_grid_point_cloud(n_u = 16, n_v = 7, R = 100, r = 50,
                            noise = 0, seed = 0):
    # n_u * n_v points on an evenly spaced grid of angles on the torus:
    # n_u around the central hole (angle u), n_v around the tube (angle v),
    # plus optional uniform noise in [-noise/2, noise/2] per coordinate.
    # Unlike torus_point_cloud, the spacing is regular, so the Rips
    # complex reliably becomes a torus: with the defaults, for
    # max_edge_length in [70, 94] the last level has pi1 = Z^2 (checked
    # with an independent spanning-tree presentation in GAP), so exactly
    # two infinite H_1 / lcq_1 bars, with ~2000 (at 70) to ~6000 (at 94)
    # simplices. Random clouds (torus_point_cloud) of up to 120 points
    # never get there: they end as a punctured torus, pi1 = F2, which has
    # the same H_1 = Z^2 but one extra infinite lcq_2 bar.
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
