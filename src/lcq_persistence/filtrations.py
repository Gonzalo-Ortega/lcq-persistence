"""
Filtrations of point clouds with integer levels, as C2CWComplex takes them:

    rips_simplex_tree             Rips filtrations (by scale, or grown from a
                                  base point), as GUDHI simplex trees, for
                                  C2CWComplex.from_simplex_tree
    alpha_complement_filtration   the complement of the union of balls
                                  around points of R^3 as the radius
                                  shrinks, as the arguments of C2CWComplex
    alpha_complement_persistence  its persistent homology (GUDHI, by
                                  Alexander duality)
"""

import itertools

import gudhi as gd
import numpy as np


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
    # its H_1 is an independent check of the lcq_1 barcode of the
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
