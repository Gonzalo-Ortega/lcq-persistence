"""
The reference implementation that lcq_persistence is checked against: the
looping pipeline, which runs GAP's nilpotent quotient program nq from
scratch at every level of the filtration.

    generate_matching    the discrete Morse matching as first written,
                         with the acyclicity of the whole modified Hasse
                         diagram checked by Sage's DiGraph
    filtrated_fundamental_group_with_images
                         one Sage fp group per level, and the images of the
                         generators of each level in the next
    lcs_persistence_modules
                         the graded k[t]-module presentations of the LCS
                         layers, from GAP's nq and polycyclic
                         (looping_lcs_persistence.g)
    looping_lcs_barcodes, looping_lcs_persistence
                         the whole pipeline, complex -> barcode, in the
                         format of lcq_persistence.lcs_barcodes
    gap_group            a GAP fp group from generators and relators

It shares with lcq_persistence only the cell complex, the solving of the
matched 1-cells and the graded barcode: the matching, the presentations and
the nilpotent quotients are computed independently. Needs Sage, with the
GAP packages nq and polycyclic.
"""

import os
from fractions import Fraction
from time import perf_counter

from sage.all import DiGraph, FreeGroup, Integer, libgap, prod

from lcq_persistence.algorithms.graded_smith_normal_form import (
    graded_barcode,
    matrix_columns,
)
from lcq_persistence.algorithms.persistent_fundamental_group import (
    _reduced_word,
    _solve_matched_1_cell,
)
from lcq_persistence.lcs_pipelines import sort_barcode

GAP_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        'looping_lcs_persistence.g')


def load_gap_code():
    """
    Reads looping_lcs_persistence.g into Sage's libgap, once, after loading
    the GAP packages nq and polycyclic (RuntimeError if one is missing).
    """
    if libgap.eval('IsBound(LCSNilpotentQuotientData)').sage():
        return
    for name in ('nq', 'polycyclic'):
        libgap.LoadPackage(name)
        if not libgap.eval(f'IsPackageLoaded("{name}")').sage():
            raise RuntimeError(
                f'the GAP package {name} cannot be loaded by the GAP of Sage: '
                'install it in a pkg directory that GAP searches, such as '
                '~/.gap/pkg (see validation/README.md)'
            )
    libgap.Read(GAP_FILE)


def gap_group(letters, relators):
    """GAP fp group on letters (in this order) with the given relators,
    lists of (letter, exponent) pairs."""
    letters = list(letters)
    index = {x: i for i, x in enumerate(letters)}
    F = libgap.FreeGroup(len(letters))
    gens = libgap.GeneratorsOfGroup(F)
    rels = []
    for r in relators:
        w = libgap.Identity(F)
        for x, e in r:
            w = w * gens[index[x]] ** e
        rels.append(w)
    return F / rels


# ---------------------------------------------------------------------
# Discrete Morse matching, as first written
# ---------------------------------------------------------------------

def generate_matching(X, same_level = False):
    # The same pairs as lcq_persistence.algorithms.morse_matching, which
    # checks the acyclicity of each new pair locally instead.
    by_count = lambda cell: cell.count
    component = {}

    def find(v):
        component.setdefault(v, v)
        while component[v] is not v:
            component[v] = component[component[v]]
            v = component[v]
        return v

    digraph = DiGraph()

    for level in range(X.filtration_levels + 1):

        for cell in sorted(
            X.filtration_unmatched_1_cells[level], key = by_count
        ):
            a, b = (face for face, _ in cell.boundary_cells)
            root_a, root_b = find(a), find(b)
            if root_a is root_b:
                continue # closes a loop: stays unmatched for now
            _reroot(b)
            b.matched = cell
            cell.matched = b
            component[root_b] = root_a
            X.filtration_matched_1_cells_with_0_cells[level].add(cell)
            X.filtration_unmatched_1_cells[level].remove(cell)

        for cell in sorted(
            X.filtration_unmatched_2_cells[level], key = by_count
        ):
            faces = [face for face, _ in cell.boundary_cells]
            for face in faces:
                digraph.add_edge(cell, face)
            for face in faces:
                if face.matched is not None or faces.count(face) != 1:
                    continue
                if same_level and face.filtration_level != level:
                    continue
                digraph.reverse_edge(cell, face)
                if digraph.is_directed_acyclic():
                    face.matched = cell
                    cell.matched = face
                    X.filtration_matched_1_cells_with_2_cells[level].add(face)
                    X.filtration_unmatched_2_cells[level].remove(cell)
                    if face.filtration_level == level:
                        X.filtration_unmatched_1_cells[level].remove(face)
                    break
                digraph.reverse_edge(face, cell)


def _reroot(vertex):
    path = []
    while vertex.matched is not None:
        edge = vertex.matched
        path.append((vertex, edge))
        vertex = next(face for face, _ in edge.boundary_cells if face is not vertex)
    for vertex, edge in reversed(path):
        other = next(face for face, _ in edge.boundary_cells if face is not vertex)
        other.matched = edge
        edge.matched = other
    if path:
        path[0][0].matched = None


# ---------------------------------------------------------------------
# Persistent fundamental group, one Sage fp group per level
# ---------------------------------------------------------------------

def filtrated_fundamental_group_with_images(X, fil = None, verbose = False):
    """
    The fundamental groups of the levels of X, as Sage fp groups, from the
    matching of generate_matching(X) (of any kind), and filtration_images:
    filtration_images[t] has one entry per generator of groups[t] (in
    groups[t]'s own gens() order), each an element of groups[t+1] itself
    (not of the underlying free group).
    """
    S = set()
    R_raw = []
    groups = []
    filtration_images = []
    order_by_level = []
    if fil is None:
        fil = X.filtration_levels

    for f in range(fil+1):

        for cell in sorted(
            X.filtration_unmatched_2_cells[f], key = lambda c: c.count
        ):
            R_raw.append(cell.boundary_cells)

        for cell in X.filtration_matched_1_cells_with_0_cells[f]:
            cell.equivalence = '1'

        for cell in X.filtration_matched_1_cells_with_2_cells[f]:
            _solve_matched_1_cell(cell)

        for cell in set(X.filtration_unmatched_1_cells[f]):
            S.add(cell)

        S = {x for x in S if not isinstance(x.equivalence, list)}
        # Re-flatten from the untouched Cell-object relators every
        # level (not from last level's flattened strings): a relator
        # that flattened down to a bare generator name at an earlier
        # level would otherwise be stuck with that name forever, even
        # after that generator itself gets eliminated at a later
        # level -- _reduced_word can't recurse back through a plain
        # string, only through a live Cell's .equivalence. For the same
        # reason the reduced words of the solved cells are kept for this
        # level only: in this matching a later level can solve a cell
        # that this level's words still name.
        words = {}
        R = [_reduced_word(item, words) for item in R_raw]

        order = sorted(S, key = lambda c: c.count)
        F = FreeGroup(names=[c.name for c in order])
        free_gens = dict(zip([c.name for c in order], F.gens(), strict=True))
        relations = [
            prod(free_gens[str(e)]**Integer(sign) for e, sign in rel)
            for rel in R
        ]
        G = F / relations
        quotient_elem = {name: G(elt) for name, elt in free_gens.items()}

        groups.append(G)
        order_by_level.append(order)

        if f > 0:
            images = []
            for cell in order_by_level[f-1]:
                if cell.name in quotient_elem:
                    images.append(quotient_elem[cell.name])
                else:
                    # cell was eliminated at this level (or earlier, via
                    # a chain of same-level eliminations) -- flatten its
                    # word fresh, now that ALL of this level's
                    # eliminations are settled, so it resolves only to
                    # names still live in this level's free_gens.
                    word = _reduced_word(cell.equivalence, words)
                    if word:
                        free_word = prod(
                            free_gens[n]**Integer(sign) for n, sign in word
                        )
                    else:
                        free_word = F.one()
                    images.append(G(free_word))
            filtration_images.append(images)

        if verbose:
            print(str(f) + ': ' + str(G))

    return groups, filtration_images


# ---------------------------------------------------------------------
# LCS layers with GAP's nq, from scratch at every level
# ---------------------------------------------------------------------

def build_lcs_presentation(ranks_by_t, torsion_by_t, maps_by_t):
    """
    The graded k[t]-module presentation of one LCS layer, over Q (torsion
    dropped):

    ranks_by_t   : list of length N, ranks_by_t[t] = free rank of layer at
                   filtration level t+1 (0-indexed list, level = t+1)
    torsion_by_t : list of length N, torsion_by_t[t] = RelativeOrdersOfPcp
                   list for that level's layer (used only to know which
                   coordinates are free)
    maps_by_t    : list of length N-1; maps_by_t[t] is the FULL (untensored)
                   integer connecting matrix from level t+1 to level t+2,
                   as returned by LCSInducedMaps for this layer -- i.e. a
                   list of rows, one per (possibly-torsion) generator of
                   level t+1's layer, each row being that generator's
                   coordinates in level t+2's full pcp basis.

    Generators: a basis of the free part of every level, at its degree t;
    relations r_{t,j} = t*e_{t,j} - sum_k c_{jk} e_{t+1,k}, at degree t+1.
    Returns (row_degrees, col_degrees, matrix, row_labels, col_labels),
    ready for GradedSNF.
    """
    N = len(ranks_by_t)
    assert len(torsion_by_t) == N
    assert len(maps_by_t) == N - 1

    # free-coordinate re-indexing from "full pcp index" to "free-only
    # index" (maps_by_t is in the FULL pcp basis, torsion included)
    free_index_of = []
    for t in range(N):
        idx_map = {}
        for full_idx, order in enumerate(torsion_by_t[t]):
            if order == 0:
                idx_map[full_idx] = len(idx_map)
        free_index_of.append(idx_map)

    row_degrees, row_labels = [], []
    row_index = {}
    for t in range(N):
        for j in range(ranks_by_t[t]):
            row_index[(t, j)] = len(row_degrees)
            row_degrees.append(t + 1)          # birth time = degree
            row_labels.append(f"L(t={t+1},{j+1})")

    col_degrees, col_labels = [], []
    col_index = {}
    for t in range(N - 1):
        for j in range(ranks_by_t[t]):
            col_index[(t, j)] = len(col_degrees)
            col_degrees.append(t + 2)          # relation born one step later
            col_labels.append(f"r(t={t+1},{j+1})")

    M = [[Fraction(0)] * len(col_degrees) for _ in row_degrees]
    for t in range(N - 1):
        conn = maps_by_t[t]
        for full_i, free_i in free_index_of[t].items():
            col = col_index[(t, free_i)]
            M[row_index[(t, free_i)]][col] += 1 # the "t * e_{t,j}" term
            for full_k, coeff in enumerate(conn[full_i]):
                coeff = int(coeff)
                if coeff == 0 or full_k not in free_index_of[t + 1]:
                    continue # zero, or a torsion coordinate (dropped)
                free_k = free_index_of[t + 1][full_k]
                M[row_index[(t + 1, free_k)]][col] -= coeff

    return row_degrees, col_degrees, M, row_labels, col_labels


def lcs_persistence_modules(group_filtration, filtration_images, layers,
                            class_bound):
    """
    The graded k[t]-module presentations of the LCS layers `layers` of a
    filtration of finitely presented groups, as build_lcs_presentation
    returns them, in the order of layers.

    group_filtration   : list of libgap fp groups G_1, ..., G_N
    filtration_images  : list of length N-1; filtration_images[t] is a
                         list of libgap words in G_{t+1}'s generators,
                         one per generator of G_t, describing the
                         filtration homomorphism G_t -> G_{t+1}
    class_bound        : the nilpotency class of the quotients computed
                         with NqEpimorphismNilpotentQuotient (>= max(layers))

    The nilpotent quotients and the induced maps are computed once in GAP.
    """
    load_gap_code()
    N = len(group_filtration)
    assert len(filtration_images) == N - 1
    assert class_bound >= max(layers)

    datas = [
        libgap.LCSNilpotentQuotientData(G, class_bound)
        for G in group_filtration
    ]
    maps = [
        libgap.LCSInducedMaps(datas[t], filtration_images[t], datas[t + 1],
                              class_bound)
        for t in range(N - 1)
    ]
    ranks = [libgap.LCSData_Ranks(d).sage() for d in datas]
    torsions = [libgap.LCSData_Torsion(d).sage() for d in datas]
    all_maps = [m.sage() for m in maps]

    presentations = []
    for layer in layers:
        presentations.append(build_lcs_presentation(
            [int(r[layer - 1]) for r in ranks],
            [[int(v) for v in tor[layer - 1]] for tor in torsions],
            [[[int(v) for v in row] for row in m[layer - 1]] for m in all_maps],
        ))
    return presentations


def lcs_persistence_module(group_filtration, filtration_images, layer,
                           class_bound = None):
    """lcs_persistence_modules for a single layer."""
    return lcs_persistence_modules(group_filtration, filtration_images, [layer],
                                   class_bound or layer)[0]


# ---------------------------------------------------------------------
# The whole pipeline
# ---------------------------------------------------------------------

def looping_lcs_barcodes(X, layers, verbose = False, matching = None):
    """
    {layer: barcode} of the LCS layers of a filtered C2CWComplex X, in the
    format of lcq_persistence.lcs_barcodes: the default (cross-level) Morse
    matching, one Sage fp group per level, GAP's nq from scratch at every
    level, graded barcode. Wall-clock time of each step in X.timings, with
    the keys of lcq_persistence. matching is the function computing the
    matching, generate_matching above by default.
    """
    layers = list(layers)
    X.timings = {}

    start = perf_counter()
    (matching or generate_matching)(X)
    X.timings['matching'] = perf_counter() - start

    start = perf_counter()
    groups, filtration_images = filtrated_fundamental_group_with_images(
        X, verbose = verbose
    )
    group_filtration = [g.gap() for g in groups]
    filtration_images_gap = [
        [image.gap() for image in level_images]
        for level_images in filtration_images
    ]
    X.timings['pi1'] = perf_counter() - start

    start = perf_counter()
    modules = [
        (rows, cols, matrix_columns(M, len(cols)))
        for rows, cols, M, _, _ in lcs_persistence_modules(
            group_filtration, filtration_images_gap, layers, max(layers)
        )
    ]
    X.timings['lcq'] = perf_counter() - start

    start = perf_counter()
    barcodes = {}
    for layer, (row_degrees, col_degrees, columns) in zip(layers, modules):
        bars = graded_barcode(row_degrees, col_degrees, columns)
        # The LCS module counts levels from 1, the complex from 0.
        barcodes[layer] = sort_barcode([
            (layer, (birth - 1, death - 1)) for birth, death in bars
        ])
    X.timings['snf'] = perf_counter() - start
    return barcodes


def looping_lcs_persistence(X, lcq_level = 2, verbose = False, matching = None):
    """The barcode of one LCS layer, as lcq_persistence.nested_lcs_persistence."""
    return looping_lcs_barcodes(
        X, [lcq_level], verbose = verbose, matching = matching
    )[lcq_level]
