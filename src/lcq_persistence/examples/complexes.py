"""
Handmade filtered CW complexes (tori, projective planes, wedges) and
link-complement filtrations, as C2CWComplex objects. Each function builds a
fresh complex (the matching modifies it). cw_examples.py prints their
barcodes; the tests use them as inputs.
"""

from lcq_persistence import c2cw_complex as cw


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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)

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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)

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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2, )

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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)


def torus_filtration_complex():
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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)

def wedge_filtration_complex():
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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)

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
    return cw.C2CWComplex(cells_0, attaching_maps_1, attaching_maps_2)

# The link-complement filtrations. For each one: its links, from the
# finest (with the most components) to the unknot, in the notation of
# HAP's PureCubicalKnot; the number of generators of the group of each
# level; and the Wirtinger relators of the finest link's group, in its
# generators f_1, f_2, ... (i for f_i and -i for its inverse). Both as
# HAP's KnotGroup(PureCubicalKnot(coords)) computes them (GAP 4.14, HAP
# 1.75: validation/test_against_gap.py checks them). HAP names the
# generators of each coarser link a prefix of the finer one's, so each
# level kills (caps) the generators that drop out: the meridians of the
# removed components.
UNKNOT = [[1, 2], [1, 2]]
UNLINK_2 = [[1, 2], [1, 2], [3, 4], [3, 4]]
UNLINK_3 = [[1, 2], [1, 2], [3, 4], [3, 4], [5, 6], [5, 6]]
HOPF_LINK = [[1, 3], [2, 4], [1, 3], [2, 4]]
CHAIN_LINK = [[1, 3], [2, 5], [1, 3], [4, 6], [2, 5], [4, 6]]
BORROMEAN_RINGS = [[2, 8], [1, 4], [3, 7], [5, 8], [4, 6], [2, 5], [3, 7], [1, 6]]

LINK_FILTRATIONS = {
    'unlinked': ([UNLINK_3, UNLINK_2, UNKNOT], [3, 2, 1], []),
    'linked': (
        [CHAIN_LINK, HOPF_LINK, UNKNOT], [3, 2, 1],
        [[-2, -3, 2, 3], [1, -3, -2, -1, 2, 3]],
    ),
    'borromean': (
        [BORROMEAN_RINGS, UNLINK_2, UNKNOT], [3, 2, 1],
        [[3, -2, -3, -1, 3, 2, -3, -2, 1, 2], [3, 2, -3, 1, 3, -1, -2, 1, -3, -1]],
    ),
}

def link_complement_filtration_complex(name):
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
    return cw.C2CWComplex.from_presentation(n_generators[0], words, caps)

def unlinked_filtration_complex():
    # S^3 minus the 3-component unlink, then the 2-component unlink, then
    # the unknot.
    return link_complement_filtration_complex('unlinked')

def linked_filtration_complex():
    # A (spine of a) regular CW complex for S^3 minus a 3-component chain
    # link, filtered by capping one component's meridian disk at a time
    # down to S^3 minus the 2-component Hopf link, then S^3 minus the
    # unknot. See C2CWComplex.from_presentation for how the relators get
    # turned into a regular complex.
    return link_complement_filtration_complex('linked')

def borromean_filtration_complex():
    # A (spine of a) regular CW complex for S^3 minus the Borromean rings,
    # filtered down to S^3 minus the 2-component unlink, then S^3 minus the
    # unknot.
    return link_complement_filtration_complex('borromean')
