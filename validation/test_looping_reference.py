"""
Tests for the reference implementation, looping_reference.py: filtrations
of finitely presented groups, with the images of the generators of each
level in the next, go

    through looping_lcs_persistence.g (GAP's nq and polycyclic, via libgap)
        to the LCS layers and the maps between them,
    through looping_reference.build_lcs_presentation
        to a graded k[t]-module presentation of each layer,
    and through graded_smith_normal_form.GradedSNF
        to its barcode,

which each test compares with a barcode worked out by hand. Needs Sage,
with the GAP packages nq and polycyclic. Run with

    python3 validation/test_looping_reference.py

or with pytest. This is plain Python run with Sage's Python (not a .sage
file, so there is no preparser): use ** for powers, never ^.
"""

import looping_reference as ref
from sage.all import FreeGroup, libgap
from sage.libs.gap.element import GapElement

from lcq_persistence.algorithms.graded_smith_normal_form import GradedSNF
from lcq_persistence.examples.complexes import LINK_FILTRATIONS

INF = float('inf')


def lcs_barcodes(group_filtration, filtration_images, class_bound, layers):
    """
    {layer: sorted barcode} of a filtration of groups (Sage fp groups or
    libgap groups), given the images of the generators of each level in the
    next. The images must be elements of the next group itself, not of the
    free group it is a quotient of: GAP treats those as different objects
    even when there are no relators.
    """
    groups = [_as_libgap(G) for G in group_filtration]
    images = [[_as_libgap(w) for w in step] for step in filtration_images]
    modules = ref.lcs_persistence_modules(groups, images, layers, class_bound)
    barcodes = {}
    for layer, presentation in zip(layers, modules):
        snf = GradedSNF(*presentation)
        snf.run()
        barcodes[layer] = sorted(snf.barcode())
    return barcodes


def _as_libgap(x):
    return x if isinstance(x, GapElement) else x.gap()


def test_free_group_gains_a_generator_then_a_relator():
    # F(a, b) -> F(a, b, c) -> F(a, b, c) / [a, b]. Layer 2: [a, b] is born
    # at level 1 and dies at 3, when the relator kills it; [a, c] and
    # [b, c] are born at 2 (not hit by the map from level 1) and survive.
    G1 = FreeGroup(2) / []
    G2 = FreeGroup(3) / []
    F3 = FreeGroup(3)
    a, b, _ = F3.gens()
    G3 = F3 / [a * b * a ** -1 * b ** -1]
    a2, b2, _ = G2.gens()
    barcodes = lcs_barcodes(
        [G1, G2, G3], [[a2, b2], list(G3.gens())], class_bound = 3,
        layers = [1, 2, 3],
    )
    assert barcodes[2] == sorted([(1, 3), (2, INF), (2, INF)]), barcodes


def test_torus_filtration():
    # <a> -> F(a, b) -> F(a, b) / [a, b] = Z^2. <a> is abelian, so it has
    # no layer 2: [a, b] is born when b appears, at level 2, and dies at 3,
    # when the relator kills it.
    G1 = FreeGroup(1) / []
    G2 = FreeGroup(2) / []
    F3 = FreeGroup(2)
    a, b = F3.gens()
    G3 = F3 / [a * b * a ** -1 * b ** -1]
    a2, _ = G2.gens()
    barcodes = lcs_barcodes(
        [G1, G2, G3], [[a2], list(G3.gens())], class_bound = 3, layers = [1, 2, 3]
    )
    assert barcodes[2] == [(2, 3)], barcodes


def test_borromean_filtration():
    """
    The link groups of the Borromean rings, the 2-component unlink and the
    unknot, as examples/complexes.py stores them (HAP's KnotGroup):

        borromean  = < f1, f2, f3 |
                       f3 f2^-1 f3^-1 f1^-1 f3 f2 f3^-1 f2^-1 f1 f2,
                       f3 f2 f3^-1 f1 f3 f1^-1 f2^-1 f1 f3^-1 f1^-1 >
        2-unlink   = < f1, f2 | >
        unknot     = < f1 | >

    Each step caps one component, which kills its meridian: f3 -> 1, then
    f2 -> 1, the other generators fixed. Both Borromean relators become
    trivial when f3 = 1 (the Borromean rings are Brunnian), so these are
    homomorphisms, and onto. The maps induced on the layers are then the
    projections of the free Lie rings that forget the brackets with the
    killed generator, and Witt's formula for the ranks of the free Lie
    rings, rank_i(F_n) = (1/i) sum_{d | i} mu(d) n^(i/d), gives the
    barcodes. Both relators have weight >= 3, so they only cut layer 3 at
    level 1, from rank_3(F_3) = 8 down to 6:

        layer 1: ranks 3, 2, 1  ->  (1, 2), (1, 3), (1, inf)
        layer 2: ranks 3, 1, 0  ->  (1, 2), (1, 2), (1, 3)
        layer 3: ranks 6, 2, 0  ->  (1, 2) four times, (1, 3) twice
    """
    _, _, relators = LINK_FILTRATIONS['borromean']
    letters = ['f1', 'f2', 'f3']
    words = [[(letters[abs(letter) - 1], 1 if letter > 0 else -1) for letter in r]
             for r in relators]
    G1 = ref.gap_group(letters, words)
    G2 = ref.gap_group(letters[:2], [])
    G3 = ref.gap_group(letters[:1], [])
    g2 = libgap.GeneratorsOfGroup(G2)
    g3 = libgap.GeneratorsOfGroup(G3)
    images = [
        [g2[0], g2[1], libgap.Identity(G2)], # cap component 3
        [g3[0], libgap.Identity(G3)],        # cap component 2
    ]
    barcodes = lcs_barcodes([G1, G2, G3], images, class_bound = 3, layers = [1, 2, 3])
    assert barcodes == {
        1: sorted([(1, 2), (1, 3), (1, INF)]),
        2: sorted([(1, 2), (1, 2), (1, 3)]),
        3: sorted([(1, 2)] * 4 + [(1, 3)] * 2),
    }, barcodes


TESTS = [
    test_free_group_gains_a_generator_then_a_relator,
    test_torus_filtration,
    test_borromean_filtration,
]


if __name__ == '__main__':
    for test in TESTS:
        test()
        print(f'ok    {test.__name__}')
    print(f'All {len(TESTS)} tests passed.')
