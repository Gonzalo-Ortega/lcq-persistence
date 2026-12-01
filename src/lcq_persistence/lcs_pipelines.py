"""
The LCS persistence pipeline of a filtered C2CWComplex, from the complex to
its barcodes:

    1. a discrete Morse matching that only pairs cells of the same level
       (algorithms/morse_matching.py),
    2. the nested presentations of the fundamental groups it gives
       (algorithms/persistent_fundamental_group.py),
    3. their LCS layers and the maps between them, from one incremental
       sweep of persistent nilpotent quotients
       (algorithms/persistent_nilpotent_quotients/),
    4. the barcode of each layer, by a sparse column reduction of its
       graded module presentation (graded_smith_normal_form.graded_barcode).

    lcs_barcodes            the barcodes of layers 1, ..., max_layer
    nested_lcs_persistence  the barcode of one layer

Both return barcodes in GUDHI's format and keep the wall-clock time of each
stage in X.timings. The barcodes are over Q by default; with p = a prime,
they are those of the layers tensored with F_p, which also see the p-torsion
of the layers (as homology with coefficients in F_p sees the p-torsion of
H_1). The C2CWComplex methods with the same names call these functions.
"""

from time import perf_counter

from lcq_persistence.algorithms import morse_matching
from lcq_persistence.algorithms import persistent_fundamental_group as pi1
from lcq_persistence.algorithms.graded_smith_normal_form import graded_barcode
from lcq_persistence.algorithms.persistent_nilpotent_quotients import persistent_lcs


def sort_barcode(barcode):
    """
    Sorts a barcode [(dimension, (birth, death)), ...] the way GUDHI's
    SimplexTree.persistence() does: by dimension, highest first, then by
    length (death - birth), longest first -- infinite bars first. Ties go
    by birth. With the same order as GUDHI's output, GUDHI's plots (which
    re-sort by birth only, keeping the input order among equal births)
    draw equal barcodes identically.
    """
    return sorted(
        barcode,
        key = lambda bar: (-bar[0], -(bar[1][1] - bar[1][0]), bar[1][0]),
    )


def nested_lcs_persistence(X, lcq_level = 2, verbose = False,
                           print_timings = False, p = 0):
    """
    The barcode of the LCS layer gamma_k / gamma_{k+1} of X, k = lcq_level,
    as [(k, (birth, death)), ...], over Q (p = 0) or F_p (p prime).
    """
    return nested_lcs_barcodes(
        X, [lcq_level], verbose = verbose, print_timings = print_timings, p = p
    )[lcq_level]


def lcs_barcodes(X, max_layer = 2, verbose = False, print_timings = False, p = 0):
    """
    The LCS barcodes of every layer 1, ..., max_layer, as a dict
    {layer: barcode}, over Q (p = 0) or F_p (p prime). Matching,
    presentations and nilpotent quotients (of class max_layer) are computed
    once for all layers; only the graded barcode runs once per layer.
    """
    return nested_lcs_barcodes(
        X, range(1, max_layer + 1), verbose = verbose,
        print_timings = print_timings, p = p,
    )


def nested_lcs_barcodes(X, layers, verbose = False, print_timings = False, p = 0):
    # The pipeline for the given layers, {layer: barcode}: one sweep of
    # persistent_lcs up to class max(layers) gives every layer.
    layers = list(layers)
    X.timings = {}

    start = perf_counter()
    morse_matching.generate_matching(X, same_level = True)
    X.timings['matching'] = perf_counter() - start
    if verbose:
        X.print_matchings()

    if verbose:
        print("Compute persistent pi1 (nested presentations)")
    start = perf_counter()
    generators, relators = pi1.nested_filtrated_presentations(X, verbose = verbose)
    X.timings['pi1'] = perf_counter() - start

    if verbose:
        print("Compute lcq modules (persistent nilpotent quotients)")
    start = perf_counter()
    result = persistent_lcs(
        generators, relators, class_bound = max(layers), verbose = verbose
    )
    modules = [result.graded_presentation(layer, sparse = True, p = p)
               for layer in layers]
    X.timings['lcq'] = perf_counter() - start

    if verbose:
        print("Compute graded barcodes")
    start = perf_counter()
    barcodes = {}
    for layer, (row_degrees, col_degrees, columns, _, _) in zip(layers, modules):
        bars = graded_barcode(row_degrees, col_degrees, columns, p = p)
        # Same format as GUDHI's st.persistence(), so its plotting
        # functions can be used: (layer, (birth, death)). The LCS module
        # counts levels from 1, the CW/simplex tree filtration from 0,
        # hence the -1.
        barcodes[layer] = sort_barcode([
            (layer, (birth - 1, death - 1)) for birth, death in bars
        ])
    X.timings['snf'] = perf_counter() - start

    if print_timings:
        _print_timings(X.timings)

    return barcodes


def _print_timings(timings):
    print(f"  Generate matching:        {timings['matching']:8.3f} s")
    print(f"  Persistent pi1:           {timings['pi1']:8.3f} s")
    print(f"  lcq modules:              {timings['lcq']:8.3f} s")
    print(f"  Graded barcode:           {timings['snf']:8.3f} s")
