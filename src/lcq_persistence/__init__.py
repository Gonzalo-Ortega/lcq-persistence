"""
lcq_persistence: persistent lower central series quotients (LCQ barcodes)
of filtered 2-dimensional CW complexes, in pure Python.

A filtered complex X (a C2CWComplex, built by hand, from a GUDHI simplex
tree, or from a filtered group presentation) gives a filtration of
fundamental groups G_t = pi_1(X_t), and for each k >= 1 the persistence
module, over Q, of the layers gamma_k(G_t) / gamma_{k+1}(G_t) of their
lower central series. Layer 1 is H_1; the higher layers tell apart spaces
with the same homology.

    from lcq_persistence import C2CWComplex
    X = C2CWComplex.from_simplex_tree(simplex_tree)
    barcodes = X.lcs_barcodes(max_layer = 3)  # {layer: barcode}
    X.plot_barcodes(max_layer = 3)

Modules:

    c2cw_complex   filtered 2-dimensional CW complexes (C2CWComplex)
    lcs_pipelines  the LCS persistence pipeline, complex -> barcodes
    algorithms     Morse matching, nested presentations of pi1, persistent
                   nilpotent quotients, graded barcodes
    filtrations    Rips and ball-complement filtrations of point clouds
    plotting       plots of point clouds, filtrations and barcodes
    examples       the examples, one filtered complex each
"""

from lcq_persistence.c2cw_complex import C2CWComplex
from lcq_persistence.lcs_pipelines import lcs_barcodes, nested_lcs_persistence

__version__ = '0.1.0'

__all__ = ['C2CWComplex', 'lcs_barcodes', 'nested_lcs_persistence']
