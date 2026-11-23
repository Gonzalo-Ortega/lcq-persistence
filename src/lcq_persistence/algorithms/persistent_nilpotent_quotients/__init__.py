"""
Persistent lower central series quotients of a nested filtration of finite
presentations, computed in one incremental sweep.

Instead of running a nilpotent quotient algorithm (such as GAP's nq) from
scratch on the presentation of every filtration level, this package keeps
one consistent weighted nilpotent polycyclic (pc) presentation of the
class-C quotient Q_t = G_t / gamma_{C+1} G_t and updates it level by level:

    first level          Nickel's nilpotent quotient algorithm
    new relators only    normal closure of the new relators in Q_t (a
                         noncommutative Gauss elimination), then quotient
    new generators       eliminated by Tietze moves when a new relator
                         solves them. If some are left, they are genuinely
                         free: the free extension computes Q_t * F by
                         relative layer steps that keep the pc presentation
                         of Q_t and only build the commutators involving the
                         new generators; the relators left are then a
                         normal closure. (The compressed restart, Nickel's
                         algorithm on the pc relations of Q_t plus the new
                         generators and relators, is kept as an option.)

Input: a nested filtration of presentations, as the generators and relators
that enter at each level (C2CWComplex.nested_filtrated_presentations returns
exactly this). A generator is any hashable label, a relator a list of
(generator, exponent) pairs. See persistent_lcs.

Output (PersistentLCS): for every LCS layer L_k = gamma_k / gamma_{k+1} with
k <= C, the abelian groups L_k(G_t) at every level, the integer matrices of
the maps L_k(G_t) -> L_k(G_{t+1}) induced by the inclusions, their barcodes
over Q or F_p, and the graded k[t]-module presentation of a layer, ready for
graded_smith_normal_form.GradedSNF or, with sparse columns, for
graded_smith_normal_form.graded_barcode.

Conventions, as in GAP: [g, h] = g^-1 h^-1 g h and g^h = h^-1 g h. All the
arithmetic is exact, with Python integers.

Modules, each building only on the ones above it:

    words              words in free groups, relator cleaning
    integer_linalg     HNF, Smith normal form, products and ranks
    pc_presentation    PcPresentation: collection from the left
    quotient_system    QuotientSystem and Nickel's nilpotent quotient algorithm
    updates            normal closure, quotient, Tietze moves, restarts
    persistence        layers, maps, barcodes and persistent_lcs

The public names are re-exported here, e.g.
`from lcq_persistence.algorithms.persistent_nilpotent_quotients import persistent_lcs`.
This package is pure Python: it needs neither Sage nor GAP.
"""

from .integer_linalg import (
    HermiteNormalForm,
    ext_gcd,
    is_identity,
    matrix_product,
    matrix_rank,
    smith_form,
)
from .pc_presentation import PcPresentation
from .persistence import (
    INF,
    Layer,
    PersistentLCS,
    generator_images,
    layer,
    layer_map,
    persistent_lcs,
    persistent_lcs_module,
    steps_from_presentations,
)
from .quotient_system import (
    CONJ,
    IMG,
    NEW,
    POW,
    QuotientSystem,
    abelian_start,
    class_step,
    free_extension,
    nilpotent_quotient,
)
from .updates import (
    compressed_restart,
    normal_closure,
    pc_relators,
    quotient,
    tietze_eliminate,
    update,
)
from .words import (
    clean_relators,
    commutator_word,
    cyclically_reduce,
    free_reduce,
    invert_word,
    substitute,
)

__all__ = [
    'CONJ', 'IMG', 'INF', 'NEW', 'POW',
    'HermiteNormalForm', 'Layer', 'PcPresentation', 'PersistentLCS', 'QuotientSystem',
    'abelian_start', 'class_step', 'clean_relators', 'commutator_word',
    'compressed_restart', 'cyclically_reduce', 'ext_gcd', 'free_extension',
    'free_reduce', 'generator_images', 'invert_word', 'is_identity', 'layer',
    'layer_map', 'matrix_product', 'matrix_rank', 'nilpotent_quotient',
    'normal_closure', 'pc_relators', 'persistent_lcs', 'persistent_lcs_module',
    'quotient', 'smith_form', 'steps_from_presentations', 'substitute',
    'tietze_eliminate', 'update',
]
