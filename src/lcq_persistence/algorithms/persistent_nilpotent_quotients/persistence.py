"""
Layers, maps and barcodes: the persistent LCS of a nested filtration of
presentations, swept level by level (persistent_lcs).
"""

from itertools import pairwise
from time import perf_counter

from .integer_linalg import (
    SparseMatrix,
    check_field,
    is_identity,
    matrix_rank,
    smith_form,
    sparse_matrix,
)
from .quotient_system import nilpotent_quotient
from .updates import update
from .words import clean_relators

INF = float('inf')


class Layer:
    """
    gamma_k / gamma_{k+1} at one level: the pc generators of weight k
    (generators), the rows of its relation matrix in them (relations, one
    per generator of finite relative order), and their Smith data
    (invariants, V, Vinv). invariants[j] = 0 means a free Smith generator;
    the Smith coordinates of a vector x in the pc generators are x V.
    V = Vinv = None for a layer without relations, whose Smith basis is
    the pc basis (layers can have thousands of generators).
    """

    def __init__(self, generators, relations, invariants, V, Vinv):
        self.generators = generators
        self.relations = relations
        self.invariants = invariants
        self.V = V
        self.Vinv = Vinv
        # the Smith basis is the pc basis (no relations, or diagonal ones)
        self.pc_basis = V is None or is_identity(V)

    def abelian_invariants(self):
        """Invariant factors, GAP style: torsion first, then a 0 per Z."""
        torsion = [d for d in self.invariants if d > 1]
        return sorted(torsion) + [0] * self.invariants.count(0)

    def basis(self, p = 0):
        """Smith generators of the layer tensored with Q (p = 0) or F_p."""
        return [j for j, d in enumerate(self.invariants)
                if d == 0 or (p and d % p == 0)]


def layer(qs, k):
    pc = qs.pc
    generators = [g for g in range(pc.n) if pc.weights[g] == k]
    column = {g: i for i, g in enumerate(generators)}
    rows = []
    for g in generators:
        if pc.rel_orders[g]:
            row = [0] * len(generators)
            row[column[g]] = pc.rel_orders[g]
            for h, e in pc.power[g]:
                if pc.weights[h] == k:
                    row[column[h]] -= e
            rows.append(row)
    if not rows:
        return Layer(generators, rows, [0] * len(generators), None, None)
    invariants, V, Vinv = smith_form(rows, len(generators))
    return Layer(generators, rows, invariants, V, Vinv)


def generator_images(qs_old, qs_new):
    """
    Image in qs_new of every pc generator of qs_old, by evaluating its tree
    with qs_new.sigma (the letters of qs_old are letters of qs_new).
    """
    pc = qs_new.pc
    cache = {}

    def image(tree):
        value = cache.get(tree)
        if value is None:
            if tree[0] == 'x':
                value = qs_new.sigma[tree[1]]
            else:
                value = pc.commutator(image(tree[1]), image(tree[2]))
            cache[tree] = value
        return value
    return [image(tree) for tree in qs_old.trees]


def layer_map(weights, images, k, source, target):
    """
    Integer matrix of L_k(old) -> L_k(new) in the pc generators, one row per
    source generator: the weight-k part of its image (images from
    generator_images, weights those of the new pc presentation). A
    SparseMatrix: the maps are close to the identity.
    """
    column = {g: j for j, g in enumerate(target.generators)}
    rows = []
    for g in source.generators:
        row = {}
        for h, e in images[g]:
            if weights[h] < k:
                raise AssertionError('a generator of weight k maps outside gamma_k')
            if weights[h] == k:
                row[column[h]] = e
        rows.append(row)
    return SparseMatrix(rows, len(target.generators))


def barcode_from_maps(dims, matrices, p = 0):
    """
    Barcode of the persistence module over Q (p = 0) or F_p with the
    dimensions dims[t] and the maps matrices[t]: level t -> t + 1 (as
    PersistentLCS.field_maps returns them), from its rank invariant: a
    sorted list of (birth, death), degrees 1..T, death = inf.

    Only the levels where the module changes count: the first one and
    every level whose map from the previous one is not the identity. The
    ranks are those of the composite maps between them, so the thousands
    of unchanged levels of a fine filtration cost nothing.
    """
    T = len(dims)
    kept = [0] + [t + 1 for t in range(T - 1)
                  if not (dims[t] == dims[t + 1] and matrices[t].is_identity())]
    m = len(kept)
    rank = {}
    for i in range(m):
        rank[i, i] = dims[kept[i]]
        M = None
        for j in range(i + 1, m):
            # kept[j - 1] -> kept[j]: identities, then the map into kept[j]
            step = matrices[kept[j] - 1]
            M = step if M is None else M @ step
            if p:
                M = SparseMatrix([{c: x % p for c, x in row.items() if x % p}
                                  for row in M.rows], M.ncols)
            rank[i, j] = matrix_rank(M.rows, p)
            if rank[i, j] == 0:
                break
    r = lambda i, j: rank.get((i, j), 0) if 0 <= i and j < m else 0
    bars = []
    for b in range(m):
        for d in range(b + 1, m + 1):
            count = r(b, d - 1) - r(b, d) - r(b - 1, d - 1) + r(b - 1, d)
            bars += [(kept[b] + 1, kept[d] + 1 if d < m else INF)] * count
    return sorted(bars)


class PersistentLCS:
    """
    Result of persistent_lcs. For levels t = 0, ..., T-1 and layers
    k = 1, ..., class_bound:

        layers[t][k]   Layer: the group L_k(G_t) and its Smith data
        maps[t][k]     integer matrix (SparseMatrix) of L_k(G_t) -> L_k(G_{t+1})
                       in the pc generators, one row per source generator;
                       an unchanged level shares layers[t] and has the
                       identity
        steps[t]       how level t was computed: 'full', 'unchanged',
                       'closure' or 'restart'
        quotients[t]   the QuotientSystem of level t (keep_quotients = True)

    Barcodes and graded presentations use degrees 1, ..., T for the levels,
    as GradedSNF does.
    """

    def __init__(self, class_bound, labels):
        self.class_bound = class_bound
        self.labels = labels # letter id -> generator label
        self.letter_id = {x: i for i, x in enumerate(labels)}
        self.layers = []
        self.maps = []
        self.steps = []
        self.quotients = []
        self.timings = []

    def evaluate(self, t, word):
        """
        Image in G_t / gamma_{C+1} of a word in the generators (list of
        (label, exponent)), as a sparse normal word of the pc presentation
        quotients[t].pc. Needs keep_quotients = True.
        """
        return self.quotients[t].evaluate([(self.letter_id[x], e) for x, e in word])

    def lower_central_factors(self, t):
        """Abelian invariants of the layers of level t, as GAP's
        LowerCentralFactors (trailing trivial layers omitted)."""
        factors = [self.layers[t][k].abelian_invariants()
                   for k in range(1, self.class_bound + 1)]
        while factors and not factors[-1]:
            factors.pop()
        return factors

    def _check_layer(self, k):
        if not 1 <= k <= self.class_bound:
            raise ValueError(f'layer {k} is not in 1..{self.class_bound}')

    def smith_map(self, t, k):
        """L_k(G_t) -> L_k(G_{t+1}) in Smith coordinates (rows: source)."""
        source, target = self.layers[t][k], self.layers[t + 1][k]
        M = self.maps[t][k]
        if source is target: # an unchanged level: the identity
            return M
        if not source.pc_basis:
            M = sparse_matrix(source.Vinv, len(source.generators)) @ M
        if not target.pc_basis:
            M = M @ sparse_matrix(target.V, len(target.generators))
        return M

    def field_maps(self, k, p = 0):
        """
        The layer as a persistence module over Q (p = 0) or F_p: the
        dimensions of L_k(G_t) (x) F and the matrices of the maps between
        them in the Smith bases (rows: source), as SparseMatrix. Unchanged
        levels share their layer, so their maps are one shared identity.
        """
        self._check_layer(k)
        check_field(p)
        bases, basis_of, identities = [], {}, {}
        for levels in self.layers:
            if id(levels[k]) not in basis_of:
                basis_of[id(levels[k])] = levels[k].basis(p)
            bases.append(basis_of[id(levels[k])])
        matrices = []
        for t in range(len(self.maps)):
            if self.layers[t][k] is self.layers[t + 1][k]:
                n = len(bases[t])
                if n not in identities:
                    identities[n] = SparseMatrix.make_identity(n)
                matrices.append(identities[n])
                continue
            S = self.smith_map(t, k)
            column = {j: c for c, j in enumerate(bases[t + 1])}
            rows = []
            for i in bases[t]:
                row = {}
                for j, x in S.rows[i].items():
                    x = x % p if p else x
                    if x and j in column:
                        row[column[j]] = x
                rows.append(row)
            matrices.append(SparseMatrix(rows, len(bases[t + 1])))
        return [len(b) for b in bases], matrices

    def barcode(self, k, p = 0):
        """
        Barcode of layer k over Q (p = 0) or F_p from the rank invariant:
        a sorted list of (birth, death), degrees 1..T, death = inf. It
        does not use graded_presentation, so it checks graded_barcode. See
        barcode_from_maps.
        """
        return barcode_from_maps(*self.field_maps(k, p), p)

    def graded_presentation(self, k, sparse = False, p = 0):
        """
        Graded k[t]-module presentation of layer k over k = Q (p = 0) or
        F_p, ready for GradedSNF(row_degrees, col_degrees, matrix,
        row_labels, col_labels) over Q: a generator at degree t+1 for every
        basis element of L_k(G_t) (x) k (field_maps), and a relation at
        degree t+2 for every generator e of a level t < T-1: t*e - (image
        of e in the next level). With sparse = True, the matrix is replaced
        by its columns, as dicts row -> coefficient, for
        graded_smith_normal_form.graded_barcode (large layers have tens of
        thousands of rows and columns), which also reduces over F_p:
        graded_barcode(..., p = p). Over F_p the coefficients are reduced
        modulo p.

        Only the levels where the layer changes are kept: the first one and
        every level whose map from the previous one is not an isomorphism.
        A run of isomorphisms has no births or deaths, so the relations of
        a kept level t go at the degree s+1 of the next kept level s, as
        t^(s-t)*e - (image of e in level s), and the barcode is the same.
        With one level per added cell (Rips with n_levels = None) almost
        every level is such a run, and the presentation stays as small as
        the number of changes instead of growing with the number of levels.
        """
        dims, matrices = self.field_maps(k, p)
        T = len(dims)
        square_identity = lambda t: dims[t] == dims[t + 1] and matrices[t].is_identity()
        iso = lambda t: square_identity(t) or (
            dims[t] == dims[t + 1] and matrix_rank(matrices[t].rows, p) == dims[t]
        )
        kept = [0] + [t + 1 for t in range(T - 1) if not iso(t)]
        row_degrees, row_labels, row_index = [], [], {}
        for t in kept:
            for j in range(dims[t]):
                row_index[t, j] = len(row_degrees)
                row_degrees.append(t + 1)
                row_labels.append(f'L(t={t + 1},{j + 1})')
        col_degrees, col_labels, columns = [], [], []
        for t, s in pairwise(kept):
            M = matrices[t] # composite map from level t to level s
            for u in range(t + 1, s):
                if not square_identity(u):
                    M = M @ matrices[u]
            for j in range(dims[t]):
                col_degrees.append(s + 1)
                col_labels.append(f'r(t={t + 1},{j + 1})')
                column = {row_index[t, j]: 1}
                for i, c in M.rows[j].items():
                    if p:
                        c %= p
                    if c:
                        column[row_index[s, i]] = -c % p if p else -c
                columns.append(column)
        if sparse:
            return row_degrees, col_degrees, columns, row_labels, col_labels
        matrix = [[0] * len(col_degrees) for _ in row_degrees]
        for j, column in enumerate(columns):
            for i, c in column.items():
                matrix[i][j] = c
        return row_degrees, col_degrees, matrix, row_labels, col_labels


def persistent_lcs(generators, relators, class_bound, keep_quotients = False,
                   verbose = False):
    """
    Persistent LCS layers gamma_k / gamma_{k+1}, k = 1..class_bound, of a
    nested filtration of presentations:

        generators[t]   the generators (hashable labels) entering at level t
        relators[t]     the relators entering at level t: lists of
                        (generator, exponent) pairs, in generators of
                        levels <= t

    so level t presents G_t = < generators[0..t] | relators[0..t] >, and the
    maps G_t -> G_{t+1} are induced by the identity on the generators.
    Returns a PersistentLCS.
    """
    if len(generators) != len(relators):
        raise ValueError('generators and relators need one entry per level')
    result = PersistentLCS(class_bound, [])
    letter_id, labels = result.letter_id, result.labels
    identities = {} # n -> the n x n identity, shared by the unchanged levels

    def identity(n):
        if n not in identities:
            identities[n] = SparseMatrix.make_identity(n)
        return identities[n]

    qs = None
    for t, (new_gens, new_rels) in enumerate(zip(generators, relators)):
        start = perf_counter()
        new_letters = []
        for x in new_gens:
            if x in letter_id:
                raise ValueError(f'generator {x!r} enters twice')
            letter_id[x] = len(labels)
            labels.append(x)
            new_letters.append(letter_id[x])
        words = []
        for r in new_rels:
            try:
                words.append([(letter_id[x], int(e)) for x, e in r])
            except KeyError as error:
                raise ValueError(
                    f'relator {r} of level {t} uses {error.args[0]!r}, which is '
                    'not a generator of this level or an earlier one'
                ) from None
        words = clean_relators(words)

        if qs is None:
            new, kind = nilpotent_quotient(new_letters, words, class_bound), 'full'
        else:
            new, kind = update(qs, new_letters, words, class_bound)
        if kind == 'unchanged':
            # The same pc presentation: the same layers, and identity maps.
            # Most levels of a fine filtration are unchanged, and with
            # thousands of pc generators recomputing them would dominate.
            levels = result.layers[-1]
            result.maps.append({k: identity(len(levels[k].generators))
                                for k in range(1, class_bound + 1)})
        else:
            levels = {k: layer(new, k) for k in range(1, class_bound + 1)}
            if qs is not None:
                # known directly after a quotient (a restart evaluates the trees)
                images = getattr(new, 'images', None) or generator_images(qs, new)
                previous = result.layers[-1]
                result.maps.append({
                    k: layer_map(new.pc.weights, images, k, previous[k], levels[k])
                    for k in range(1, class_bound + 1)
                })
        result.layers.append(levels)
        result.steps.append(kind)
        if keep_quotients:
            result.quotients.append(new)
        result.timings.append(perf_counter() - start)
        if verbose:
            print(f'level {t}: {kind:9} {new.pc.n:4} pc generators, '
                  f'{result.timings[-1]:.4f} s, '
                  f'layers {result.lower_central_factors(t)}')
        qs = new
    return result


def persistent_lcs_module(generators, relators, layer, class_bound = None):
    """
    For a nested filtration of presentations (as persistent_lcs takes it),
    the graded
    k[t]-module presentation of LCS layer `layer` over Q,

        (row_degrees, col_degrees, matrix, row_labels, col_labels),

    ready for GradedSNF(...). class_bound (default: layer) is the class of
    the quotients computed; one run of persistent_lcs gives every layer up
    to it.
    """
    result = persistent_lcs(generators, relators, class_bound or layer)
    return result.graded_presentation(layer)


def steps_from_presentations(presentations):
    """
    (generators, relators) per level, as persistent_lcs takes them, from the
    full presentations [(generators_t, relators_t), ...] of a nested
    filtration. Raises ValueError if they are not nested.
    """
    generators, relators = [], []
    seen_gens, seen_rels = [], []
    for t, (gens, rels) in enumerate(presentations):
        gens, rels = list(gens), [list(r) for r in rels]
        if gens[:len(seen_gens)] != seen_gens or rels[:len(seen_rels)] != seen_rels:
            raise ValueError(f'presentation {t} does not extend presentation {t - 1}')
        generators.append(gens[len(seen_gens):])
        relators.append(rels[len(seen_rels):])
        seen_gens, seen_rels = gens, rels
    return generators, relators
