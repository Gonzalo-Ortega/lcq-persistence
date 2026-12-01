"""
Tests for persistent_nilpotent_quotients, in pure Python:

  1. Three worked examples, A, B and C, nested filtrations of five levels
     on the generators x, y and z: the collector and the class steps on
     step 1 of Examples B and C (the intermediate HNFs), and Examples A, B
     and C step by step (layers, key relations, quotient presentations,
     layer maps and barcodes over Q, F_2 and F_3).
  2. Random presentations and random nested filtrations: every quotient is
     a consistent pc presentation in which the relators are trivial, the
     barcodes over Q, F_2 and F_3 agree with an independent computation
     from the ranks of the layer maps, and the levels with free new
     generators (compressed restarts) agree with Nickel's algorithm run
     from scratch.
  3. The integer linear algebra (HNF and Smith normal form) against the
     determinantal divisors, and GradedSNF against PersistentLCS.barcode.

tests/gap/test_against_gap.py checks the same examples and random
filtrations against GAP's nq. Run with

    python3 tests/test_persistent_nilpotent_quotients.py [--quick]

(--quick runs fewer random cases), or with pytest.
"""

import random
import sys
import time
import traceback
from fractions import Fraction
from itertools import combinations
from math import gcd

from lcq_persistence.algorithms.graded_smith_normal_form import (
    GradedSNF,
    graded_barcode,
)
from lcq_persistence.algorithms.persistent_nilpotent_quotients import (
    HermiteNormalForm,
    clean_relators,
    compressed_restart,
    invert_word,
    layer,
    nilpotent_quotient,
    normal_closure,
    persistent_lcs,
    smith_form,
)

INF = float('inf')
QUICK = '--quick' in sys.argv


# ---------------------------------------------------------------------
# Words
# ---------------------------------------------------------------------

X, Y, Z = [('x', 1)], [('y', 1)], [('z', 1)]


def comm(*words):
    """Left-normed commutator [u, v, w, ...] = [[u, v], w, ...]."""
    result = words[0]
    for w in words[1:]:
        result = invert_word(result) + invert_word(w) + result + w
    return result


def inv(word):
    return invert_word(word)


def concat(lists):
    return [x for sub in lists for x in sub]


def sparse(*pairs):
    """Sparse normal word from (generator, exponent) pairs."""
    return tuple(pairs)


# The worked examples A, B and C, as (generators, relators) per step, and
# their layers. c = [y, x], d = [y, x, x], e = [y, x, y].
EXAMPLE_A = (
    [['x', 'y'], [], ['z'], [], []],
    [[], [X * 2 + Y * 2], [X + Y * 3 + inv(Z)], [Y * 6], [X + Y + X + Y]],
)
EXAMPLE_B = (
    [['x', 'y'], [], ['z'], [], []],
    [[X * 4, Y * 4, comm(X, Y, X), comm(X, Y, Y, Y)], [comm(X, Y) * 2 + Y * 2],
     [X + Y + inv(Z)], [Z * 4], [Z * 2]],
)
EXAMPLE_C = (
    [['x', 'y'], [], ['z'], [], []],
    [[], [comm(X, Y) * 2], [X + Y + inv(Z)], [Z * 4], [Z * 2]],
)

# Two-level filtrations (the generators at level 0, the relators at level 1)
# and their barcodes, in levels from 0: [0, 1) dies at level 1. For each:
# (generators, relators), the barcodes of layers 1, 2 and 3 over Q, and
# {p: the layers whose barcodes over F_p differ}. The Klein bottle and
# Z * Z/2 = pi_1(S^1 v RP^2) have the same lcq_1 and lcq_2 over every field,
# but over F_2 the layer Z/2 of the Klein bottle group and (Z/2)^2 of
# Z * Z/2 differ in lcq_3.
A, B = [('a', 1)], [('b', 1)]
SMALL_FILTRATIONS = {
    'free': (
        ([['x', 'y'], []], [[], []]),
        {1: [(0, INF)] * 2, 2: [(0, INF)], 3: [(0, INF)] * 2}, {},
    ),
    'heisenberg': (
        ([['x', 'y'], []], [[], [comm(X, Y, X), comm(X, Y, Y)]]),
        {1: [(0, INF)] * 2, 2: [(0, INF)], 3: [(0, 1)] * 2}, {},
    ),
    'torus': (
        ([['a', 'b'], []], [[], [A + B + inv(A) + inv(B)]]),
        {1: [(0, INF)] * 2, 2: [(0, 1)], 3: [(0, 1)] * 2}, {},
    ),
    'klein bottle': (
        ([['a', 'b'], []], [[], [A + B + A + inv(B)]]),
        {1: [(0, 1), (0, INF)], 2: [(0, 1)], 3: [(0, 1)] * 2},
        {2: {1: [(0, INF)] * 2, 2: [(0, INF)], 3: [(0, 1), (0, INF)]}},
    ),
    'Z * Z/2': (
        ([['x', 'y'], []], [[], [Y * 2]]),
        {1: [(0, 1), (0, INF)], 2: [(0, 1)], 3: [(0, 1)] * 2},
        {2: {1: [(0, INF)] * 2, 2: [(0, INF)], 3: [(0, INF)] * 2}},
    ),
}


def small_barcodes(name, p, degrees = True):
    """{layer: sorted barcode} of SMALL_FILTRATIONS[name] over Q (p = 0)
    or F_p, in degrees 1, 2, ... (as PersistentLCS.barcode) or, with
    degrees = False, in levels from 0."""
    _, bars, by_field = SMALL_FILTRATIONS[name]
    bars = {**bars, **by_field.get(p, {})}
    shift = 1 if degrees else 0
    return {k: sorted((b + shift, d + shift) for b, d in v) for k, v in bars.items()}


LAYERS_A = [
    [[0, 0], [0], [0, 0]], [[2, 0], [2], [2]], [[2, 0], [2], [2]],
    [[2, 6], [2], [2]], [[2, 6]],
]
LAYERS_B = [
    [[4, 4], [4], [2]], [[2, 4], [2], [2]], [[2, 4], [2], [2]],
    [[2, 4], [2]], [[2, 2], [2]],
]
LAYERS_C = [
    [[0, 0], [0], [0, 0]], [[0, 0], [2], [2, 2]], [[0, 0], [2], [2, 2]],
    [[4, 0], [2], [2, 2]], [[2, 0], [2], [2]],
]


# ---------------------------------------------------------------------
# Independent computations
# ---------------------------------------------------------------------

def rank(rows, ncols, p = 0):
    """Rank of an integer matrix over Q (p = 0) or F_p, by Gaussian
    elimination."""
    rows = [[x % p for x in row] if p else [Fraction(x) for x in row]
            for row in rows]
    r = 0
    for col in range(ncols):
        pivot = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        inverse = pow(rows[r][col], -1, p) if p else 1 / rows[r][col]
        for i in range(r + 1, len(rows)):
            if rows[i][col]:
                factor = rows[i][col] * inverse
                rows[i] = [(a - factor * b) % p if p else a - factor * b
                           for a, b in zip(rows[i], rows[r])]
        r += 1
    return r


def module_barcode(dims, relations, maps, p = 0):
    """
    Barcode (degrees 1..T, death inf) of the persistence module
    V_t = F^dims[t] / (row space of relations[t]) with maps x -> x maps[t],
    over F = Q (p = 0) or F_p. Uses ranks only, no Smith normal form, so
    it is independent of PersistentLCS.barcode: the rank of V_i -> V_j is
    rank([M; relations[j]]) - rank(relations[j]), M = maps[i] ... maps[j-1].
    """
    T = len(dims)
    r = {}
    for i in range(T):
        r[i, i] = dims[i] - rank(relations[i], dims[i], p)
        M = [[int(a == b) for b in range(dims[i])] for a in range(dims[i])]
        for j in range(i + 1, T):
            B = maps[j - 1]
            M = [[sum(row[k] * B[k][c] for k in range(len(B))) for c in range(dims[j])]
                 for row in M]
            r[i, j] = (rank(M + relations[j], dims[j], p)
                       - rank(relations[j], dims[j], p))
    rk = lambda i, j: r.get((i, j), 0) if 0 <= i and j < T else 0
    bars = []
    for b in range(T):
        for d in range(b + 1, T + 1):
            count = rk(b, d - 1) - rk(b, d) - rk(b - 1, d - 1) + rk(b - 1, d)
            bars += [(b + 1, d + 1 if d < T else INF)] * count
    return sorted(bars)


def own_module(result, k):
    """The module data of layer k (as module_barcode takes it) of a
    PersistentLCS."""
    dims = [len(levels[k].generators) for levels in result.layers]
    relations = [levels[k].relations for levels in result.layers]
    maps = [m[k] for m in result.maps]
    return dims, relations, maps


def det(rows):
    """Determinant of a square integer matrix."""
    rows = [[Fraction(x) for x in row] for row in rows]
    n, result = len(rows), Fraction(1)
    for col in range(n):
        pivot = next((i for i in range(col, n) if rows[i][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            rows[col], rows[pivot] = rows[pivot], rows[col]
            result = -result
        result *= rows[col][col]
        for i in range(col + 1, n):
            factor = rows[i][col] / rows[col][col]
            rows[i] = [a - factor * b for a, b in zip(rows[i], rows[col])]
    return int(result)


def determinantal_divisor(rows, ncols, k):
    """The gcd of the k x k minors of a matrix (1 for k = 0, 0 if there
    are none)."""
    g = 0 if k else 1
    for rs in combinations(range(len(rows)), k):
        for cs in combinations(range(ncols), k):
            g = gcd(g, det([[rows[i][j] for j in cs] for i in rs]))
    return g


def product(A, B, ncols):
    """Integer matrix product A B, B with ncols columns."""
    return [[sum(row[k] * B[k][c] for k in range(len(B))) for c in range(ncols)]
            for row in A]


# ---------------------------------------------------------------------
# Random presentations and filtrations
# ---------------------------------------------------------------------

def random_word(rng, letters, length):
    return [(rng.choice(letters), rng.choice([1, -1])) for _ in range(length)]


def random_relator(rng, letters):
    kind = rng.random()
    if kind < 0.3: # a power, sometimes times a short word
        x = rng.choice(letters)
        tail = random_word(rng, letters, rng.randint(0, 2))
        return [(x, rng.choice([2, 3, 4, 6]))] + tail
    if kind < 0.7: # a commutator of weight 2 or 3, sometimes a power of it
        w = comm(random_word(rng, letters, rng.randint(1, 2)),
                 random_word(rng, letters, rng.randint(1, 2)))
        if rng.random() < 0.5:
            w = comm(w, random_word(rng, letters, 1))
        return w * rng.choice([1, 1, 2, 3])
    return random_word(rng, letters, rng.randint(2, 6))


def random_filtration(rng, levels):
    """
    A random nested filtration: some levels add a genuinely free generator
    (compressed restart), some a generator z with the relator w z^-1
    (Tietze move), and most add a relator or two.
    """
    letters = [f'x{i}' for i in range(rng.randint(1, 3))]
    generators = [list(letters)]
    relators = [[random_relator(rng, letters) for _ in range(rng.randint(0, 2))]]
    for _ in range(levels - 1):
        new_gens, new_rels = [], []
        r = rng.random()
        if r < 0.5:
            z = f'x{len(letters)}'
            new_gens.append(z)
            if r >= 0.3:
                w = random_word(rng, letters, rng.randint(1, 3))
                new_rels.append(w + [(z, -1)])
            letters.append(z)
        new_rels += [random_relator(rng, letters) for _ in range(rng.randint(0, 2))]
        generators.append(new_gens)
        relators.append(new_rels)
    return generators, relators


def check_quotient(result, t, relators):
    """Every relator is trivial in the quotient of level t, which is a
    consistent presentation."""
    qs = result.quotients[t]
    defects = qs.pc.consistency_defects()
    assert not defects, f'level {t}: inconsistent presentation {defects[:3]}'
    for r in relators:
        assert not result.evaluate(t, r), f'level {t}: relator {r} is not trivial'


def layer_factors(qs, C):
    """The abelian invariants of the layers 1, ..., C of a quotient system,
    without the trivial ones at the end (as GAP's LowerCentralFactors)."""
    fs = [layer(qs, k).abelian_invariants() for k in range(1, C + 1)]
    while fs and not fs[-1]:
        fs.pop()
    return fs


# ---------------------------------------------------------------------
# 1. Worked examples
# ---------------------------------------------------------------------

def test_hnf_and_smith_form():
    # Against the determinantal divisors d_k, the gcds of the k x k
    # minors, which invertible integer row and column operations keep.
    rng = random.Random(0)
    for _ in range(200):
        nrows, ncols = rng.randint(0, 5), rng.randint(1, 5)
        rows = [[rng.randint(-6, 6) for _ in range(ncols)] for _ in range(nrows)]
        d = [determinantal_divisor(rows, ncols, k)
             for k in range(min(nrows, ncols) + 1)]

        # HNF: an echelon form with positive pivots and the entries above
        # them reduced into [0, pivot); every row of the matrix is in its
        # row lattice, and both have the same d_r (r its number of rows),
        # so the lattices are the same.
        H = HermiteNormalForm()
        for row in rows:
            H.insert(dict(enumerate(row)))
        H.reduce_above()
        pivots = sorted(H.rows)
        hnf = [[H.rows[p].get(j, 0) for j in range(ncols)] for p in pivots]
        for i, (p, row) in enumerate(zip(pivots, hnf)):
            assert row[p] > 0 and not any(row[:p]), (rows, hnf)
            assert all(0 <= above[p] < row[p] for above in hnf[:i]), (rows, hnf)
        for row in rows:
            assert not any(_modulo(H, row, ncols)), (rows, hnf)
        r = len(hnf)
        assert d[r] == determinantal_divisor(hnf, ncols, r) != 0, (rows, hnf)

        # Smith normal form: the elementary divisors d_k / d_(k-1) (0 when
        # d_k = 0), padded with zeros; V invertible over the integers; and
        # column j of A V divisible by the j-th divisor (zero for a zero
        # one). With the same d_r, A V and diag(divisors) then have the
        # same row lattice.
        divisors, V, Vinv = smith_form(rows, ncols)
        expected = [d[k] // d[k - 1] if d[k] else 0 for k in range(1, len(d))]
        expected += [0] * (ncols - len(expected))
        assert divisors == expected, (rows, divisors, expected)
        identity = [[int(i == j) for j in range(ncols)] for i in range(ncols)]
        assert product(V, Vinv, ncols) == identity, (rows, V, Vinv)
        for row in product(rows, V, ncols):
            assert all(x % e == 0 if e else x == 0 for x, e in zip(row, divisors)), \
                (rows, divisors)


def _collector_checks(pc, rng, n_elements = 30):
    """Associativity and inverses on random elements."""
    def random_element():
        x = [0] * pc.n
        for k in range(pc.n):
            m = pc.rel_orders[k]
            x[k] = rng.randrange(m) if m else rng.randint(-3, 3)
        return pc.sparse(x)

    elements = [random_element() for _ in range(n_elements)]
    for _ in range(n_elements):
        a, b, c = (rng.choice(elements) for _ in range(3))
        assert pc.multiply(pc.multiply(a, b), c) == pc.multiply(a, pc.multiply(b, c))
        assert pc.multiply(a, pc.inverse(a)) == ()
        assert pc.multiply(pc.inverse(a), a) == ()
        assert pc.is_normal(pc.multiply(a, b))
        k = rng.randint(-5, 5)
        assert pc.word_power(a, k) == pc.multiply(pc.word_power(a, k - 1), a)


def test_collector_example_B():
    qs = nilpotent_quotient(['x', 'y'], EXAMPLE_B[1][0], 3)
    pc = qs.pc
    # a, b from x, y; c = [b, a]; d = [c, b]
    assert pc.weights == [1, 1, 2, 3]
    assert pc.rel_orders == [4, 4, 4, 2]
    assert pc.power == [(), (), (), ()] # a^4 = b^4 = c^4 = d^2 = 1
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1))} # b^a = b c (c^a = c)
    assert pc.conj[1] == {2: sparse((2, 1), (3, 1))} # c^b = c d
    assert qs.sigma == {'x': sparse((0, 1)), 'y': sparse((1, 1))}
    assert qs.trees[2] == ('c', ('x', 'y'), ('x', 'x'))
    assert qs.trees[3] == ('c', qs.trees[2], ('x', 'y'))
    assert pc.consistency_defects() == []
    _collector_checks(pc, random.Random(1))


def test_collector_example_C():
    qs = nilpotent_quotient(['x', 'y'], [], 3)
    pc = qs.pc
    # free nilpotent of rank 2 and class 3: a, b, c = [b,a], d = [c,a], e = [c,b]
    assert pc.weights == [1, 1, 2, 3, 3]
    assert pc.rel_orders == [0, 0, 0, 0, 0]
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1)), 2: sparse((2, 1), (3, 1))}
    assert pc.conj[1] == {2: sparse((2, 1), (4, 1))}
    assert pc.iconj[0] == {
        1: sparse((1, 1), (2, -1), (3, 1)), 2: sparse((2, 1), (3, -1))}
    assert pc.iconj[1] == {2: sparse((2, 1), (4, -1))}
    assert pc.consistency_defects() == []
    _collector_checks(pc, random.Random(2))


def _hnf_rows(H, ncols):
    return [tuple(H.rows[p].get(j, 0) for j in range(ncols)) for p in sorted(H.rows)]


def _modulo(H, row, ncols):
    """Representative of row modulo the row lattice of the reduced HNF H:
    its entries at the pivot columns lie in [0, pivot)."""
    row = [row.get(j, 0) for j in range(ncols)] if isinstance(row, dict) else list(row)
    for p in sorted(H.rows):
        q = row[p] // H.rows[p][p]
        row = [x - q * H.rows[p].get(j, 0) for j, x in enumerate(row)]
    return tuple(row)


def test_class_steps_example_B():
    record = []
    nilpotent_quotient(['x', 'y'], EXAMPLE_B[1][0], 3, record = record)
    step2, step3 = record
    # class 2: tails (a^4, b^4, b^a); consistency rows (0,0,4) twice
    assert [rel for _, rel in step2['tails']] == [
        ('power', 0), ('power', 1), ('conj', 0, 1)]
    assert sorted(_modulo(HermiteNormalForm(), r, 3) for r in step2['consistency']) == [
        (0, 0, -4), (0, 0, -4)]
    assert _hnf_rows(step2['H_A'], 3) == [(0, 0, 4)]
    # relators, modulo H_A (the covering is not consistent yet, so their
    # values are only defined modulo H_A): x^4 -> t1, y^4 -> t2, and the
    # relators of weight 3 and 4 -> 1
    H_A = step2['H_A']
    assert [_modulo(H_A, r, 3) for r in step2['relators']] == [
        _modulo(H_A, v, 3) for v in ((1, 0, 0), (0, 1, 0), (0, 0, 0), (0, 0, 0))]
    assert _hnf_rows(step2['H_B'], 3) == [(1, 0, 0), (0, 1, 0), (0, 0, 4)]
    # class 3: tails (a^4, b^4, c^4, c^a, c^b), and the consistency rows
    # (0,0,1,0,6), (0,0,1,6,0), (0,0,0,4,0) x 2, (0,0,0,0,4) x 2 (up to sign)
    assert [rel for _, rel in step3['tails']] == [
        ('power', 0), ('power', 1), ('power', 2), ('conj', 0, 2), ('conj', 1, 2)]
    rows = sorted(tuple(abs(r.get(j, 0)) for j in range(5))
                  for r in step3['consistency'])
    assert rows == sorted([(0, 0, 1, 0, 6), (0, 0, 1, 6, 0)] + [(0, 0, 0, 4, 0)] * 2
                          + [(0, 0, 0, 0, 4)] * 2)
    H_A = step3['H_A']
    assert _hnf_rows(H_A, 5) == [(0, 0, 1, 0, 2), (0, 0, 0, 2, 2), (0, 0, 0, 0, 4)]
    # x^4 -> t1, y^4 -> t2, [x,y,x] -> t4^-1, [x,y,y,y] -> 1, modulo H_A
    assert [_modulo(H_A, r, 5) for r in step3['relators']] == [
        _modulo(H_A, v, 5) for v in ((1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 0, -1, 0),
                                     (0, 0, 0, 0, 0))]
    assert _hnf_rows(step3['H_B'], 5) == [
        (1, 0, 0, 0, 0), (0, 1, 0, 0, 0), (0, 0, 1, 0, 0), (0, 0, 0, 1, 0),
        (0, 0, 0, 0, 2)]


def test_class_steps_example_C():
    record = []
    nilpotent_quotient(['x', 'y'], [], 3, record = record)
    step2, step3 = record
    assert [rel for _, rel in step2['tails']] == [('iconj', 0, 1), ('conj', 0, 1)]
    assert _hnf_rows(step2['H_B'], 2) == [(1, 1)]
    assert [rel for _, rel in step3['tails']] == [
        ('iconj', 0, 1), ('iconj', 0, 2), ('iconj', 1, 2),
        ('conj', 0, 2), ('conj', 1, 2)]
    assert _hnf_rows(step3['H_B'], 5) == [
        (1, 0, 0, -1, 0), (0, 1, 0, 1, 0), (0, 0, 1, 0, 1)]


def test_example_B():
    result = persistent_lcs(*EXAMPLE_B, 3, keep_quotients = True)
    assert [result.lower_central_factors(t) for t in range(5)] == LAYERS_B
    assert result.steps == ['full', 'closure', 'unchanged', 'closure', 'closure']
    for t in range(5):
        check_quotient(result, t, concat(EXAMPLE_B[1][:t + 1]))
    c = comm(Y, X)
    ev = result.evaluate
    # key relations
    assert ev(0, comm(c, X)) == () # [c, x] = 1
    assert ev(1, c * 2) == ev(1, comm(c, Y)) != () # c^2 = e
    assert ev(1, Y * 2) == ev(1, comm(c, Y)) # y^2 = e
    assert ev(1, (X + Y) * 4) == ev(1, comm(c, Y)) # (xy)^4 = e
    assert ev(4, X * 2) == ev(4, c) != () # x^2 = c
    assert result.quotients[4].pc.rel_orders == [2, 2, 2] # |G_5| = 8 (D_8)
    # the quotients, worked out by hand
    pc = result.quotients[1].pc # a^4 = 1, b^2 = d, c^2 = d, d^2 = 1
    assert pc.rel_orders == [4, 2, 2, 2]
    assert pc.power == [(), sparse((3, 1)), sparse((3, 1)), ()]
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1))}
    assert pc.conj[1] == {2: sparse((2, 1), (3, 1))}
    assert result.evaluate(2, Z) == sparse((0, 1), (1, 1)) # sigma(z) = ab
    pc = result.quotients[3].pc # a^4 = b^2 = c^2 = 1, b^a = b c
    assert (pc.rel_orders, pc.power) == ([4, 2, 2], [(), (), ()])
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1))} and pc.conj[1] == {}
    pc = result.quotients[4].pc # a^2 = c, b^2 = c^2 = 1, b^a = b c
    assert pc.power == [sparse((2, 1)), (), ()]
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1))}
    # step 2: the normal closure of sigma(r) = b^2 c^2 in Q_1
    S = normal_closure(result.quotients[0], [result.evaluate(0, EXAMPLE_B[1][1][0])])
    assert sorted(S) == [1, 2] and S[1][1] == 2 and S[2][2] == 2
    # layer maps: the identity on the named generators
    identity = lambda n: [[int(i == j) for j in range(n)] for i in range(n)]
    for t in range(4):
        for k in (1, 2):
            assert result.maps[t][k] == identity(len(result.layers[t][k].generators))
    assert [result.maps[t][3] for t in range(4)] == [[[1]], [[1]], [[]], []]
    # barcodes
    for k in (1, 2, 3):
        assert result.barcode(k) == []
    assert result.barcode(1, 2) == [(1, INF), (1, INF)]
    assert result.barcode(2, 2) == [(1, INF)]
    assert result.barcode(3, 2) == [(1, 4)]


def test_example_C():
    result = persistent_lcs(*EXAMPLE_C, 3, keep_quotients = True)
    assert [result.lower_central_factors(t) for t in range(5)] == LAYERS_C
    assert result.steps == ['full', 'closure', 'unchanged', 'closure', 'closure']
    for t in range(5):
        check_quotient(result, t, concat(EXAMPLE_C[1][:t + 1]))
    c = comm(Y, X)
    d, e = comm(c, X), comm(c, Y)
    ev = result.evaluate
    assert ev(3, X * 4 + Y * 4) == () # x^4 = y^-4
    assert ev(4, X * 2) == ev(4, inv(Y * 2) + c + e) # x^2 = y^-2 c e
    assert ev(4, d) == ev(4, e) != () # d = e
    # Q_2: c^2 = d^2 = e^2 = 1, b^(a^-1) = b c d, c^(a^-1) = c d, c^(b^-1) = c e
    pc = result.quotients[1].pc
    assert pc.rel_orders == [0, 0, 2, 2, 2] and pc.power[2:] == [(), (), ()]
    assert pc.iconj[0] == {1: sparse((1, 1), (2, 1), (3, 1)), 2: sparse((2, 1), (3, 1))}
    assert pc.iconj[1] == {2: sparse((2, 1), (4, 1))}
    # Q_4: a^4 = b^-4 (relative order 4, infinite order in the layer)
    pc = result.quotients[3].pc
    assert pc.rel_orders[:2] == [4, 0] and pc.power[0] == sparse((1, -4))
    # Q_5: a^2 = b^-2 c e, c^2 = e^2 = 1, b^a = b c, c^a = c^b = c^(b^-1) = c e
    pc = result.quotients[4].pc
    assert pc.rel_orders == [2, 0, 2, 2]
    assert pc.power == [sparse((1, -2), (2, 1), (3, 1)), (), (), ()]
    assert pc.conj[0] == {1: sparse((1, 1), (2, 1)), 2: sparse((2, 1), (3, 1))}
    assert pc.conj[1] == {2: sparse((2, 1), (3, 1))}
    assert pc.iconj[1] == {2: sparse((2, 1), (3, 1))}
    # layer maps: the identity, but layer 3 at 4 -> 5, which is (1 1)
    for t in range(4):
        for k in (1, 2, 3):
            n = len(result.layers[t][k].generators)
            if (t, k) != (3, 3):
                assert result.maps[t][k] == [[int(i == j) for j in range(n)]
                                             for i in range(n)]
    assert result.maps[3][3] == [[1], [1]]
    # barcodes
    assert result.barcode(1) == [(1, 4), (1, INF)]
    assert result.barcode(2) == [(1, 2)]
    assert result.barcode(3) == [(1, 2), (1, 2)]
    assert result.barcode(1, 2) == [(1, INF), (1, INF)]
    assert result.barcode(2, 2) == [(1, INF)]
    assert result.barcode(3, 2) == [(1, 5), (1, INF)]


def test_example_A():
    result = persistent_lcs(*EXAMPLE_A, 3, keep_quotients = True)
    assert [result.lower_central_factors(t) for t in range(5)] == LAYERS_A
    assert result.steps == ['full', 'closure', 'unchanged', 'closure', 'closure']
    for t in range(5):
        check_quotient(result, t, concat(EXAMPLE_A[1][:t + 1]))
    c = comm(Y, X)
    ev = result.evaluate
    assert ev(1, c * 4) == () and ev(1, c * 2) != () # c has order 4
    assert ev(1, c * 2) == ev(1, comm(c, X)) == ev(1, comm(c, Y)) # c^2 = d = e
    assert ev(4, c) == () # G_5 / gamma_4 is abelian


def test_examples_barcodes():
    # Over Q, F_2 and F_3, against the ranks of the layer maps.
    for example in (EXAMPLE_A, EXAMPLE_B, EXAMPLE_C):
        result = persistent_lcs(*example, 3)
        for k in (1, 2, 3):
            for p in (0, 2, 3):
                assert result.barcode(k, p) == module_barcode(
                    *own_module(result, k), p), (example, k, p)


def test_graded_presentation():
    # GradedSNF on graded_presentation gives the rational barcode, and
    # graded_barcode on the sparse one the barcode over Q, F_2 and F_3 (the
    # rank invariant of PersistentLCS.barcode, checked against
    # module_barcode in the other tests).
    rng = random.Random(3)
    cases = [EXAMPLE_A, EXAMPLE_B, EXAMPLE_C]
    cases += [random_filtration(rng, 6) for _ in range(20)]
    for generators, relators in cases:
        result = persistent_lcs(generators, relators, 3)
        for k in (1, 2, 3):
            snf = GradedSNF(*result.graded_presentation(k))
            snf.run()
            bars = sorted(snf.barcode())
            assert bars == result.barcode(k), (generators, relators, k)
            for p in (0, 2, 3):
                rows, cols, columns, _, _ = result.graded_presentation(
                    k, sparse = True, p = p)
                assert graded_barcode(rows, cols, columns, p = p) \
                    == result.barcode(k, p), (generators, relators, k, p)


def test_small_filtrations():
    # The barcodes of SMALL_FILTRATIONS over Q, F_2 and F_3: the rank
    # invariant, the independent module_barcode and graded_barcode.
    for name, (filtration, _, _) in SMALL_FILTRATIONS.items():
        result = persistent_lcs(*filtration, 3)
        for p in (0, 2, 3):
            expected = small_barcodes(name, p)
            for k in (1, 2, 3):
                assert result.barcode(k, p) == expected[k], (name, p, k)
                assert module_barcode(*own_module(result, k), p) == expected[k]
                rows, cols, columns, _, _ = result.graded_presentation(
                    k, sparse = True, p = p)
                assert graded_barcode(rows, cols, columns, p = p) == expected[k]


def test_input_errors():
    try:
        persistent_lcs([['x'], []], [[], [[('y', 1)]]], 2)
    except ValueError:
        pass
    else:
        raise AssertionError('a relator with an unknown generator was accepted')
    try:
        persistent_lcs([['x'], ['x']], [[], []], 2)
    except ValueError:
        pass
    else:
        raise AssertionError('a generator entering twice was accepted')
    result = persistent_lcs(*EXAMPLE_A, 2)
    for p in (1, 4, -2):
        for call in (lambda p = p: result.barcode(1, p),
                     lambda p = p: graded_barcode([1], [2], [{0: 1}], p = p)):
            try:
                call()
            except ValueError:
                pass
            else:
                raise AssertionError(f'the field F_{p} was accepted')


# ---------------------------------------------------------------------
# 2. Random presentations and filtrations
# ---------------------------------------------------------------------

def test_random_presentations():
    rng = random.Random(10)
    for C in (2, 3, 4):
        for _ in range(40 if QUICK else 150):
            letters = [f'x{i}' for i in range(rng.randint(1, 4 if C < 4 else 3))]
            rels = [random_relator(rng, letters) for _ in range(rng.randint(0, 4))]
            result = persistent_lcs([letters], [rels], C, keep_quotients = True)
            check_quotient(result, 0, rels)


def test_random_filtrations():
    # Consistent quotients at every level, and the barcodes over Q, F_2 and
    # F_3 against the ranks of the layer maps.
    rng = random.Random(11)
    for C in (2, 3):
        for _ in range(25 if QUICK else 80):
            generators, relators = random_filtration(rng, 7)
            result = persistent_lcs(generators, relators, C, keep_quotients = True)
            rels = []
            for t, new_rels in enumerate(relators):
                rels += new_rels
                check_quotient(result, t, rels)
            for k in range(1, C + 1):
                for p in (0, 2, 3):
                    assert result.barcode(k, p) == module_barcode(
                        *own_module(result, k), p), (generators, relators, C, k, p)


def test_restarts():
    # Filtrations with free generators midway, which are compressed
    # restarts: consistent quotients, the layers of Nickel's algorithm run
    # from scratch on every level, and the barcodes against the ranks of the
    # layer maps.
    rng = random.Random(12)
    restarts = 0
    for _ in range(15 if QUICK else 40):
        letters = ['x0', 'x1']
        generators = [list(letters), ['x2'], [], ['x3'], []]
        relators = [
            [random_relator(rng, letters)],
            [random_relator(rng, letters + ['x2'])],
            [random_relator(rng, letters + ['x2'])],
            [comm([('x3', 1)], [('x0', 1)]) * 2],
            [random_relator(rng, letters + ['x2', 'x3'])],
        ]
        result = persistent_lcs(generators, relators, 3, keep_quotients = True)
        restarts += result.steps.count('restart')
        all_letters, rels = [], []
        for t in range(5):
            all_letters += generators[t]
            rels += relators[t]
            check_quotient(result, t, rels)
            scratch = nilpotent_quotient(all_letters, clean_relators(rels), 3)
            assert result.lower_central_factors(t) == layer_factors(scratch, 3), \
                (generators, relators, t)
        for k in (1, 2, 3):
            for p in (0, 2):
                assert result.barcode(k, p) == module_barcode(
                    *own_module(result, k), p), (generators, relators, k, p)
    assert restarts > 0


def test_free_generators():
    # A level with free new generators and no relators, Q * F: the
    # compressed restart against Nickel's algorithm run from scratch, for
    # random Q (with torsion, or trivial) and one or two free letters,
    # classes 1 to 4.
    rng = random.Random(13)
    for C in (1, 2, 3, 4):
        for _ in range(8 if QUICK else 25):
            letters = [f'x{i}' for i in range(rng.randint(0, 3))]
            rels = []
            if letters:
                rels = clean_relators([random_relator(rng, letters)
                                       for _ in range(rng.randint(0, 3))])
            free = [f'z{i}' for i in range(rng.randint(1, 2))]
            qs = nilpotent_quotient(letters, rels, C)
            restart = compressed_restart(qs, free, [], C)
            scratch = nilpotent_quotient(letters + free, rels, C)
            assert layer_factors(restart, C) == layer_factors(scratch, C), \
                (letters, rels, free, C)
            if restart.pc.n <= 40:
                assert not restart.pc.consistency_defects(), (letters, rels, free, C)
            for r in rels:
                assert not restart.evaluate(r), (letters, rels, r)


# ---------------------------------------------------------------------

TESTS = [
    test_hnf_and_smith_form,
    test_collector_example_B,
    test_collector_example_C,
    test_class_steps_example_B,
    test_class_steps_example_C,
    test_example_A,
    test_example_B,
    test_example_C,
    test_examples_barcodes,
    test_graded_presentation,
    test_small_filtrations,
    test_input_errors,
    test_random_presentations,
    test_random_filtrations,
    test_restarts,
    test_free_generators,
]


def main(tests):
    failed = []
    for test in tests:
        start = time.perf_counter()
        try:
            test()
        except Exception: # noqa: BLE001 (report every failing test, then go on)
            failed.append(test.__name__)
            print(f'FAIL  {test.__name__}:')
            traceback.print_exc(limit = 4)
        else:
            print(f'ok    {test.__name__} ({time.perf_counter() - start:.1f} s)')
        sys.stdout.flush()
    print()
    if failed:
        print(f'{len(failed)} of {len(tests)} tests FAILED: {", ".join(failed)}')
        sys.exit(1)
    print(f'All {len(tests)} tests passed.')


if __name__ == '__main__':
    main(TESTS)
