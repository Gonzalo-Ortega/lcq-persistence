"""
Quotient systems and Nickel's nilpotent quotient algorithm.
"""

from itertools import compress, islice
from operator import sub

from .integer_linalg import HermiteNormalForm
from .pc_presentation import PcPresentation


class QuotientSystem:
    """
    A consistent weighted nilpotent pc presentation pc of G / gamma_{C+1} G,
    for G = < letters | relators >, and the epimorphism sigma from the free
    group (letter -> sparse normal word). trees[i] says which word in the
    letters maps to a_i: ('x', letter), or ('c', tree_j, tree_k) for the
    commutator [word(tree_j), word(tree_k)]. defs[i] is the definition of a_i
    in the nilpotent quotient algorithm, ('image', letter) or ('comm', j, k)
    for the relation a_j^a_k = a_j a_i. The definitions are only kept after a
    full run; after a quotient they may point at eliminated generators and
    are dropped (defs is None).
    """

    def __init__(self, pc, sigma, trees, letters, defs = None):
        self.pc = pc
        self.sigma = sigma
        self.trees = trees
        self.letters = letters
        self.defs = defs

    def evaluate(self, word):
        """Image of a word in the letters, as a sparse normal word."""
        x = [0] * self.pc.n
        for letter, e in word:
            self.pc.mul_word_power(x, self.sigma[letter], e)
        return self.pc.sparse(x)

    def definition_letters(self):
        """Letters x with sigma(x) = a_i and trees[i] = ('x', x)."""
        found = {}
        for i, tree in enumerate(self.trees):
            if tree[0] == 'x' and self.sigma.get(tree[1]) == ((i, 1),):
                found[tree[1]] = i
        return found


# Kinds of tails, in the order of their HNF columns (Nickel's thesis, 5.3):
# the pivots land on the left, so every tail but the NEW ones is eliminated.
# PC tails (a_j^a_i with w_i = 1 < w_j < c) sort with the POW ones.
CONJ, IMG, POW, NEW = 0, 1, 2, 3


def abelian_start(letters, relators):
    """Class 1: the abelianization, from the HNF of the exponent sums."""
    column = {x: i for i, x in enumerate(letters)}
    H = HermiteNormalForm()
    for r in relators:
        row = {}
        for x, e in r:
            i = column[x]
            row[i] = row.get(i, 0) + e
        H.insert(row)
    H.reduce_above()

    generator = {} # column -> pc generator (free columns and pivots > 1)
    rel_orders = []
    for i in range(len(letters)):
        pivot = H.pivot(i)
        if pivot != 1:
            generator[i] = len(rel_orders)
            rel_orders.append(pivot)
    pc = PcPresentation([1] * len(rel_orders), rel_orders, 1)

    sigma = {}
    for i in reversed(range(len(letters))): # power relations of later ones first
        row = H.rows.get(i)
        if row is None:
            continue
        x = [0] * pc.n
        for col, v in row.items():
            if col != i:
                # a pivot-1 column has zeros above its pivot after reduce_above
                pc.mul_gen(x, generator[col], -v)
        if row[i] == 1:
            sigma[letters[i]] = pc.sparse(x)
        else:
            pc.power[generator[i]] = pc.sparse(x)
    for i, g in generator.items():
        sigma[letters[i]] = ((g, 1),)
    trees = [None] * pc.n
    defs = [None] * pc.n
    for i, g in generator.items():
        trees[g] = ('x', letters[i])
        defs[g] = ('image', letters[i])
    return QuotientSystem(pc, sigma, trees, list(letters), defs)


def _consistency_rows(cover, n, c):
    """
    Rows of relations between the tails of the covering (generators n, ...)
    from the weighted consistency checks (Nickel's thesis, Thm 5.2.6).
    """
    w, m = cover.weights, cover.rel_orders
    N = cover.n
    rows = []

    def gen(i, e = 1):
        x = [0] * N
        x[i] = e
        return x

    def product(j, i): # a_j a_i, collected
        x = gen(j)
        cover.mul_gen(x, i, 1)
        return cover.sparse(x)

    def check(x, y): # one pass in C over the difference
        diff = list(map(sub, x, y))
        if any(islice(diff, n)):
            raise AssertionError('the quotient to extend is not consistent')
        row = {k - n: diff[k] for k in compress(range(n, N), islice(diff, n, None))}
        if row:
            rows.append(row)

    for i in range(n):
        for j in range(i + 1, n):
            if w[i] + w[j] > c + 1:
                break
            for k in range(j + 1, n):
                if w[i] + w[j] + w[k] > c + 1:
                    break
                x = gen(k) # a_k (a_j a_i)
                cover.mul_word(x, product(j, i))
                y = gen(k) # (a_k a_j) a_i
                cover.mul_gen(y, j, 1)
                cover.mul_gen(y, i, 1)
                check(x, y)
            if m[j]:
                x = cover.dense(cover.power[j]) # (a_j^m) a_i
                cover.mul_gen(x, i, 1)
                y = gen(j, m[j] - 1) # a_j^(m-1) (a_j a_i)
                cover.mul_word(y, product(j, i))
                check(x, y)
            if m[i]:
                x = gen(j) # a_j (a_i^m)
                cover.mul_word(x, cover.power[i])
                y = cover.dense(product(j, i)) # (a_j a_i) a_i^(m-1)
                cover.mul_gen(y, i, m[i] - 1)
                check(x, y)
            else:
                y = gen(j) # (a_j a_i^-1) a_i
                cover.mul_gen(y, i, -1)
                cover.mul_gen(y, i, 1)
                check(gen(j), y)
        if m[i] and 2 * w[i] <= c + 1:
            x = gen(i) # a_i (a_i^m)
            cover.mul_word(x, cover.power[i])
            y = cover.dense(cover.power[i]) # (a_i^m) a_i
            cover.mul_gen(y, i, 1)
            check(x, y)
    return rows


def class_step(qs, relators, c, record = None):
    """
    From qs, a presentation of G / gamma_{c+1} G, to G / gamma_{c+2} G
    (Nickel's class step). record, if given, is a dict that receives the
    intermediate results (tails, consistency rows, HNFs) for the tests.
    """
    pc, sigma = qs.pc, qs.sigma
    n, w, m = pc.n, pc.weights, pc.rel_orders

    # 1. One central tail (weight c+1, infinite order) per relation that is
    # not a definition.
    definitions = {(d[2], d[1]) for d in qs.defs if d[0] == 'comm'}
    definition_letters = qs.definition_letters()
    tails = []
    for i in range(n):
        if m[i]:
            tails.append((POW, ('power', i)))
    for i in range(n):
        for j in range(i + 1, n):
            if w[i] + w[j] > c + 1:
                break
            if (i, j) not in definitions:
                kind = CONJ if w[i] > 1 else NEW if w[j] == c else POW
                tails.append((kind, ('conj', i, j)))
            if not m[i]:
                tails.append((CONJ, ('iconj', i, j)))
    for x in qs.letters:
        if x not in definition_letters:
            tails.append((IMG, ('image', x)))
    tails.sort(key = lambda tail: tail[0])
    T = len(tails)

    cover = PcPresentation(w + [c + 1] * T, m + [0] * T, c + 1)
    cover.power = pc.power + [()] * T
    for i in range(n):
        cover.conj[i] = dict(pc.conj[i])
        cover.iconj[i] = dict(pc.iconj[i])
    sigma_cover = dict(sigma)
    for k, (_, relation) in enumerate(tails):
        tail = ((n + k, 1),)
        if relation[0] == 'power':
            cover.power[relation[1]] = pc.power[relation[1]] + tail
        elif relation[0] == 'conj':
            _, i, j = relation
            cover.conj[i][j] = (pc.conj[i].get(j) or ((j, 1),)) + tail
        elif relation[0] == 'iconj':
            _, i, j = relation
            cover.iconj[i][j] = (pc.iconj[i].get(j) or ((j, 1),)) + tail
        else:
            sigma_cover[relation[1]] = sigma[relation[1]] + tail

    # 2. Consistency: the relations among the tails in the covering group.
    H = HermiteNormalForm()
    consistency = _consistency_rows(cover, n, c)
    for row in consistency:
        H.insert(row)
    if record is not None:
        record['tails'] = tails
        record['consistency'] = consistency
        H_A = HermiteNormalForm()
        for row in consistency:
            H_A.insert(row)
        H_A.reduce_above()
        record['H_A'] = H_A

    # 3. The relators, evaluated in the covering (their non-tail part is 1).
    relator_rows = []
    for r in relators:
        x = [0] * cover.n
        for letter, e in r:
            cover.mul_word_power(x, sigma_cover[letter], e)
        if any(x[:n]):
            raise AssertionError('a relator is not trivial in the quotient')
        row = {k - n: x[k] for k in range(n, cover.n) if x[k]}
        relator_rows.append(row)
        H.insert(row)
    H.reduce_above()
    if record is not None:
        record['relators'] = relator_rows
        record['H_B'] = H

    # 4. Tails with pivot 1 are eliminated; the others are new generators,
    # of finite order if they have a pivot.
    survivors = [k for k in range(T) if H.pivot(k) != 1]
    for k in survivors:
        if tails[k][0] != NEW:
            raise AssertionError(f'surviving tail {tails[k]} is not of kind NEW')
    s = len(survivors)
    position = {k: n + idx for idx, k in enumerate(survivors)}
    Q = PcPresentation(w + [c + 1] * s, m + [H.pivot(k) for k in survivors], c + 1)

    def tail_value(k): # -(rest of the row of k), as a word in the survivors
        x = [0] * Q.n
        for col, v in H.rows[k].items():
            if col != k:
                Q.mul_gen(x, position[col], -v)
        return Q.sparse(x)

    for k in reversed(survivors):
        if H.pivot(k):
            Q.power[position[k]] = tail_value(k)
    values = [((position[k], 1),) if k in position else tail_value(k)
              for k in range(T)]

    def substitute(word):
        x = [0] * Q.n
        for g, e in word:
            if g < n:
                x[g] = e
            else:
                for h, f in values[g - n]:
                    Q.mul_gen(x, h, e * f)
        return Q.sparse(x)

    for i in range(n):
        if m[i]:
            Q.power[i] = substitute(cover.power[i])
        for table, new_table in ((cover.conj[i], Q.conj[i]),
                                 (cover.iconj[i], Q.iconj[i])):
            for j, word in table.items():
                value = substitute(word)
                if value != ((j, 1),):
                    new_table[j] = value
    new_sigma = {x: substitute(word) for x, word in sigma_cover.items()}
    trees, defs = list(qs.trees), list(qs.defs)
    for k in survivors:
        _, i, j = tails[k][1]
        trees.append(('c', qs.trees[j], qs.trees[i]))
        defs.append(('comm', j, i))
    return QuotientSystem(Q, new_sigma, trees, qs.letters, defs)


def nilpotent_quotient(letters, relators, class_bound, record = None):
    """
    Nickel's algorithm (FULL_RUN): the class-C quotient of < letters |
    relators > from scratch. record, if given, is a list that receives the
    record dict of every class step.
    """
    qs = abelian_start(letters, relators)
    for c in range(1, class_bound):
        if qs.pc.n == 0:
            break
        step = {} if record is not None else None
        new = class_step(qs, relators, c, step)
        if record is not None:
            record.append(step)
        grew = new.pc.n > qs.pc.n
        qs = new
        if not grew:
            break # every higher layer is trivial
    return qs

