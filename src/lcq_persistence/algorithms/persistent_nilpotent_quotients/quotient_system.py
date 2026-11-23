"""
Quotient systems, Nickel's nilpotent quotient algorithm, and its relative
version for free products with free groups (free_extension).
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


def _consistency_rows(cover, n, c, tail_start = None, new = None):
    """
    Rows of relations between the tails of the covering (generators
    tail_start, ..., default n) from the weighted consistency checks
    (Nickel's thesis, Thm 5.2.6) on the generators 0, ..., n-1. With new (one
    bool per generator < n), only the checks involving a new generator are
    made: the relative layer step, where the others hold already.
    """
    w, m = cover.weights, cover.rel_orders
    N = cover.n
    tail_start = n if tail_start is None else tail_start
    involved = (lambda *gens: True) if new is None else \
        (lambda *gens: any(new[g] for g in gens))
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
        if any(islice(diff, tail_start)):
            raise AssertionError('the quotient to extend is not consistent')
        row = {k - tail_start: diff[k]
               for k in compress(range(tail_start, N), islice(diff, tail_start, None))}
        if row:
            rows.append(row)

    for i in range(n):
        for j in range(i + 1, n):
            if w[i] + w[j] > c + 1:
                break
            for k in range(j + 1, n):
                if w[i] + w[j] + w[k] > c + 1:
                    break
                if not involved(i, j, k):
                    continue
                x = gen(k) # a_k (a_j a_i)
                cover.mul_word(x, product(j, i))
                y = gen(k) # (a_k a_j) a_i
                cover.mul_gen(y, j, 1)
                cover.mul_gen(y, i, 1)
                check(x, y)
            if not involved(i, j):
                continue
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
        if m[i] and 2 * w[i] <= c + 1 and involved(i):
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


def _relative_layer_step(P, old_trees, cur, pos, new, definitions, trees, c):
    """
    One relative layer step of free_extension: from cur, a consistent
    presentation of nq_c(Q * F) with Q = P (old generators at pos[i], the
    others new, new[p] says which; old_trees are the trees of P), to
    nq_{c+1}(Q * F). The old generators
    of weight c+1 are appended with the relations of P, which hold exactly
    (Lemma 4 of the notes), so only the relations that involve a new
    generator get tails, only the consistency checks that involve a new
    generator are made, and there are no relators. Updates pos and
    definitions in place; returns the new presentation, new and trees.
    """
    n, w, m = cur.n, cur.weights, cur.rel_orders
    old_next = [i for i in range(P.n) if P.weights[i] == c + 1]
    for idx, i in enumerate(old_next):
        pos[i] = n + idx
    n_old = n + len(old_next) # the tails start here

    # 1. Tails, for the relations that involve a new generator.
    tails = []
    for p in range(n):
        if new[p] and m[p]:
            tails.append((POW, ('power', p)))
    for p in range(n):
        for q in range(p + 1, n):
            if w[p] + w[q] > c + 1:
                break
            if not (new[p] or new[q]):
                continue
            if (p, q) not in definitions:
                kind = CONJ if w[p] > 1 else NEW if w[q] == c else POW
                tails.append((kind, ('conj', p, q)))
            if not m[p]:
                tails.append((CONJ, ('iconj', p, q)))
    tails.sort(key = lambda tail: tail[0])
    T = len(tails)

    cover = PcPresentation(w + [c + 1] * (len(old_next) + T),
                           m + [P.rel_orders[i] for i in old_next] + [0] * T, c + 1)

    # The old relations: those of P, without the generators of weight > c+1
    # (they lie in gamma_{c+2}), at the new positions.
    def old_word(word):
        return tuple((pos[k], e) for k, e in word if P.weights[k] <= c + 1)

    for i, p in pos.items():
        if P.rel_orders[i]:
            cover.power[p] = old_word(P.power[i])
        for table, cover_table in ((P.conj[i], cover.conj[p]),
                                   (P.iconj[i], cover.iconj[p])):
            for j, word in table.items():
                if P.weights[i] + P.weights[j] <= c + 1:
                    value = old_word(word)
                    if value != ((pos[j], 1),):
                        cover_table[pos[j]] = value
    # The new relations, from cur, with their tails.
    for p in range(n):
        if new[p] and m[p]:
            cover.power[p] = cur.power[p]
        for table, cover_table in ((cur.conj[p], cover.conj[p]),
                                   (cur.iconj[p], cover.iconj[p])):
            for q, word in table.items():
                if new[p] or new[q]:
                    cover_table[q] = word
    for k, (_, relation) in enumerate(tails):
        tail = ((n_old + k, 1),)
        if relation[0] == 'power':
            cover.power[relation[1]] = cover.power[relation[1]] + tail
        else:
            _, p, q = relation
            table = cover.conj[p] if relation[0] == 'conj' else cover.iconj[p]
            table[q] = (table.get(q) or ((q, 1),)) + tail

    # 2. Consistency, on the checks involving a new generator; the
    # differences can only be in the tails (an old part would contradict
    # the retraction z -> 1 onto Q).
    H = HermiteNormalForm()
    for row in _consistency_rows(cover, n, c, tail_start = n_old, new = new):
        H.insert(row)
    H.reduce_above()

    # 3. Elimination, as in class_step (no relators: Q * F is presented by
    # the relations of P, which hold).
    survivors = [k for k in range(T) if H.pivot(k) != 1]
    for k in survivors:
        if tails[k][0] != NEW:
            raise AssertionError(f'surviving tail {tails[k]} is not of kind NEW')
    s = len(survivors)
    position = {k: n_old + idx for idx, k in enumerate(survivors)}
    Q = PcPresentation(cover.weights[:n_old] + [c + 1] * s,
                       cover.rel_orders[:n_old] + [H.pivot(k) for k in survivors],
                       c + 1)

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
        if not word or word[-1][0] < n_old: # no tail: nothing to do
            return word
        x = [0] * Q.n
        for g, e in word:
            if g < n_old:
                x[g] = e
            else:
                for h, f in values[g - n_old]:
                    Q.mul_gen(x, h, e * f)
        return Q.sparse(x)

    for p in range(n_old):
        if cover.rel_orders[p]:
            Q.power[p] = substitute(cover.power[p])
        for table, new_table in ((cover.conj[p], Q.conj[p]),
                                 (cover.iconj[p], Q.iconj[p])):
            for q, word in table.items():
                value = substitute(word)
                if value != ((q, 1),):
                    new_table[q] = value
    trees = trees + [None] * (len(old_next) + s)
    for i in old_next:
        trees[pos[i]] = old_trees[i]
    for k in survivors:
        _, p, q = tails[k][1]
        definitions.add((p, q))
        trees[position[k]] = ('c', trees[q], trees[p])
    return Q, new[:n] + [False] * len(old_next) + [True] * s, trees


def free_extension(qs, free_letters, class_bound):
    """
    nq_C(Q * F(free_letters)) for Q = qs.pc, keeping the pc presentation of
    Q: its generators, weights and relations stay as they are (Q embeds, by
    the retraction z -> 1), and relative layer steps compute only the new
    generators, the commutators involving the free letters. Every weight
    lists the old generators first, in their order, then the new ones.
    The result is the same group as compressed_restart(qs, free_letters,
    [], C), whose cost is that of the whole of nq_C(Q * F). Its attribute
    embedding[i] is the index of the old generator a_i.
    """
    P = qs.pc
    pos = {} # old generator -> its index in the extension
    weights, rel_orders, new, trees = [], [], [], []
    for i in range(P.n):
        if P.weights[i] == 1:
            pos[i] = len(weights)
            weights.append(1)
            rel_orders.append(P.rel_orders[i])
            new.append(False)
            trees.append(qs.trees[i])
    first_free = len(weights)
    for z in free_letters:
        weights.append(1)
        rel_orders.append(0)
        new.append(True)
        trees.append(('x', z))
    # nq_1(Q * F) = nq_1(Q) + Z^f: the weight-1 part of the power relations
    cur = PcPresentation(weights, rel_orders, 1)
    for i, p in pos.items():
        if P.rel_orders[i]:
            cur.power[p] = tuple((pos[k], e) for k, e in P.power[i]
                                 if P.weights[k] == 1)
    definitions = set() # (p, q): a_q^a_p defines a new generator
    for c in range(1, class_bound):
        cur, new, trees = _relative_layer_step(P, qs.trees, cur, pos, new,
                                               definitions, trees, c)
    sigma = {x: tuple((pos[k], e) for k, e in word) for x, word in qs.sigma.items()}
    for idx, z in enumerate(free_letters):
        sigma[z] = ((first_free + idx, 1),)
    extension = QuotientSystem(cur, sigma, trees, list(qs.letters) + list(free_letters))
    extension.embedding = [pos[i] for i in range(P.n)]
    return extension
