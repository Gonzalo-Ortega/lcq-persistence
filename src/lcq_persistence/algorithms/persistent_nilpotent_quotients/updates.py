"""
One filtration step on a quotient system: normal closure, quotient, Tietze
moves, and free extensions (quotient_system.free_extension) or compressed
restarts for the free new generators.
"""

from itertools import compress, count, islice

from .integer_linalg import ext_gcd
from .pc_presentation import PcPresentation
from .quotient_system import QuotientSystem, free_extension, nilpotent_quotient
from .words import (
    clean_relators,
    commutator_word,
    free_reduce,
    invert_word,
    substitute,
)


def _depth(x, start = 0):
    # index of the first nonzero entry (x[:start] is known to be zero);
    # compress scans in C, which matters for vectors of thousands of entries
    return next(compress(count(start), islice(x, start, None)), None)


def normal_closure(qs, elements):
    """
    Induced pc sequence (depth -> dense element) of the normal closure of
    elements (sparse normal words) in the pc group qs.pc: a noncommutative
    Gauss elimination, closed under commutators with the weight-1 generators
    and under relative powers.
    """
    pc = qs.pc
    m = pc.rel_orders
    weight_one = [((a, 1),) for a in range(pc.n) if pc.weights[a] == 1]
    S = {}
    # The queue holds sparse words, and the trivial ones are never queued:
    # most relators and most commutators [s, a] are 1, and a dense vector
    # has thousands of entries to scan.
    queue = [g for g in elements if g]

    def push_consequences(h):
        word = pc.sparse(h)
        for a in weight_one:
            c = pc.commutator(word, a)
            if c:
                queue.append(c)
        d = word[0][0]
        if m[d]:
            power = pc.word_power(word, m[d] // h[d])
            if power:
                queue.append(power)

    while queue:
        g = pc.dense(queue.pop())
        start = 0
        while True:
            d = _depth(g, start)
            if d is None:
                break
            e = g[d]
            if not m[d] and e < 0:
                g = pc.dense(pc.inverse(pc.sparse(g)))
                e = -e
            h = S.get(d)
            if h is None:
                if m[d] and m[d] % e:
                    # A stored leading exponent must divide m: store the
                    # power of g with leading exponent gcd(e, m) instead,
                    # and sift g again later. (Only when S[d] is empty:
                    # otherwise g is sifted with S[d] right away, below.
                    # Requeuing g in that case too loops forever once S[d]
                    # reduces g^s to 1.)
                    queue.append(pc.sparse(g))
                    _, s, _ = ext_gcd(e, m[d])
                    g = pc.dense(pc.word_power(pc.sparse(g), s))
                    continue
                S[d] = g
                push_consequences(g)
                break
            f = h[d]
            if e % f == 0:
                pc.mul_word_power(g, pc.sparse(h), -(e // f))
                start = d + 1 # the leading exponent is gone
                continue
            # leading exponent gcd(f, e), which divides f, hence m
            _, s, t = ext_gcd(f, e)
            new = pc.dense(pc.word_power(pc.sparse(h), s))
            pc.mul_word(new, pc.word_power(pc.sparse(g), t))
            S[d] = new
            push_consequences(new)
            queue.append(pc.sparse(h))
            queue.append(pc.sparse(g))
            break
    return S


def quotient(qs, S, images = None):
    """
    The quotient of qs by the normal subgroup with induced sequence S.
    images, if given, are sparse normal words of qs.pc: the result keeps
    their images in the quotient as its attribute images.
    """
    pc = qs.pc
    n = pc.n
    keep = [d for d in range(n) if d not in S or S[d][d] > 1]
    index = {d: k for k, d in enumerate(keep)}
    sparse_S = {d: pc.sparse(h) for d, h in S.items()}
    depths = sorted(S)

    def canon_dense(x): # dense in Q -> sparse in the quotient
        # S[d] only changes the generators from d on, so the depths of S can
        # be reduced in increasing order.
        for d in depths:
            if x[d]:
                k = x[d] // S[d][d]
                if k:
                    pc.mul_word_power(x, sparse_S[d], -k)
        return tuple((index[d], x[d]) for d in keep if x[d])

    def canon(word): # sparse in Q -> sparse in the quotient
        if not any(d in S for d, _ in word): # already reduced: renumber only
            return tuple((index[d], e) for d, e in word)
        return canon_dense(pc.dense(word))

    rel_orders = [S[d][d] if d in S else pc.rel_orders[d] for d in keep]
    Q = PcPresentation([pc.weights[d] for d in keep], rel_orders, pc.class_bound)
    for k, d in enumerate(keep):
        if rel_orders[k]:
            x = [0] * n
            pc.mul_gen(x, d, rel_orders[k])
            Q.power[k] = canon_dense(x)
    for k1, i in enumerate(keep):
        # only the stored relations (the other pairs commute), not all pairs
        for old, new in ((pc.conj[i], Q.conj[k1]), (pc.iconj[i], Q.iconj[k1])):
            for j, word in old.items():
                k2 = index.get(j)
                if k2 is not None and word:
                    value = canon(word)
                    if value != ((k2, 1),):
                        new[k2] = value
        if rel_orders[k1]:
            Q.iconj[k1] = {}
    sigma = {x: canon(word) for x, word in qs.sigma.items()}
    trees = [qs.trees[d] for d in keep]
    result = QuotientSystem(Q, sigma, trees, list(qs.letters))
    if images is not None:
        result.images = [canon(word) for word in images]
    return result


def tietze_eliminate(new_letters, relators):
    """
    Eliminates new letters that occur exactly once in a relator: z is solved
    from r = u z^e v as z = (u^-1 v^-1)^e, r is dropped and z is
    substituted in the other relators. Returns (eliminations, relators,
    free): eliminations is the list of (z, word) in the order found, where
    word may use letters eliminated later (so they are evaluated backwards),
    and free are the new letters that could not be eliminated.
    """
    active = set(new_letters)
    relators = [list(r) for r in relators]
    eliminations = []
    progress = True
    while progress and active:
        progress = False
        for idx, r in enumerate(relators):
            counts = {}
            for x, e in r:
                if x in active:
                    counts[x] = counts.get(x, 0) + abs(e)
            z = next((x for x, k in counts.items() if k == 1), None)
            if z is None:
                continue
            pos = next(p for p, (x, _) in enumerate(r) if x == z)
            rest = free_reduce(r[pos + 1:] + r[:pos]) # v u
            word = rest if r[pos][1] < 0 else invert_word(rest)
            eliminations.append((z, word))
            active.discard(z)
            del relators[idx]
            relators = clean_relators([substitute(r2, {z: word}) for r2 in relators])
            progress = True
            break
    return eliminations, relators, [x for x in new_letters if x in active]


def _word_expander():
    cache = {}

    def expand(tree):
        word = cache.get(tree)
        if word is None:
            if tree[0] == 'x':
                word = [(tree[1], 1)]
            else:
                word = commutator_word(expand(tree[1]), expand(tree[2]))
            cache[tree] = word
        return word
    return expand


def pc_relators(qs, expand = None):
    """
    Relators on the letters of the trees that present Q = qs.pc up to class
    C: the power relations and the conjugate relations a_j^a_i with
    w_i + w_j <= C, with each a_i replaced by its word (PCREL).
    """
    pc = qs.pc
    expand = expand or _word_expander()

    def W(normal_word):
        word = []
        for k, e in normal_word:
            piece = expand(qs.trees[k])
            word.extend((piece if e > 0 else invert_word(piece)) * abs(e))
        return word

    relators = []
    for i in range(pc.n):
        word_i = expand(qs.trees[i])
        if pc.rel_orders[i]:
            relators.append(word_i * pc.rel_orders[i] + invert_word(W(pc.power[i])))
        for j in range(i + 1, pc.n):
            if pc.weights[i] + pc.weights[j] > pc.class_bound:
                break
            rhs = pc.conj[i].get(j) or ((j, 1),)
            relators.append(invert_word(word_i) + expand(qs.trees[j]) + word_i
                            + invert_word(W(rhs)))
    return clean_relators(relators)


def compressed_restart(qs, free_letters, relators, class_bound):
    """
    G_{t+1} / gamma_{C+1} from Q_t = qs, the new free letters and the new
    relators: < X_t | PCREL(Q_t) > / gamma_{C+1} = Q_t, so the nilpotent
    quotient algorithm runs on PCREL(Q_t) and the new relators. Only the
    letters in the words of the pc generators are kept; every other old
    letter x is replaced by the word of sigma(x).
    """
    expand = _word_expander()
    core = set()
    for tree in qs.trees:
        core.update(letter for letter, _ in expand(tree))

    def W(normal_word):
        word = []
        for k, e in normal_word:
            piece = expand(qs.trees[k])
            word.extend((piece if e > 0 else invert_word(piece)) * abs(e))
        return free_reduce(word)

    substitution = {x: W(qs.sigma[x]) for x in qs.letters if x not in core}
    rels = pc_relators(qs, expand)
    definition_letters = qs.definition_letters()
    old_letters = [x for x in qs.letters if x in core]
    for x in old_letters:
        if x not in definition_letters:
            rels.append([(x, 1)] + invert_word(W(qs.sigma[x])))
    rels.extend(substitute(r, substitution) for r in relators)
    new = nilpotent_quotient(old_letters + list(free_letters), clean_relators(rels),
                             class_bound)
    for x, word in substitution.items():
        new.sigma[x] = new.evaluate(word)
    new.letters = list(qs.letters) + list(free_letters)
    return new


def update(qs, new_letters, relators, class_bound, free_generators = 'extend'):
    """
    One filtration step: returns (qs', kind), qs' a quotient system of the
    presentation with the new letters and relators, and kind one of
    'unchanged', 'closure' (relators only, after Tietze moves), 'extension'
    or 'restart'. When new letters are left free after the Tietze moves:

        'extension'   no relator is left either (G_{t+1} = G_t * F) and
                      free_generators = 'extend', the default:
                      free_extension, which keeps the pc presentation of Q_t
        'restart'     some relators are left, or free_generators =
                      'restart': compressed_restart, Nickel's algorithm on
                      the whole new quotient with the relators

    With relators left, Nickel's algorithm kills at class 1 what they kill,
    while extending and then taking a normal closure builds it first: on
    the 5-level Rips filtration of the torus grid, 2-10 times slower than
    the restart. In fine filtrations (one level per edge) free letters come
    without relators, since a triangle contains its new edge once and the
    Tietze moves solve it.
    """
    if free_generators not in ('extend', 'restart'):
        raise ValueError(f"free_generators must be 'extend' or 'restart', "
                         f"not {free_generators!r}")
    eliminations, relators, free = tietze_eliminate(new_letters, relators)
    if free and (relators or free_generators == 'restart'):
        new, kind = compressed_restart(qs, free, relators, class_bound), 'restart'
    elif free:
        new, kind = free_extension(qs, free, class_bound), 'extension'
        # images of the old pc generators, for the layer maps (a restart
        # loses them: generator_images evaluates the trees instead)
        new.images = [((p, 1),) for p in new.embedding]
    else:
        S = normal_closure(qs, [qs.evaluate(r) for r in relators])
        if S:
            new, kind = quotient(qs, S, [((d, 1),) for d in range(qs.pc.n)]), 'closure'
        else:
            new = QuotientSystem(qs.pc, dict(qs.sigma), qs.trees, list(qs.letters),
                                 qs.defs)
            kind = 'unchanged'
    new.letters = new.letters + [z for z, _ in eliminations]
    for z, word in reversed(eliminations):
        new.sigma[z] = new.evaluate(word)
    return new, kind
