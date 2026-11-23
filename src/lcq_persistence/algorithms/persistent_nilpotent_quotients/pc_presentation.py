"""
Weighted nilpotent pc presentations and collection from the left.
"""

from bisect import bisect_right
from itertools import compress


class PcPresentation:
    """
    Weighted nilpotent pc presentation on generators a_0, ..., a_{n-1}, with
    non-decreasing weights and nilpotency class at most class_bound:

        a_i^m_i = power[i]                    m_i = rel_orders[i] > 0
        a_j^a_i = conj[i][j]                  i < j
        a_j^(a_i^-1) = iconj[i][j]            i < j, m_i = 0 (infinite)

    The right-hand sides are normal words, stored sparse: tuples of
    (generator, exponent) pairs by increasing generator. A pair missing from
    conj or iconj commutes, and so does every pair with w_i + w_j greater
    than class_bound. Elements are handled as dense exponent lists, normal
    when 0 <= x_i < m_i for every finite m_i.
    """

    def __init__(self, weights, rel_orders, class_bound):
        n = len(weights)
        self.n = n
        self.weights = list(weights)
        self.rel_orders = list(rel_orders)
        self.class_bound = class_bound
        self.power = [()] * n
        self.conj = [{} for _ in range(n)]
        self.iconj = [{} for _ in range(n)]
        # Generators from limit[i] on have weight > class_bound - w_i: they
        # commute with a_i and with every generator after a_i.
        self.limit = [max(i + 1, bisect_right(self.weights, class_bound - w))
                      for i, w in enumerate(self.weights)]
        self._conj_cache = {}
        self._inverse_cache = {}

    def dense(self, word):
        x = [0] * self.n
        for k, e in word:
            x[k] = e
        return x

    @staticmethod
    def sparse(x):
        # compress finds the nonzero entries in C: the vectors have thousands
        # of entries, the words only a few
        return tuple([(k, x[k]) for k in compress(range(len(x)), x)])

    def mul_gen(self, x, g, e):
        """x <- x * a_g^e, collecting from the left (x dense, in place)."""
        m = self.rel_orders[g]
        q = 0
        if m and not 0 <= e < m:
            q, e = divmod(e, m) # a_g^e = a_g^r (a_g^m)^q
        if e:
            # x = P a_g^x_g S T, with S the generators before limit[g] and
            # T central in the subgroup of the generators after a_g, so
            # x a_g^e = P a_g^(x_g + e) T S^(a_g^e).
            suffix = []
            for j in range(g + 1, self.limit[g]):
                s = x[j]
                if s:
                    suffix.append((j, s))
                    x[j] = 0
            v = x[g] + e
            if m and v >= m:
                x[g] = v - m
                self.mul_word(x, self.power[g])
            else:
                x[g] = v
            for j, s in suffix:
                self.mul_word_power(x, self.conj_power(j, g, e), s)
        if q:
            self.mul_word_power(x, self.power[g], q)

    def mul_word(self, x, word):
        for k, e in word:
            self.mul_gen(x, k, e)

    def mul_word_power(self, x, word, s):
        """x <- x * word^s, for a sparse normal word."""
        if not word or not s:
            return
        if s == 1:
            self.mul_word(x, word)
        elif len(word) == 1:
            k, e = word[0]
            self.mul_gen(x, k, e * s)
        else:
            if s < 0:
                word, s = self.inverse(word), -s
            if s > 3:
                word, s = self.word_power(word, s), 1
            for _ in range(s):
                self.mul_word(x, word)

    def conj_power(self, j, g, e):
        """Sparse normal word of a_j^(a_g^e), for j > g."""
        if e == 1:
            return self.conj[g].get(j) or ((j, 1),)
        if e == -1 and not self.rel_orders[g]:
            return self.iconj[g].get(j) or ((j, 1),)
        key = (j, g, e)
        word = self._conj_cache.get(key)
        if word is None:
            if self.rel_orders[g] and e <= 0:
                raise ValueError('conj_power needs 0 < e < m for finite m')
            half = e // 2 if e > 0 else -(-e // 2)
            word = self.conjugate(self.conj_power(j, g, half), g, e - half)
            self._conj_cache[key] = word
        return word

    def conjugate(self, word, g, e):
        """word^(a_g^e), for a sparse normal word in the generators after g."""
        x = [0] * self.n
        lim = self.limit[g]
        for k, f in word:
            if k >= lim:
                self.mul_gen(x, k, f)
            else:
                self.mul_word_power(x, self.conj_power(k, g, e), f)
        return self.sparse(x)

    def multiply(self, a, b):
        x = self.dense(a)
        self.mul_word(x, b)
        return self.sparse(x)

    def inverse(self, word):
        inv = self._inverse_cache.get(word)
        if inv is None:
            # Kills the leading exponent of x = word one generator at a
            # time: word * a_i1^k1 * a_i2^k2 * ... = 1, with i1 < i2 < ...
            x = self.dense(word)
            inverse = []
            for i in range(word[0][0] if word else self.n, self.n):
                xi = x[i]
                if xi:
                    m = self.rel_orders[i]
                    k = m - xi if m else -xi
                    self.mul_gen(x, i, k)
                    inverse.append((i, k))
            inv = tuple(inverse)
            self._inverse_cache[word] = inv
        return inv

    def word_power(self, word, s):
        if s < 0:
            word, s = self.inverse(word), -s
        result = ()
        while s:
            if s & 1:
                result = self.multiply(result, word)
            s >>= 1
            if s:
                word = self.multiply(word, word)
        return result

    def commutator(self, a, b):
        """[a, b] = a^-1 b^-1 a b, for sparse normal words."""
        x = self.dense(self.inverse(a))
        self.mul_word(x, self.inverse(b))
        self.mul_word(x, a)
        self.mul_word(x, b)
        return self.sparse(x)

    def is_normal(self, word):
        return all(0 <= e < self.rel_orders[k] for k, e in word if self.rel_orders[k])

    def consistency_defects(self):
        """
        All the overlaps of the presentation (Wamsley's test, without the
        weight restrictions) that collect to different normal words: [] iff
        the presentation is consistent. For tests.
        """
        n, m = self.n, self.rel_orders
        defects = []

        def gen(i, e = 1):
            x = [0] * n
            x[i] = e
            return x

        def check(name, x, y):
            if x != y:
                defects.append((name, self.sparse(x), self.sparse(y)))

        def product(j, i):
            x = gen(j)
            self.mul_gen(x, i, 1)
            return self.sparse(x)

        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    x = gen(k)
                    self.mul_word(x, product(j, i))
                    y = gen(k)
                    self.mul_gen(y, j, 1)
                    self.mul_gen(y, i, 1)
                    check(('assoc', k, j, i), x, y)
                if m[j]:
                    x = self.dense(self.power[j])
                    self.mul_gen(x, i, 1)
                    y = gen(j, m[j] - 1)
                    self.mul_word(y, product(j, i))
                    check(('power_left', j, i), x, y)
                if m[i]:
                    x = gen(j)
                    self.mul_word(x, self.power[i])
                    y = self.dense(product(j, i))
                    self.mul_gen(y, i, m[i] - 1)
                    check(('power_right', j, i), x, y)
                else:
                    y = gen(j)
                    self.mul_gen(y, i, -1)
                    self.mul_gen(y, i, 1)
                    check(('inverse', j, i), gen(j), y)
            if m[i]:
                x = gen(i)
                self.mul_word(x, self.power[i])
                y = self.dense(self.power[i])
                self.mul_gen(y, i, 1)
                check(('power', i), x, y)
        return defects
