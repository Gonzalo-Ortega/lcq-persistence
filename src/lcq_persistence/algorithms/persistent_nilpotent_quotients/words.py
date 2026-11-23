"""
Words in free groups: lists of (letter, exponent) pairs.
"""


def free_reduce(word):
    reduced = []
    for letter, e in word:
        if reduced and reduced[-1][0] == letter:
            e += reduced.pop()[1]
        if e:
            reduced.append((letter, e))
    return reduced


def cyclically_reduce(word):
    # A relator can be replaced by any cyclic conjugate: x^a u x^b ~ x^(a+b) u.
    word = free_reduce(word)
    while len(word) > 1 and word[0][0] == word[-1][0]:
        letter, e = word[0][0], word[0][1] + word[-1][1]
        word = word[1:-1]
        if e:
            word.insert(0, (letter, e))
    return word


def invert_word(word):
    return [(letter, -e) for letter, e in reversed(word)]


def commutator_word(u, v):
    return free_reduce(invert_word(u) + invert_word(v) + u + v)


def _least_rotation(word):
    # Start of the lexicographically least rotation, in linear time (the
    # two-pointer minimum expression algorithm).
    n = len(word)
    i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a, b = word[(i + k) % n], word[(j + k) % n]
        if a == b:
            k += 1
            continue
        if a > b:
            i += k + 1
        else:
            j += k + 1
        if i == j:
            j += 1
        k = 0
    return min(i, j)


def _canonical_relator(word):
    # Least rotation of the relator or of its inverse, to spot repeated
    # relators (the letters must be comparable, e.g. integers).
    keys = []
    for w in (word, invert_word(word)):
        i = _least_rotation(w)
        keys.append(tuple(w[i:] + w[:i]))
    return min(keys)


def clean_relators(relators):
    # Cyclically reduced, nontrivial and without repetitions.
    seen, clean = set(), []
    for r in relators:
        r = cyclically_reduce(r)
        if r:
            key = _canonical_relator(r)
            if key not in seen:
                seen.add(key)
                clean.append(r)
    return clean


def substitute(word, substitution):
    # Replaces each letter x in substitution by the word substitution[x].
    out = []
    for letter, e in word:
        image = substitution.get(letter)
        if image is None:
            out.append((letter, e))
        else:
            piece = image if e > 0 else invert_word(image)
            out.extend(piece * abs(e))
    return free_reduce(out)
