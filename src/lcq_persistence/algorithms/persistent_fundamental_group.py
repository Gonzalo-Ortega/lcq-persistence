"""
Persistent fundamental group of a filtered C2CWComplex, read off its
discrete Morse matching (morse_matching.py): generators are the critical
1-cells and relators the boundary words of the critical 2-cells, with the
matched 1-cells solved from their 2-cells.

    nested_filtrated_presentations  a nested filtration of presentations
        (input of persistent_nilpotent_quotients), from the matching of
        generate_matching(same_level = True)

The C2CWComplex method with the same name calls it.
"""


def nested_filtrated_presentations(X, fil = None, verbose = False):
    """
    The persistent fundamental group as a nested filtration of
    presentations: the input of persistent_nilpotent_quotients. Needs
    the matching of generate_matching(same_level = True), where every
    1-cell matched with a 2-cell enters at the same level as it. Returns
    (generators, relators), where for each level f:

        generators[f]: names of the critical 1-cells that enter at f
        relators[f]: boundary words of the critical 2-cells that enter
            at f, written in the generators, as lists of (name, sign)

    The presentation of level f has all the generators and relators of
    levels 0, ..., f, so each presentation contains the previous one
    and the maps between the groups are induced by the identity on the
    generators. Compared with the default matching (same_level = False),
    which can eliminate a 1-cell at a later level than the one it enters
    at, the presentations are less reduced: such a 1-cell stays a
    generator here, and the 2-cell that would eliminate it stays a
    relator.

    Each relator is final at the level where it enters: the 1-cells of
    its boundary, and the 2-cells they are matched with, all enter at
    that level or before, so later levels never rewrite it. Relators are
    freely reduced (see _reduced_word).
    """
    generators, relators = [], []
    if fil is None:
        fil = X.filtration_levels
    by_count = lambda cell: cell.count
    words = {} # count of a solved 1-cell -> its reduced word

    for f in range(fil + 1):
        for cell in X.filtration_matched_1_cells_with_0_cells[f]:
            cell.equivalence = '1'

        for cell in X.filtration_matched_1_cells_with_2_cells[f]:
            if cell.filtration_level != f:
                raise ValueError(
                    f'{cell.name} (level {cell.filtration_level}) is matched '
                    f'with {cell.matched.name} (level {f}): run '
                    'generate_matching(same_level = True) first'
                )
            _solve_matched_1_cell(cell)

        generators.append([
            cell.name
            for cell in sorted(X.filtration_unmatched_1_cells[f], key = by_count)
        ])
        relators.append([
            _reduced_word(cell.boundary_cells, words)
            for cell in sorted(X.filtration_unmatched_2_cells[f], key = by_count)
        ])

        if verbose:
            print(
                f'{f}: +{len(generators[f])} generators, '
                f'+{len(relators[f])} relators'
            )

    return generators, relators


def _solve_matched_1_cell(cell):
    # A 1-cell matched with a 2-cell is solved from the 2-cell's
    # boundary word w1 * cell^sign * w2 = 1, so cell = (w1^-1 w2^-1)^sign.
    # Its equivalence becomes that word, still written in Cells, which
    # _cell_word expands, reduced, once every cell in it is settled.
    boundary_gens = cell.matched.boundary_cells[:]
    idx = next(
        (i for i, gen in enumerate(boundary_gens)
         if gen[0].name == cell.name), None
    )
    if idx is not None:
        w1 = boundary_gens[:idx]
        w2 = boundary_gens[idx+1:]
        (_, sign) = boundary_gens[idx]
        x = _invert_word(w1) + _invert_word(w2)
        if sign == 1:
            cell.equivalence = x
        else:
            cell.equivalence = _invert_word(x)


def _reduced_word(word, words):
    # The word in cells ((cell, sign) pairs) as a freely reduced word in
    # the names of the critical 1-cells: each solved 1-cell is replaced by
    # its own reduced word, kept in words (count -> word) and computed once.
    # words can be shared between calls while no equivalence in it changes.
    # Expanding the words as they are and reducing only at the end can blow
    # up: the word of a solved 1-cell contains other solved 1-cells, so
    # along the long gradient paths of a large complex the expansion grows
    # exponentially (10^11 letters for the relators of a 120 000-cell ball
    # complement), while the reduced words stay short. Free reduction is
    # confluent, so the relators are the reductions of the expanded words,
    # whatever the order.
    out = []
    for cell, sign in word:
        piece = _cell_word(cell, words)
        _append_reduced(out, piece if sign == 1 else _invert_word(piece))
    return out


def _cell_word(cell, words):
    # The reduced word of a 1-cell: its name if it is critical, empty if it
    # is matched with a 0-cell, and the reduced expansion of its
    # equivalence if it is solved from a 2-cell. Solved cells are
    # evaluated in post-order with an explicit stack (the gradient paths
    # can be longer than Python's recursion limit); the matching is
    # acyclic, so this ends.
    equivalence = getattr(cell, 'equivalence', cell)
    if not isinstance(equivalence, list):
        return [] if equivalence == '1' else [(equivalence, 1)]
    stack = [cell]
    while stack:
        top = stack[-1]
        if top.count in words:
            stack.pop()
            continue
        missing = [face for face, _ in top.equivalence
                   if isinstance(getattr(face, 'equivalence', None), list)
                   and face.count not in words]
        if missing:
            stack.extend(missing)
            continue
        out = []
        for face, sign in top.equivalence:
            value = getattr(face, 'equivalence', face)
            if isinstance(value, list):
                piece = words[face.count]
            else:
                piece = [] if value == '1' else [(value, 1)]
            _append_reduced(out, piece if sign == 1 else _invert_word(piece))
        words[top.count] = out
        stack.pop()
    return words[cell.count]


def _append_reduced(out, piece):
    # Appends the letters of piece to the reduced word out, cancelling.
    for letter, sign in piece:
        if out and out[-1][0] == letter and out[-1][1] == -sign:
            out.pop()
        else:
            out.append((letter, sign))


def _invert_word(word):
    return [(g, -eps) for g, eps in reversed(word)]
