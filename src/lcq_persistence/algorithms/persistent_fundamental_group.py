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
    that level or before, so later levels never rewrite it.
    """
    generators, relators = [], []
    if fil is None:
        fil = X.filtration_levels
    by_count = lambda cell: cell.count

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
            list(_iter_flatten(cell.boundary_cells))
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
    # _iter_flatten expands once every cell in it is settled.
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


def _invert_word(word):
    return [(g, -eps) for g, eps in reversed(word)]


def _iter_flatten(lst):
    stack = [iter(lst)]
    while stack:
        try:
            item, orientation = next(stack[-1])
        except StopIteration:
            stack.pop()
            continue
        try:
            eq = item.equivalence
            if isinstance(eq, list):
                sub = eq if orientation == 1 else _invert_word(eq)
                stack.append(iter(sub))
            else:
                if eq != '1':
                    yield (eq, orientation)
        except AttributeError:
            if item != '1':
                yield (item, orientation)
