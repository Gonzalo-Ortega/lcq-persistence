"""
Discrete Morse matching of a filtered C2CWComplex, level by level.

generate_matching pairs cells of consecutive dimensions and records the
pairs in the complex (cell.matched and its filtration_* sets), which the
persistent fundamental group (persistent_fundamental_group.py) then reads.
C2CWComplex.generate_matching calls it.
"""


def generate_matching(X, same_level = False):
    # Cells are always visited in creation order (sorted by count), so
    # the matching -- and every presentation built from it -- is the
    # same on every run (iterating the sets directly depends on memory
    # addresses).
    #
    # same_level = True only pairs a 2-cell with a 1-cell that enters at
    # the same filtration level (see nested_filtrated_presentations). A
    # 1-cell that stays critical at its level is then never eliminated
    # later, so the presentations of consecutive levels are nested. The
    # (0, 1) pairs are built the same way in both cases: tree edges are
    # trivial in pi1 at every level, whichever vertex they end up
    # matched with.
    by_count = lambda cell: cell.count
    # Any earlier matching is undone first: _reroot follows the pairs of
    # the vertices, and stale pairs from an earlier run can form a cycle
    # (an endless loop that fills the memory).
    X.reset_matching()

    # (0, 1) pairs: a spanning forest of the 1-skeleton, built level by
    # level with union-find (Kruskal). An edge joining two components
    # re-roots one of them at its endpoint and is matched with it. So
    # at every level each connected component keeps exactly ONE
    # critical vertex, which the persistent fundamental group relies on
    # (it never looks at 0-cells). A greedy matching of edges with any
    # still-unmatched endpoint does not guarantee this: an edge between
    # two non-root vertices of different trees cannot merge them,
    # leaving several critical vertices in one component and the edges
    # between them as spurious free generators.
    component = {}

    def find(v):
        component.setdefault(v, v)
        while component[v] is not v:
            component[v] = component[component[v]]
            v = component[v]
        return v

    # (1, 2) pairs: the modified Hasse diagram between 1- and 2-cells
    # must stay acyclic (a cycle of the modified Hasse diagram only uses
    # two consecutive dimensions, and the (0, 1) part is a forest, hence
    # acyclic). Its edges go from each 2-cell down to its faces, but from
    # a 1-cell matched with a 2-cell up to it. cofaces[i] lists the
    # 2-cells visited so far with the 1-cell of count i in their boundary.
    cofaces = [[] for _ in X.cells_lists[1]]

    for level in range(X.filtration_levels + 1):

        for cell in sorted(
            X.filtration_unmatched_1_cells[level], key = by_count
        ):
            a, b = (face for face, _ in cell.boundary_cells)
            root_a, root_b = find(a), find(b)
            if root_a is root_b:
                continue # closes a loop: stays unmatched for now
            _reroot(b)
            b.matched = cell
            cell.matched = b
            component[root_b] = root_a
            X.filtration_matched_1_cells_with_0_cells[level].add(cell)
            X.filtration_unmatched_1_cells[level].remove(cell)

        for cell in sorted(
            X.filtration_unmatched_2_cells[level], key = by_count
        ):
            faces = [face for face, _ in cell.boundary_cells]
            for face in dict.fromkeys(faces):
                cofaces[face.count].append(cell)
            for face in faces:
                # A face can only be collapsed through this 2-cell if
                # it is free and appears exactly once in its boundary.
                if face.matched is not None or faces.count(face) != 1:
                    continue
                if same_level and face.filtration_level != level:
                    continue
                if _closes_cycle(cell, face, cofaces, level if same_level else None):
                    continue
                face.matched = cell
                cell.matched = face
                X.filtration_matched_1_cells_with_2_cells[level].add(face)
                X.filtration_unmatched_2_cells[level].remove(cell)
                if face.filtration_level == level:
                    X.filtration_unmatched_1_cells[level].remove(face)
                break


def _closes_cycle(cell, face, cofaces, level):
    # Whether matching face with cell (a face that appears once in the
    # boundary of cell) closes a cycle of the modified Hasse diagram, that
    # is, whether the diagram has a path from cell to face other than the
    # edge cell -> face that the pair would reverse. The diagram is acyclic
    # before the pair (each pair is only made if it keeps it so, and a
    # 2-cell has no edges into it until it is matched), so this is the
    # acyclicity of the whole diagram after the pair, checked locally. The
    # search goes forwards from cell and backwards from face in turns, and
    # stops as soon as the two meet, or one of them has nowhere left to go.
    #
    # level is the level of the pair for same-level matchings (None
    # otherwise). Every (1, 2) pair is then at a single level, and a face
    # never enters after its 2-cell, so the levels never go up along a
    # path: a path from cell to face, both at level, stays at level, and
    # the forward search skips the 1-cells below it.
    reached, reaching = {cell}, {face}
    forward, backward = [cell], [face]
    while forward and backward:
        node = forward.pop()
        if node.dim == 2:
            # down to its faces, but its matched one (and face, from cell)
            matched = face if node is cell else node.matched
            nexts = [f for f, _ in node.boundary_cells if f is not matched]
        elif node.matched is not None and node.matched.dim == 2:
            nexts = [node.matched] # up to its matched 2-cell
        else:
            nexts = []
        for nxt in nexts:
            if nxt in reaching:
                return True
            if nxt in reached or (
                level is not None and nxt.dim == 1 and nxt.filtration_level < level
            ):
                continue
            reached.add(nxt)
            forward.append(nxt)

        node = backward.pop()
        if node.dim == 1:
            # from the 2-cells with it in their boundary, but its matched
            # one (and cell, into face)
            prevs = [c for c in cofaces[node.count]
                     if c.matched is not node and not (node is face and c is cell)]
        elif node.matched is not None:
            prevs = [node.matched] # from its matched 1-cell
        else:
            prevs = []
        for prv in prevs:
            if prv in reached:
                return True
            if prv not in reaching:
                reaching.add(prv)
                backward.append(prv)
    return False


def _reroot(vertex):
    # Makes vertex the critical vertex of its gradient tree: flips the
    # (vertex, edge) pairs along the path from vertex to the current
    # critical vertex. The set of tree edges does not change, only
    # which endpoint each one is matched with.
    path = []
    while vertex.matched is not None:
        edge = vertex.matched
        path.append((vertex, edge))
        vertex = next(face for face, _ in edge.boundary_cells if face is not vertex)
    for vertex, edge in reversed(path):
        other = next(face for face, _ in edge.boundary_cells if face is not vertex)
        other.matched = edge
        edge.matched = other
    if path:
        path[0][0].matched = None
