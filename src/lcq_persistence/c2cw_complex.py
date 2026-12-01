"""
Filtered 2-dimensional regular CW complexes: the cells, the filtration and
the constructors (by hand, from a GUDHI simplex tree, from a filtered group
presentation). The algorithms that run on a complex live in their own
modules; the methods at the end of C2CWComplex only call them:

    algorithms/morse_matching.py                discrete Morse matching
    algorithms/persistent_fundamental_group.py  nested presentations of pi1
    lcs_pipelines.py                            LCS persistence pipeline
"""

from lcq_persistence import lcs_pipelines
from lcq_persistence.algorithms import morse_matching, persistent_fundamental_group


class Cell:
    def __init__(
        self, count = None, dim = 0, boundary_cells = None, filtration_level = 0
    ):
        if boundary_cells is None:
            boundary_cells = []
        prefix_map = {0: 'x', 1: 'e', 2: 'c'}
        self.count = count
        self.name = prefix_map.get(dim, '') + str(count)
        self.dim = dim

        self.boundary_cells = boundary_cells

        self.filtration_level = filtration_level

        self.matched = None
        self.equivalence = self.name

    def __repr__(self):
        return str(self.equivalence)

class C2CWComplex:
    """
    A filtered 2-dimensional regular CW complex, with integer filtration
    levels 0, 1, ..., N:

        cells_0           the level of each vertex
        attaching_maps_1  ((i, j), level) for each edge, from vertex i to
                          vertex j
        attaching_maps_2  (((edge, sign), ...), level) for each 2-cell,
                          attached along the word in the edges (sign 1 or
                          -1)

    Cells are referred to by their index in these lists. See also the
    constructors from_simplex_tree and from_presentation.

    scales, if set, is the scale of each level (a Rips edge length, a ball
    radius, ...), and scale_label its name: plot_barcodes then puts them
    on the x-axis. points, if set, is the point cloud the filtration comes
    from (for a Rips filtration, the coordinates of the vertices, in the
    order of the 0-cells). The examples set them where they are known.
    """

    def __init__(
        self, cells_0 = None, attaching_maps_1 = None,
        attaching_maps_2 = None, matching_maps = None,
    ):
        if cells_0 is None:
            cells_0 = []
        if attaching_maps_1 is None:
            attaching_maps_1 = []
        if attaching_maps_2 is None:
            attaching_maps_2 = []
        if matching_maps is None:
            matching_maps = []
        self.cells_lists = ([], [], [])
        self.filtration_levels = 0
        self.filtration_unmatched_2_cells = [set()]
        self.filtration_unmatched_1_cells = [set()]
        self.filtration_matched_1_cells_with_0_cells = [set()]
        self.filtration_matched_1_cells_with_2_cells = [set()]
        self.scales = None
        self.scale_label = None
        self.points = None

        # Initialize cells
        for f in cells_0:
            self.insert(dimension=0, filtration=f)

        for b, f in attaching_maps_1:
            self.insert(boundary=b, dimension=1, filtration=f)

        for b, f in attaching_maps_2:
            self.insert(boundary=b, dimension=2, filtration=f)

        # Initialize matching
        self.matching_maps = list(matching_maps)
        self._apply_matching_maps()

    def _apply_matching_maps(self):
        # The pairs given to the constructor: (dim, (i, j), f) matches cell
        # i of dimension dim with cell j of dimension dim + 1, at level f.
        for (dim, (i, j), f) in self.matching_maps:
            self._update_max_filtration_level(f)

            cell_1 = self.cells_lists[dim][i]
            cell_2 = self.cells_lists[dim + 1][j]

            cell_1.matched = cell_2
            cell_2.matched = cell_1

            if dim == 0:
                self.filtration_matched_1_cells_with_0_cells[f].add(cell_2)
                self.filtration_unmatched_1_cells[f].remove(cell_2)
            else:
                self.filtration_matched_1_cells_with_2_cells[f].add(cell_1)
                self.filtration_unmatched_1_cells[f].remove(cell_1)

    def reset_matching(self):
        """
        Undoes the Morse matching and the words of the presentations: every
        cell is critical again, as when the complex was built (but for the
        pairs of matching_maps, if they were given). generate_matching
        starts with it, so the pipeline can run any number of times on the
        same complex (for instance over Q and then over F_p): matching
        cells that are already matched would follow stale pairs, which can
        form a cycle.
        """
        n = self.filtration_levels + 1
        self.filtration_unmatched_2_cells = [set() for _ in range(n)]
        self.filtration_unmatched_1_cells = [set() for _ in range(n)]
        self.filtration_matched_1_cells_with_0_cells = [set() for _ in range(n)]
        self.filtration_matched_1_cells_with_2_cells = [set() for _ in range(n)]
        for cells in self.cells_lists:
            for cell in cells:
                cell.matched = None
                cell.equivalence = cell.name
                if cell.dim == 1:
                    self.filtration_unmatched_1_cells[cell.filtration_level].add(cell)
                elif cell.dim == 2:
                    self.filtration_unmatched_2_cells[cell.filtration_level].add(cell)
        self._apply_matching_maps()

    @classmethod
    def from_simplex_tree(cls, st, points = None):
        """
        The 2-skeleton of a GUDHI simplex tree whose filtration values are
        the integer levels 0, 1, ..., N (filtrations.rips_simplex_tree builds
        such trees from point clouds). points, the coordinates of the
        vertices (row i for vertex i of the tree), go to X.points in the
        order of the 0-cells, for plot_complex.
        """
        # Simplices go in in filtration order, each at its own (integer)
        # level, vertices included. GUDHI vertex labels are mapped to cell
        # indices explicitly: in a general filtration vertices appear at
        # different levels, so not in label order.
        X = cls()
        vertex_index = {} # GUDHI vertex label -> index in X.cells_lists[0]
        edge_index = {} # sorted pair of vertex labels -> index in X.cells_lists[1]

        for simplex, fil in st.get_filtration():
            fil = int(fil)
            if len(simplex) == 1:
                vertex_index[simplex[0]] = len(X.cells_lists[0])
                X.insert(dimension=0, filtration=fil)
            elif len(simplex) == 2:
                x0, x1 = simplex
                edge_index[(x0, x1)] = len(X.cells_lists[1])
                X.insert(
                    boundary=(vertex_index[x0], vertex_index[x1]),
                    dimension=1, filtration=fil,
                )
            elif len(simplex) == 3:
                # GUDHI lists vertices sorted, so edges are oriented from
                # the lower to the higher label: x0 -> x1 -> x2 -> x0.
                x0, x1, x2 = simplex
                c0 = edge_index[(x0, x1)]
                c1 = edge_index[(x0, x2)]
                c2 = edge_index[(x1, x2)]

                X.insert(
                    boundary=((c0, 1), (c2, 1), (c1, -1)), dimension=2, filtration=fil
                )
        if points is not None:
            import numpy as np

            X.points = np.asarray(points)[sorted(vertex_index, key = vertex_index.get)]
        return X

    @classmethod
    def from_presentation(cls, num_generators, relators, caps = ()):
        """
        A filtered regular CW complex whose fundamental groups are those of
        a filtered finite presentation: the generators f_0, ..., f_{n-1}
        (n = num_generators) at level 0, and relators entering at the
        given levels.

            relators  list of (word, level), word a list of (generator,
                      sign) pairs, generator an index 0, ..., n - 1 and
                      sign 1 or -1
            caps      list of (generator, level): kills that generator at
                      that level (the same group as the relator
                      [(generator, 1)])

        The link-complement examples (lcq_persistence.examples) are built
        this way, from Wirtinger presentations: going from a link to one with
        fewer components caps the meridians of the removed components.

        The Morse matching can only collapse a 2-cell through an edge that
        appears once in its boundary, but relators use generators several
        times. So generator f_i gets one private pair of edges (a tree edge
        and a companion edge, from the base vertex to a leaf vertex of its
        own) per occurrence slot it needs: the largest number of times f_i
        appears in a single relator. The k-th occurrence of f_i in a
        relator uses slot k, so no edge appears twice in the boundary of a
        2-cell, and identification 4-gons at level 0 glue each slot of f_i
        to the next, so that all of them present the same generator. A cap
        uses slot 0.
        """
        slots_needed = [1] * num_generators
        for word, _ in relators:
            counts = [0] * num_generators
            for gen, _ in word:
                counts[gen] += 1
            for gen in range(num_generators):
                slots_needed[gen] = max(slots_needed[gen], counts[gen])

        cells_0 = [0] # x0, the shared basepoint
        attaching_maps_1 = []
        occurrence_edges = [[] for _ in range(num_generators)] # [gen][slot]->(t,g)
        for gen in range(num_generators):
            for _ in range(slots_needed[gen]):
                leaf = len(cells_0)
                cells_0.append(0)
                t_idx = len(attaching_maps_1)
                attaching_maps_1.append(((0, leaf), 0))
                g_idx = len(attaching_maps_1)
                attaching_maps_1.append(((0, leaf), 0))
                occurrence_edges[gen].append((t_idx, g_idx))

        attaching_maps_2 = []
        for word, level in relators:
            slot_counter = [0] * num_generators
            boundary = []
            for gen, sign in word:
                slot = slot_counter[gen]
                slot_counter[gen] += 1
                t_idx, g_idx = occurrence_edges[gen][slot]
                if sign == 1:
                    boundary += [(t_idx, 1), (g_idx, -1)]
                else:
                    boundary += [(g_idx, 1), (t_idx, -1)]
            attaching_maps_2.append((tuple(boundary), level))

        for gen in range(num_generators):
            for slot in range(slots_needed[gen] - 1):
                t_a, g_a = occurrence_edges[gen][slot]
                t_b, g_b = occurrence_edges[gen][slot + 1]
                attaching_maps_2.append((((t_a, 1), (g_a, -1), (g_b, 1), (t_b, -1)), 0))

        for gen, level in caps:
            t_idx, g_idx = occurrence_edges[gen][0]
            attaching_maps_2.append((((t_idx, 1), (g_idx, -1)), level))

        return cls(cells_0, attaching_maps_1, attaching_maps_2)

    def insert(self, boundary = None, dimension = 0, filtration = 0):
        if boundary is None:
            boundary = []
        self._update_max_filtration_level(filtration)
        count = len(self.cells_lists[dimension])
        if dimension == 0:
            boundary_cells = []
        elif dimension == 1:
            boundary_cells = [(self.cells_lists[dimension-1][i], '-') for i in boundary]
        elif dimension == 2:
            boundary_cells = [
                (self.cells_lists[dimension-1][i], sign) for (i, sign) in boundary
            ]
        cell = Cell(
            count = count, dim = dimension,
            boundary_cells = boundary_cells, filtration_level = filtration,
        )
        self.cells_lists[dimension].append(cell)
        if dimension == 1:
            self.filtration_unmatched_1_cells[filtration].add(cell)
        if dimension == 2:
            self.filtration_unmatched_2_cells[filtration].add(cell)

    def generate_matching(self, same_level = False):
        # Discrete Morse matching, level by level: see
        # morse_matching.generate_matching.
        morse_matching.generate_matching(self, same_level = same_level)

    def _update_max_filtration_level(self, f):
        for _ in range(f - self.filtration_levels):
            self.filtration_levels += 1
            self.filtration_unmatched_2_cells.append(set())
            self.filtration_unmatched_1_cells.append(set())
            self.filtration_matched_1_cells_with_0_cells.append(set())
            self.filtration_matched_1_cells_with_2_cells.append(set())

    def nested_filtrated_presentations(self, fil = None, verbose = False):
        # Nested filtration of presentations (after
        # generate_matching(same_level = True)): see
        # persistent_fundamental_group.
        return persistent_fundamental_group.nested_filtrated_presentations(
            self, fil = fil, verbose = verbose
        )

    def print_matchings(self):
        print('Matchings:')
        for cell in self.cells_lists[0] + self.cells_lists[1] + self.cells_lists[2]:
            try:
                fil = max(cell.filtration_level, cell.matched.filtration_level)
                print(
                    str(fil) + ': ' + str(cell.name) + ' -> ' + str(cell.matched.name)
                )
            except AttributeError:
                print(
                    str(cell.filtration_level) + ': ' + str(cell.name) + ' -> Critical'
                )

    def print_cells(self):
        print('Cells and mappings:')
        for cell in self.cells_lists[0] + self.cells_lists[1] + self.cells_lists[2]:
            if cell.dim == 0:
                print(cell.name)
            else:
                print(cell.name + ' -> ', end='')
                print(*(cell.name for cell, _ in cell.boundary_cells))

    def nested_lcs_persistence(self, lcq_level = 2, verbose = False,
                               print_timings = False, p = 0):
        # The LCS barcode of one layer, over Q (p = 0) or F_p: see
        # lcs_pipelines.nested_lcs_persistence.
        return lcs_pipelines.nested_lcs_persistence(
            self, lcq_level = lcq_level, verbose = verbose,
            print_timings = print_timings, p = p,
        )

    def lcs_barcodes(self, max_layer = 2, verbose = False, print_timings = False,
                     p = 0):
        # LCS barcodes of layers 1, ..., max_layer, {layer: barcode}, over
        # Q (p = 0) or F_p: see lcs_pipelines.lcs_barcodes.
        return lcs_pipelines.lcs_barcodes(
            self, max_layer = max_layer, verbose = verbose,
            print_timings = print_timings, p = p,
        )

    def plot_barcodes(self, max_layer = 2, barcodes = None, title = None,
                      collapse = False, p = 0):
        """
        Plots the LCS barcodes of layers 1, ..., max_layer side by side, on
        the same axis: the filtration levels, or the scale of each level
        when self.scales is set. barcodes, as lcs_barcodes returns them,
        saves computing them again (its layers are then the ones drawn).
        collapse = True draws repeated bars once, labelled with their
        number, for layers with many bars. p (a prime) computes and labels
        the barcodes over F_p instead of Q. Returns the matplotlib figure;
        in a script, show it with matplotlib.pyplot.show().
        """
        import matplotlib.pyplot as plt

        from lcq_persistence import plotting

        if barcodes is None:
            barcodes = self.lcs_barcodes(max_layer = max_layer, p = p)
        layers = sorted(barcodes)
        fig, axes = plt.subplots(1, len(layers), squeeze = False,
                                 figsize = (4.5 * len(layers), 3))
        options = {'collapse': collapse, 'scales': self.scales}
        if self.scale_label is not None:
            options['scale_label'] = self.scale_label
        field = f' over $\\mathbf{{F}}_{{{p}}}$' if p else ''
        for ax, layer in zip(axes[0], layers):
            title_k = rf'$\mathrm{{lcq}}_{{{layer}}}${field}'
            plotting.draw_barcode(ax, barcodes[layer], title_k,
                                  self.filtration_levels + 1,
                                  legend_title = 'lcq level', **options)
        if title is not None:
            fig.suptitle(title)
        fig.tight_layout()
        return fig

    def plot_complex(self, scale = None, level = None, color = '#ED333B',
                     title = None, elev = 60, azim = -90):
        """
        Draws the complex at a level (by default the last one, or the last
        one whose scale is at most scale), from the coordinates of its
        0-cells, self.points: its vertices, edges and faint 2-cells, in 3D,
        seen from elev and azim (in degrees, as matplotlib's view_init).
        For the Rips examples, or a complex from from_simplex_tree(st,
        points). Returns the matplotlib figure.
        """
        import matplotlib.pyplot as plt

        from lcq_persistence import plotting

        fig = plt.figure(figsize = (6, 4))
        fig.subplots_adjust(left = 0, right = 1, bottom = 0, top = 0.92)
        ax = fig.add_subplot(projection = '3d')
        plotting.draw_complex(ax, self, scale = scale, level = level,
                              color = color, title = title)
        ax.view_init(elev = elev, azim = azim)
        return fig
