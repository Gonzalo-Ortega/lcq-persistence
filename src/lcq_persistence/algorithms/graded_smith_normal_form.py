"""
Barcodes of graded k[t]-module presentations, over k = Q (or F_p for
graded_barcode):

    GradedSNF       graded Smith normal form (dense), with the basis changes
    graded_barcode  the same bars by a sparse column reduction, much faster,
                    over Q or F_p
    matrix_columns  a dense GradedSNF matrix as graded_barcode's columns

Run the file for the two examples of Skraba and Vejdemo-Johansson.
"""

from fractions import Fraction

from lcq_persistence.algorithms.persistent_nilpotent_quotients.integer_linalg import (
    check_field,
)


class GradedSNF:
    """
    Graded Smith Normal Form over k[t] (Skraba-Vejdemo-Johansson style).

    We represent a presentation map  i: R -> G  (relations R into a free
    module of generators G) as a matrix M with:
        - rows    = basis of G ("generators"), each with a degree
        - columns = basis of R ("relations"),  each with a degree
    Entry M[row][col] is the SCALAR coefficient c such that the true,
    homogeneous k[t]-coefficient is  c * t^(col_deg - row_deg).
    This is forced to be zero whenever col_deg < row_deg (no negative
    powers of t), which is why we only ever store the scalar part.
    """

    def __init__(self, row_degrees, col_degrees, matrix,
                 row_names=None, col_names=None):
        self.row_deg = list(row_degrees)
        self.col_deg = list(col_degrees)
        self.M = [[Fraction(x) for x in row] for row in matrix]
        self.nrows = len(self.row_deg)
        self.ncols = len(self.col_deg)
        self.row_names = row_names or [f"g{i}" for i in range(self.nrows)]
        self.col_names = col_names or [f"r{j}" for j in range(self.ncols)]

        # symbolic expression of each *current* generator/relation basis
        # element in terms of the ORIGINAL basis:
        #   expr[i] : {original_index: {t_exponent: coeff}}
        self.row_expr = [{i: {0: Fraction(1)}} for i in range(self.nrows)]
        self.col_expr = [{j: {0: Fraction(1)}} for j in range(self.ncols)]

        self.row_finished = [False] * self.nrows
        self.col_finished = [False] * self.ncols

        # sanity check: matrix must respect the grading
        for i in range(self.nrows):
            for j in range(self.ncols):
                if self.M[i][j] != 0 and self.col_deg[j] < self.row_deg[i]:
                    raise ValueError(
                        f"Entry ({i},{j}) nonzero but col degree "
                        f"{self.col_deg[j]} < row degree {self.row_deg[i]}"
                    )

    @staticmethod
    def _add_poly(target, source, coeff, exp):
        """target += coeff * t^exp * source  (in-place, poly-dict form)"""
        for orig, poly in source.items():
            t = target.setdefault(orig, {})
            for e, c in poly.items():
                ne = e + exp
                t[ne] = t.get(ne, Fraction(0)) + coeff * c
                if t[ne] == 0:
                    del t[ne]
            if not t:
                del target[orig]

    def run(self, verbose=False):
        step = 0
        while True:
            unfinished_cols = [j for j in range(self.ncols) if not self.col_finished[j]]
            if not unfinished_cols:
                break
            jstar = min(unfinished_cols, key=lambda j: self.col_deg[j])

            candidates = [i for i in range(self.nrows)
                          if not self.row_finished[i] and self.M[i][jstar] != 0]
            if not candidates:
                self.col_finished[jstar] = True
                continue

            # pivot = candidate row of MAXIMUM degree (= smallest t-power
            # entry) so it can be used to clear all lower-degree rows
            istar = max(candidates, key=lambda i: self.row_deg[i])
            pivot_val = self.M[istar][jstar]
            step += 1
            if verbose:
                print(f"step {step}: pivot = ({self.row_names[istar]}, "
                      f"{self.col_names[jstar]}) = {pivot_val}")

            # 1) clear the rest of column j* using row operations.
            # NOTE on bookkeeping: this operation is the basis change
            #   g_istar  ->  g_istar' = g_istar - lam * t^dexp * g_q
            # Because it's a change of coordinates for the WHOLE ambient
            # free module G, the matrix VALUES that move are row q's
            # (row q absorbs the correction so that every relation is
            # still expressed correctly), while row q's *identity* never
            # changes (it is still literally g_q). Conversely row istar's
            # VALUES don't move, but its *identity* is what changes (to
            # g_istar'). So the label update belongs on row_expr[istar],
            # not row_expr[q] -- update the matrix at q, the label at istar.
            for q in candidates:
                if q == istar:
                    continue
                lam = -self.M[q][jstar] / pivot_val
                dexp = self.row_deg[istar] - self.row_deg[q]
                if dexp < 0:
                    raise RuntimeError("invalid direction - pivot choice bug")
                for c in range(self.ncols):
                    self.M[q][c] += lam * self.M[istar][c]
                self._add_poly(self.row_expr[istar], self.row_expr[q], -lam, dexp)

            # 2) clear the rest of row i* using column operations
            for c in range(self.ncols):
                if c == jstar or self.M[istar][c] == 0:
                    continue
                if self.col_deg[c] < self.col_deg[jstar]:
                    # can't use j* (lower degree) to fix a lower-degree column c
                    continue
                mu = -self.M[istar][c] / pivot_val
                eexp = self.col_deg[c] - self.col_deg[jstar]
                for r in range(self.nrows):
                    self.M[r][c] += mu * self.M[r][jstar]
                self._add_poly(self.col_expr[c], self.col_expr[jstar], mu, eexp)

            self.row_finished[istar] = True
            self.col_finished[jstar] = True

    def _poly_str(self, poly, names):
        terms = []
        for orig in sorted(poly.keys()):
            for e, c in sorted(poly[orig].items()):
                if c == 0:
                    continue
                coeff = "" if c == 1 else ("-" if c == -1 else str(c))
                tpow = "" if e == 0 else ("t*" if e == 1 else f"t^{e}*")
                terms.append(f"{coeff}{tpow}{names[orig]}")
        return " + ".join(terms).replace("+ -", "- ") if terms else "0"

    def report(self, verbose = False):
        if verbose:
            print("Final matrix (rows=generators, cols=relations):")
            header = "        " + "  ".join(f"{n:>6}" for n in self.col_names)
            print(header)
            for i in range(self.nrows):
                vals = "  ".join(f"{self.M[i][j]!s:>6}" for j in range(self.ncols))
                print(f"{self.row_names[i]:>6}  {vals}")
            print()
            print("New generators:")
            for i in range(self.nrows):
                expr = self._poly_str(self.row_expr[i], self.row_names)
                print(f"  {self.row_names[i]}' = {expr}   (degree {self.row_deg[i]})")
            print("New relations:")
            for j in range(self.ncols):
                expr = self._poly_str(self.col_expr[j], self.col_names)
                print(f"  {self.col_names[j]}' = {expr}   (degree {self.col_deg[j]})")
            print()
        print("Barcode:")
        for birth, death in self.barcode():
            if death == float('inf'):
                print(f"  bar: [{birth}, ∞)")
            else:
                print(f"  bar: [{birth}, {death}) (length {death - birth})")

    def barcode(self):
        """
        Bars of the reduced matrix as a list of (birth, death), with
        death = float('inf') for bars that never die. Zero-length bars
        are dropped. Call run() first.
        """
        bars = []
        paired_rows = set()
        for j in range(self.ncols):
            nz = [i for i in range(self.nrows) if self.M[i][j] != 0]
            if len(nz) == 0:
                # relation -> 0 (redundant relation)
                pass
            elif len(nz) == 1:
                i = nz[0]
                paired_rows.add(i)
                if self.col_deg[j] > self.row_deg[i]:
                    bars.append((self.row_deg[i], self.col_deg[j]))
            else:
                print(f"  WARNING: column {self.col_names[j]} not fully reduced: "
                      f"nonzero at rows {[self.row_names[i] for i in nz]}")
        # a row with no nonzero entry in any column was never used as a
        # pivot, i.e. no relation ever kills that generator -> infinite bar
        for i in range(self.nrows):
            if i not in paired_rows:
                bars.append((self.row_deg[i], float('inf')))
        return bars


def graded_barcode(row_degrees, col_degrees, columns, p = 0):
    """
    Barcode of the graded k[t]-module with the given presentation, by the
    standard persistence column reduction on sparse columns: the same bars
    as GradedSNF(...).run(); .barcode(), sorted, without the dense matrix.
    The field k is Q (p = 0) or F_p (p prime): the scalars are then read
    modulo p.

    columns[j] = {row: c} holds the nonzero scalars of relation j, as in
    GradedSNF: the k[t]-coefficient is c * t^(col_degrees[j] - row_degree).
    Rows are ordered by degree (ties by index), and the columns are reduced
    in order of degree, each by the reduced columns before it, which only
    multiplies those by nonnegative powers of t. A reduced column whose
    last row in that order is i kills generator i: the bar
    [row_degrees[i], col_degrees[j]), dropped if empty. Rows that are
    never last give the infinite bars. Only nonzero entries are visited, so
    presentations with tens of thousands of rows (a Rips filtration with
    one level per edge) take seconds, where GradedSNF does not finish.
    """
    check_field(p)
    position = [0] * len(row_degrees)
    for q, i in enumerate(sorted(range(len(row_degrees)),
                                 key = lambda i: (row_degrees[i], i))):
        position[i] = q
    reduced = {} # last row -> the reduced column ending there
    bars = []
    for j in sorted(range(len(col_degrees)), key = lambda j: (col_degrees[j], j)):
        if p:
            column = {i: c % p for i, c in columns[j].items() if c % p}
        else:
            column = {i: Fraction(c) for i, c in columns[j].items() if c}
        while column:
            last = max(column, key = position.__getitem__)
            other = reduced.get(last)
            if other is None:
                reduced[last] = column
                if col_degrees[j] > row_degrees[last]:
                    bars.append((row_degrees[last], col_degrees[j]))
                break
            if p:
                factor = column[last] * pow(other[last], -1, p) % p
            else:
                factor = column[last] / other[last]
            for i, c in other.items():
                value = column.get(i, 0) - factor * c
                if p:
                    value %= p
                if value:
                    column[i] = value
                else:
                    column.pop(i, None)
    bars += [(degree, float('inf')) for i, degree in enumerate(row_degrees)
             if i not in reduced]
    return sorted(bars)


def matrix_columns(matrix, ncols):
    """The columns of a dense GradedSNF matrix, as graded_barcode takes them."""
    columns = [{} for _ in range(ncols)]
    for i, row in enumerate(matrix):
        for j, c in enumerate(row):
            if c:
                columns[j][i] = c
    return columns

# Example 1 from Skraba & Vejdemo-Johansson, Section 3.1.3
def _graded_snf_example_1():
    row_names = ["z1", "z2", "z3", "z4", "z5", "z6"]
    row_deg   = [1, 1, 2, 2, 3, 4]
    col_names = ["r1", "r2", "r3", "r4", "r5", "r6", "r7"]
    col_deg   = [2, 2, 3, 3, 4, 5, 6]

    # matrix[row][col] = scalar coefficient c s.t. true coeff is
    # c * t^(col_deg-row_deg)
    M = [
        # r1 r2 r3 r4 r5 r6 r7
        [-1, 0, 0, -1, -1, 0, 0],  # z1
        [1, -1, 0, 0, 0, 0, 0],  # z2
        [0, 1, -1, 0, 1, 0, 0],  # z3
        [0, 0, 1, 1, 0, 0, 0],  # z4
        [0, 0, 0, 0, 0, 0, 1],  # z5
        [0, 0, 0, 0, 0, 1, -1],  # z6
    ]

    snf = GradedSNF(row_deg, col_deg, M, row_names, col_names)
    snf.run(verbose=True)
    print()
    snf.report(verbose=True)

# Example 2 from Skraba & Vejdemo-Johansson, Section 3.1.3 / Figure 3
def _graded_snf_example_2():
    # generators x,y,z,u,v in degrees 1,1,2,3,3
    # relations:
    #   r1 = z + t x + t y                (deg 2)
    #   r2 = u + t^2 x + t^2 y            (deg 3)
    #   r3 = t v + t^2 z + t^3 y          (deg 4)
    #   r4 = t u + t^2 z + t^3 y          (deg 4)
    row_names = ["x", "y", "z", "u", "v"]
    row_deg   = [1, 1, 2, 3, 3]
    col_names = ["r1", "r2", "r3", "r4"]
    col_deg   = [2, 3, 4, 4]

    # matrix[row][col] = scalar coefficient c s.t. true coeff is
    # c * t^(col_deg-row_deg)
    M = [
        # r1 r2 r3 r4
        [1, 1, 0, 0],  # x
        [1, 1, 1, 1],  # y
        [1, 0, 1, 1],  # z
        [0, 1, 0, 1],  # u
        [0, 0, 1, 0],  # v
    ]

    snf = GradedSNF(row_deg, col_deg, M, row_names, col_names)
    snf.run(verbose=True)
    print()
    snf.report(verbose=True)

if __name__ == "__main__":
    _graded_snf_example_1()
    _graded_snf_example_2()
