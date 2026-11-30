"""
Exact integer linear algebra, with Python integers: extended gcd, an
incremental row Hermite normal form, the Smith normal form with its column
transforms, sparse matrices, and matrix products and ranks over Q or F_p.
"""

from math import gcd


def ext_gcd(a, b):
    """(g, s, t) with s a + t b = g = gcd(a, b) >= 0."""
    s0, s1, t0, t1 = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    if a < 0:
        return -a, -s0, -t0
    return a, s0, t0


def _combine(a, u, b, v):
    # a u + b v for sparse rows (dicts column -> integer).
    out = {}
    if a:
        for k, x in u.items():
            out[k] = a * x
    if b:
        for k, x in v.items():
            y = out.get(k, 0) + b * x
            if y:
                out[k] = y
            else:
                out.pop(k, None)
    return out


class HermiteNormalForm:
    """
    Row Hermite normal form over Z, built one row at a time. Rows are sparse
    (dicts column -> integer). The pivot of a row is its leftmost nonzero
    entry, made positive; after reduce_above, the entries above a pivot p
    lie in [0, p). A column without pivot is free. rows maps each pivot
    column to its row.
    """

    def __init__(self):
        self.rows = {}

    def insert(self, row):
        row = {k: x for k, x in row.items() if x}
        rows = self.rows
        while row:
            p = min(row)
            a = row[p]
            if a < 0:
                row = {k: -x for k, x in row.items()}
                a = -a
            h = rows.get(p)
            if h is None:
                rows[p] = row
                return
            b = h[p]
            if a % b == 0:
                row = _combine(1, row, -(a // b), h)
            else:
                g, s, t = ext_gcd(b, a)
                rows[p] = _combine(s, h, t, row)
                row = _combine(b // g, row, -(a // g), h)

    def reduce_above(self):
        pivots = sorted(self.rows)
        for i, p in enumerate(pivots):
            h = self.rows[p]
            hp = h[p]
            for q in pivots[:i]:
                x = self.rows[q].get(p, 0)
                if x and not 0 <= x < hp:
                    self.rows[q] = _combine(1, self.rows[q], -(x // hp), h)

    def pivot(self, column):
        """Pivot entry of a column, or 0 if the column is free."""
        row = self.rows.get(column)
        return row[column] if row else 0


def _identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def smith_form(rows, ncols):
    """
    Smith normal form of the integer matrix with the given rows (each a list
    of ncols integers). Returns (d, V, Vinv): d has ncols entries, the
    diagonal of the Smith form followed by zeros; V and its inverse Vinv are
    unimodular ncols x ncols matrices with U A V = diag(d) for some
    unimodular U. So the row space of A times V is the row space of
    diag(d): an abelian group Z^ncols / (row space of A) is the direct sum
    of the Z / d_j, and x maps to the Smith coordinates x V.
    """
    A = [list(r) for r in rows if any(r)]
    m, n = len(A), ncols
    V, Vinv = _identity(n), _identity(n)

    def swap_columns(i, j):
        for row in A:
            row[i], row[j] = row[j], row[i]
        for row in V:
            row[i], row[j] = row[j], row[i]
        Vinv[i], Vinv[j] = Vinv[j], Vinv[i]

    def add_column(j, i, q):
        # column j += q * column i
        for row in A:
            row[j] += q * row[i]
        for row in V:
            row[j] += q * row[i]
        Vinv[i] = [x - q * y for x, y in zip(Vinv[i], Vinv[j])]

    t = 0
    while t < min(m, n):
        entries = [(abs(A[i][j]), i, j) for i in range(t, m) for j in range(t, n)
                   if A[i][j]]
        if not entries:
            break
        _, i, j = min(entries)
        A[t], A[i] = A[i], A[t]
        swap_columns(t, j)
        while True:
            for i in range(t + 1, m):
                if A[i][t]:
                    q = A[i][t] // A[t][t]
                    A[i] = [x - q * y for x, y in zip(A[i], A[t])]
            for j in range(t + 1, n):
                if A[t][j]:
                    add_column(j, t, -(A[t][j] // A[t][t]))
            rest_col = [(abs(A[i][t]), i) for i in range(t + 1, m) if A[i][t]]
            rest_row = [(abs(A[t][j]), j) for j in range(t + 1, n) if A[t][j]]
            if rest_col or rest_row:
                # a remainder is smaller than the pivot: make it the pivot
                if rest_col and (not rest_row or rest_col[0] <= rest_row[0]):
                    _, i = min(rest_col)
                    A[t], A[i] = A[i], A[t]
                else:
                    _, j = min(rest_row)
                    swap_columns(t, j)
                continue
            bad = next((i for i in range(t + 1, m) for j in range(t + 1, n)
                        if A[i][j] % A[t][t]), None)
            if bad is None:
                break
            A[t] = [x + y for x, y in zip(A[t], A[bad])]
        if A[t][t] < 0:
            A[t] = [-x for x in A[t]]
        t += 1

    d = [A[i][i] for i in range(t)] + [0] * (n - t)
    return d, V, Vinv


def matrix_product(A, B, ncols):
    # A (rows) times B, B with ncols columns (needed when B has no rows).
    # Both are mostly sparse (maps between layers are close to the
    # identity), so only the nonzero entries are visited.
    B_rows = [[(j, x) for j, x in enumerate(row) if x] for row in B]
    product = []
    for row in A:
        out = [0] * ncols
        for k, a in enumerate(row):
            if a:
                for j, x in B_rows[k]:
                    out[j] += a * x
        product.append(out)
    return product


def is_identity(M):
    return all(x == (i == j) for i, row in enumerate(M) for j, x in enumerate(row))


class SparseMatrix:
    """
    An integer matrix kept by its nonzero entries: rows[i] = {column:
    value}, with ncols columns. It reads like the dense list of rows (len,
    indexing, iteration and == give lists of ncols integers), so small
    examples compare with plain lists, while the maps between layers with
    thousands of generators (mostly the identity) stay small. Products
    (A @ B) only visit the nonzero entries.
    """

    def __init__(self, rows, ncols):
        self.rows = rows
        self.ncols = ncols
        self.identity = False

    @classmethod
    def make_identity(cls, n):
        M = cls([{i: 1} for i in range(n)], n)
        M.identity = True
        return M

    def is_identity(self):
        return self.identity or len(self.rows) == self.ncols and all(
            len(row) == 1 and row.get(i) == 1 for i, row in enumerate(self.rows)
        )

    def __matmul__(self, other):
        product = []
        for row in self.rows:
            out = {}
            for k, a in row.items():
                for j, x in other.rows[k].items():
                    out[j] = out.get(j, 0) + a * x
            product.append({j: x for j, x in out.items() if x})
        return SparseMatrix(product, other.ncols)

    def __len__(self):
        return len(self.rows)

    def __getitem__(self, i):
        row = [0] * self.ncols
        for j, x in self.rows[i].items():
            row[j] = x
        return row

    def __iter__(self):
        return (self[i] for i in range(len(self.rows)))

    def __eq__(self, other):
        if isinstance(other, SparseMatrix):
            return self.ncols == other.ncols and self.rows == other.rows
        return list(self) == [list(row) for row in other]

    __hash__ = None

    def __repr__(self):
        return f'SparseMatrix({list(self)!r})'


def sparse_matrix(rows, ncols):
    """The SparseMatrix of a dense list of rows."""
    return SparseMatrix([{j: x for j, x in enumerate(row) if x} for row in rows],
                        ncols)


def check_field(p):
    """Raises ValueError unless p is 0 (the field Q) or a prime (F_p)."""
    if p and (p < 2 or any(p % d == 0 for d in range(2, int(p ** 0.5) + 1))):
        raise ValueError(f'p must be 0 (for Q) or a prime (for F_p), not {p!r}')


def matrix_rank(A, p = 0):
    """
    Rank over Q (p = 0) or over F_p, by Gaussian elimination on sparse
    rows (the maps between layers are close to the identity). The rows of
    A are lists, or dicts column -> value (SparseMatrix.rows).
    """
    pivots = {} # leading column -> row
    for r in A:
        entries = r.items() if isinstance(r, dict) else enumerate(r)
        row = {j: x % p if p else x for j, x in entries if (x % p if p else x)}
        while row:
            c = min(row)
            top = pivots.get(c)
            if top is None:
                pivots[c] = row
                break
            a, b = top[c], row[c]
            if p:
                f = b * pow(a, -1, p) % p
                row = {j: x % p for j, x in _combine(1, row, -f, top).items() if x % p}
            else:
                row = _combine(a, row, -b, top)
                g = gcd(*row.values()) if row else 1 # keeps the entries small
                if g > 1:
                    row = {j: x // g for j, x in row.items()}
    return len(pivots)
