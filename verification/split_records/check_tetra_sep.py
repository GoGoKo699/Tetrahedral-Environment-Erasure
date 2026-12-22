"""Exact separable measurement certificate at Schmidt parameter 4/5.

Only the standard library is needed. The script constructs 25 orbits of
product effects. For each it first checks perfect erasure on the four
markers, then solves for positive orbit coefficients and verifies their
sum is the identity. No LOCC implementation is implied.
"""

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from fractions import Fraction as F
from itertools import product

SEEDS = """
13 -15 12 -5 14 -6 -4 3 4
13 -15 12 -5 26 -11 -8 6 7
5 15 -10 4 69 -5 -3 1 1
10 12 7 -15 73 4 5 0 1
-4 3 -15 8 26 3 0 -2 -3
10 -8 15 -3 15 -2 -1 1 2
10 -8 15 -3 31 -3 -1 2 3
10 -8 15 -3 43 -4 -1 3 4
-15 0 -14 0 24 -1 -1 0 0
-15 0 -14 0 39 0 -1 0 0
11 12 -5 15 47 -3 -3 0 -1
11 12 -5 15 56 -3 -4 0 -1
11 12 -5 15 82 -4 -6 -1 -2
5 15 -11 6 73 -5 -3 1 1
5 15 -11 6 84 -6 -4 1 0
-15 0 -15 0 35 0 -1 0 0
-15 0 -15 0 38 0 -1 0 0
9 -6 3 15 12 1 1 0 0
9 -6 3 15 24 1 2 0 0
9 -6 3 15 25 2 2 0 0
9 -6 3 15 75 4 5 0 1
9 -6 3 15 85 5 6 1 0
10 12 -7 15 55 -3 -4 0 -1
8 -7 4 15 69 3 5 0 1
12 0 -1 15 60 0 0 1 0
"""


class Q:
    """Rational a + b sqrt(3). All order and equality tests are exact."""

    def __init__(self, a, b=0):
        if isinstance(a, Q):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = F(a), F(b)

    def __add__(self, other):
        y = Q(other)
        return Q(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __sub__(self, other):
        y = Q(other)
        return Q(self.a - y.a, self.b - y.b)

    def __rsub__(self, other):
        return Q(other) - self

    def __mul__(self, other):
        y = Q(other)
        return Q(self.a * y.a + 3 * self.b * y.b, self.a * y.b + self.b * y.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = Q(other)
        d = y.a**2 - 3 * y.b**2
        return self * Q(y.a / d, -y.b / d)

    def __eq__(self, other):
        y = Q(other)
        return self.a == y.a and self.b == y.b

    def positive(self):
        a, b = self.a, self.b
        if a >= 0 and b >= 0:
            return a + b > 0
        if a <= 0 and b <= 0:
            return False
        return (a * a > 3 * b * b) == (a > 0)


S = Q(0, 1)
LAM = F(4, 5)
# Coordinates are (Alice Schmidt bit, marker, Bob Schmidt bit, Fourier index).
INDEX = list(product(range(2), range(2), range(2), range(4)))
C = [(i + (0, 0, -1, 1)[j]) % 3 for a, i, b, j in INDEX]
D = [a - b for a, i, b, j in INDEX]
PAIRS = [
    (i, j) for i in range(32) for j in range(i + 1) if C[i] == C[j] and D[i] == D[j]
]
# sqrt(3) times one tetrahedral swap on Alice and the paired swap on Bob.
U = ((1, 1), (2, -1))
P3 = ((0, 3, 3, 3), (1, 2, -1, -1), (1, -1, -1, 2), (1, -1, 2, -1))
# Gram matrix after the normalized three-point Fourier transform.
B = (
    (1, S / 2, 0, 0),
    (S / 2, (1 + S) / 3, 0, 0),
    (0, 0, (1 - S / 2) / 3, 0),
    (0, 0, 0, (1 - S / 2) / 3),
)


def target(i, j):
    a, u, b, k = INDEX[i]
    if INDEX[i][:3] != INDEX[j][:3]:
        return Q(0)
    return Q(B[k][INDEX[j][3]]) * (1 + u) * (LAM if b == 0 else 1 - LAM)


def vector(row):
    """Choose the first Bob sector so all four overlaps are h."""
    a, b, d, e, h, v, *w = row
    rhs = [
        (h * S if j == 0 else Q(0)) - d * w[j] - e * w[(j + 1) % 3] for j in range(3)
    ]
    # Invert a I + b F with (F w)_j = w_{j+1} and F^3 = I.
    y = [
        (a * a * rhs[j] - a * b * rhs[(j + 1) % 3] + b * b * rhs[(j + 2) % 3])
        / (a**3 + b**3)
        for j in range(3)
    ]
    z = Q(h - d * v) / a
    assert a * z + d * v == h
    assert all(a * y[j] + b * y[(j + 1) % 3] == rhs[j] for j in range(3))
    return [xi * Q(yj) for xi in (a, b, d, e) for yj in (z, *y, v, *w)]


def orbit(row):
    """Sum over the four labels, averaging over both threefold rotations."""
    z = vector(row)
    turns = [[Q(0) for i in INDEX] for r in range(3)]
    for i, (a, u, b, k) in enumerate(INDEX):
        for j, (a2, u2, b2, l) in enumerate(INDEX):
            if a == a2 and b == b2:
                turns[C[j]][i] += z[j] * U[u][u2] * P3[k][l] / 3
    return [z[i] * z[j] + sum(t[i] * t[j] for t in turns) for i, j in PAIRS]


def weights(rows, rhs):
    """Solve the rectangular orbit equations by elimination in Q(sqrt(3))."""
    cols = len(rows[0])
    work = [list(r) + [b] for r, b in zip(rows, rhs)]
    for j in range(cols):
        p = next(i for i in range(j, len(work)) if work[i][j] != 0)
        work[p], work[j] = work[j], work[p]
        work[j] = [a / work[j][j] for a in work[j]]
        for i in range(len(work)):
            if i != j and work[i][j] != 0:
                work[i] = [a - work[i][j] * b for a, b in zip(work[i], work[j])]
    return [work[j][-1] for j in range(cols)]


def verify():
    assert __debug__, "Run without -O."
    seeds = [list(map(int, line.split())) for line in SEEDS.strip().splitlines()]
    rows = list(zip(*(orbit(row) for row in seeds)))
    rhs = [target(i, j) for i, j in PAIRS]
    p = weights(rows, rhs)
    assert len(p) == 25 and all(x.positive() for x in p)
    assert all(sum(a * b for a, b in zip(row, p)) == v for row, v in zip(rows, rhs))
    assert sum(x * row[4] ** 2 for x, row in zip(p, seeds)) == Q(F(1, 4))
    return seeds, p


if __name__ == "__main__":
    verify()
    print(
        f"Verified {len(PAIRS)} orbit equations, 25 positive weights and 4 equal phase probabilities at lambda = {LAM}."
    )
