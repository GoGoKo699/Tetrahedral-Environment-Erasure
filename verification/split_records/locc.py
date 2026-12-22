"""Exact five-step LOCC certificate. Only SymPy is required.

Order B marker labels by Fourier coordinates c,z,x,y with columns
(1,1,1,1)/2, (3,-1,-1,-1)/sqrt(12), (0,1,w,w^2)/sqrt(3)
and the conjugate of x, w=exp(2 pi i/3). For a physical Gram F = 3 F_{h,0} on
the marker labels with the controlled bit outermost, the unknown X
below is F in that basis, multiplied on each side by diag(1,sqrt(2))
tensor I. This permits all arithmetic in Q(sqrt(3)).
"""

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

import sympy as sy
from sympy.polys.matrices import DomainMatrix

# coords(p,q,z) is the Fourier transform of diag(p,q,z,z).
sqrt3 = sy.sqrt(3)
Q = sy.Rational


def coords(p, q, z):
    return sy.Matrix(
        [
            [
                (p + q + 2 * z) / 4,
                (3 * p - q - 2 * z) * sqrt3 / 12,
                (q - z) * sqrt3 / 6,
                (q - z) * sqrt3 / 6,
            ],
            [
                (3 * p - q - 2 * z) * sqrt3 / 12,
                (9 * p + q + 2 * z) / 12,
                (z - q) / 6,
                (z - q) / 6,
            ],
            [(q - z) * sqrt3 / 6, (z - q) / 6, (q + 2 * z) / 3, (q - z) / 3],
            [(q - z) * sqrt3 / 6, (z - q) / 6, (q - z) / 3, (q + 2 * z) / 3],
        ]
    )


C0 = coords(sy.S(1), sqrt3 / 3, sqrt3 / 3)
C1 = sy.Matrix(
    [
        [0, 0, 0, sqrt3 / 2],
        [0, 0, 0, -Q(1, 2)],
        [sqrt3 / 2, -Q(1, 2), 0, 0],
        [0, 0, 1, 0],
    ]
) * (sqrt3 / 3)
Zinv = (
    sqrt3 * (4 * C0.row(0).T * C0.row(0) + 8 * C1.row(0).T * C1.row(0))
    - (sqrt3 + 1) * sy.eye(4)
).applyfunc(sy.expand)
W0 = (C0 * Zinv).applyfunc(sy.expand)
W1 = (C1 * Zinv).applyfunc(sy.expand)
B = sy.diag(1 + 3 * sqrt3 / 2, 1 - sqrt3 / 2, 1 - sqrt3 / 2, 1 - sqrt3 / 2)

L = (
    sy.Matrix(
        [
            [0, 0, 3, -3],
            [0, 0, -sqrt3, sqrt3],
            [-3, sqrt3, 0, 2 * sqrt3],
            [3, -sqrt3, -2 * sqrt3, 0],
        ]
    )
    / 6
)


def check_fourier_conventions():
    """Derive the constants directly from the path-coordinate matrices."""
    w = (-1 + sy.I * sqrt3) / 2
    V = (
        sy.Matrix(
            [
                [1, 1, 1, 1],
                [sqrt3, -1 / sqrt3, -1 / sqrt3, -1 / sqrt3],
                [0, 2 / sqrt3, 2 * w / sqrt3, 2 * w**2 / sqrt3],
                [0, 2 / sqrt3, 2 * w**2 / sqrt3, 2 * w / sqrt3],
            ]
        ).T
        / 2
    )
    assert (V.H * V).expand() == sy.eye(4)
    marker = sy.Matrix(
        [[1, 1 / sqrt3, 1 / sqrt3, 1 / sqrt3], [0, 1 / sqrt3, w / sqrt3, w**2 / sqrt3]]
    )
    assert (V.H * sy.diag(*marker.row(0)) * V - C0).expand() == sy.zeros(4)
    assert (V.H * sy.diag(*marker.row(1)) * V - C1).expand() == sy.zeros(4)
    raw_gram = marker.H * sy.diag(1, 2) * marker
    raw_inverse = sqrt3 * raw_gram - (1 + sqrt3) * sy.eye(4)
    assert (V.H * raw_inverse * V - Zinv).expand() == sy.zeros(4)
    # Prove the compression constraints enforce physical diagonality.
    p, q, z = sy.symbols("p q z", real=True)
    assert (V.H * sy.diag(p, q, z, z) * V - coords(p, q, z)).expand() == sy.zeros(4)
    assert (V.H * sy.diag(0, 0, 1, -1) * V - sy.I * L).expand() == sy.zeros(4)


check_fourier_conventions()


# W0 and sqrt(2)*W1 are the two row blocks of the orthogonal
# discrimination signals with the physical B matrix factored out.
# The last four equations require the tetrahedral
# average of each prefilter to have the correct total strength.
def entry(i, j):
    """Index within the upper triangle of a symmetric 8 by 8 matrix."""
    i, j = sorted((i, j))
    return (15 - i) * i // 2 + j


def constraints(k, ts):
    """Build signal and completeness constraints at k = sqrt(2) (2 lambda - 1)."""
    vs = list(sy.symbols("v0:82"))
    Fs = [sy.Matrix(8, 8, lambda i, j: vs[s * 36 + entry(i, j)]) for s in range(2)]
    eqs = []
    for s0, (x, t) in enumerate(zip(Fs, ts)):
        if s0 == 0:
            # (1,i) and (1,-i) give complex conjugate compressions.
            # i*L is the Fourier transform of diag(0,0,1,-1).
            assert t == sy.I
            a = W0.col_join(sy.zeros(4))
            b = sy.zeros(4).col_join(W1)
            M = a.T * x * a + b.T * x * b
            Mi = a.T * x * b - b.T * x * a
            parts = coords(*vs[72:75])
            eqs.extend([M[i, j] - parts[i, j] for i in range(4) for j in range(i, 4)])
            eqs.extend(
                [Mi[i, j] - vs[75] * L[i, j] for i in range(4) for j in range(i + 1, 4)]
            )
            continue
        for b0, (a, b) in enumerate([(1, t), (-t, 1)]):
            m = (a * W0).col_join(b * W1)
            M = m.T * x * m
            j = 76 + b0 * 3
            parts = coords(*vs[j : j + 3])
            eqs.extend([M[i, j] - parts[i, j] for i in range(4) for j in range(i, 4)])
    X = Fs[0] + Fs[1]
    Y = X[:4, :4]
    D = X[:4, 4:]
    eqs.extend(
        [
            Y[i, j] - X[i + 4, j + 4] / 2
            for i, j in [(0, 0), (0, 1), (1, 1), (2, 2), (3, 3)]
        ]
    )
    eqs.extend(
        [
            D[0, 1] - D[1, 0],
            Y[0, 0] - B[0, 0],
            Y.trace() - 4,
            D[0, 0] - k * B[0, 0],
            D.trace() - 4 * k,
        ]
    )
    return sy.linear_eq_to_matrix([eq.expand() for eq in eqs], vs)


# The following integers, divided by 10^10, specify the free entries
# of the two upper triangles concatenated in row-major order.
free = {
    13: 182930341,
    16: -9926034,
    18: -724716155,
    19: 1073084544,
    20: -578491670,
    22: -1508903453,
    23: 274339432,
    24: 977067927,
    25: 637401458,
    28: -89592412,
    29: 468341798,
    31: 220432181,
    32: 1239319469,
    34: 444454201,
    35: 1754552571,
    41: -1943342013,
    44: 441752258,
    48: 322395560,
    52: -115552899,
    53: -247294593,
    54: 85360871,
    55: 188008253,
    57: 431338834,
    58: 922604468,
    59: -318549722,
    60: -701625719,
    61: -256781399,
    62: 1975049700,
    63: -681636456,
    64: -1501274564,
    65: -549528537,
    66: 235320040,
    67: 518257210,
    68: 189686240,
    69: 1141509735,
    70: 417798916,
    71: 152942656,
}
k = Q(34819, 50000)
slopes = [sy.I, -Q(9, 20)]
A, b = constraints(k, slopes)
given = sy.eye(82)[list(free), :]
values = sy.Matrix([Q(n, 10**10) for n in free.values()])
system = A.row_join(b).col_join(given.row_join(values))
reduced, pivots = DomainMatrix.from_Matrix(system, extension=True).rref()
assert pivots == tuple(range(82))
v = reduced.to_Matrix()[:82, 82]
assert (A * v - b).expand() == sy.zeros(A.rows, 1)
assert given * v == values

filters = [sy.Matrix(8, 8, lambda i, j: v[36 * s + entry(i, j)]) for s in range(2)]
for f in filters:
    for m in range(1, 9):
        assert f[:m, :m].det(method="domain-ge").expand() > 0
value = (1 + k / sy.sqrt(2)) / 2
assert value > Q(74620, 100000)
if __name__ == "__main__":
    print("Positive filters, completeness and orthogonality verified at", value)
