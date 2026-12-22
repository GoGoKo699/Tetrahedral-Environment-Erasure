"""Independent reconstruction of every leaf using 70 decimal digits.
Requires mpmath and the exact SymPy certificate in locc.py.
"""

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

import mpmath as m
from locc import filters, value

m.mp.dps = 70


def check(x, y):
    d = m.norm(x - y)
    assert d < m.mpf("1e-54"), d
    return d


def root(x):
    return m.cholesky((x + x.H) / 2).H


def stack(a, b):
    return m.matrix(a.tolist() + b.tolist())


def join(a, b):
    return stack(a.T, b.T).T


def permutation(p):
    return m.matrix([[int(i == j) for j in p] for i in range(len(p))])


s = m.sqrt(3)
w = m.exp(2 * m.pi * 1j / 3)
T = m.matrix([[1, 1 / s, 1 / s, 1 / s], [0, 1, w, w * w]])
T[1, :] *= m.sqrt(2) / s
Z = s * (T.H * T) + (1 - s) * m.eye(4)
B = (1 - s / 2) * m.eye(4) + s / 2 * m.ones(4)
b = root(B)
V = (
    m.matrix(
        [
            [1, 1, 1, 1],
            [3 / s, -1 / s, -1 / s, -1 / s],
            [0, 2 / s, 2 * w / s, 2 * w * w / s],
            [0, 2 / s, 2 * w * w / s, 2 * w / s],
        ]
    ).T
    / 2
)
R = permutation([0, 2, 3, 1])
F = []
for i, (x, t) in enumerate(zip(filters, [1j, -m.mpf(9) / 20])):
    for turn in range(3):
        A = R**turn * V
        L = join(stack(A, m.zeros(4)), stack(m.zeros(4), A / m.sqrt(2)))
        X = m.matrix([[m.mpf(str(e.evalf(78))) for e in row] for row in x.tolist()])
        F.append((L * X * L.H / 3, t, turn))
M = sum(f for f, t, turn in F)
G, D = M[:4, :4], M[:4, 4:]
check(M, stack(join(G, D), join(D, G)))
r = m.mpf(34819) * m.sqrt(2) / 100000
check((1 + r) / 2, m.mpf(str(value.evalf(78))))
weights = m.zeros(4, 1)
total = [m.zeros(4), m.zeros(4)]
leaves = 0
errs = []
for k in range(4):
    P = permutation([j ^ k for j in range(4)])
    U = m.eye(2)
    if k:
        Q = m.diag([1, w ** (k - 1)])
        U = Q * m.matrix([[1, m.sqrt(2)], [m.sqrt(2), -1]]) * Q.H / s
    t0 = U.H * T * P
    A = []
    for l, sign in enumerate([1, -1]):
        gram = P * (G + sign * D) * P.T / (4 * (1 + sign * r))
        op = root(gram) * b**-1
        total[l] += op.H * op
        A.append(m.sqrt((1 + sign * r) / 2) * op * b * P)
    for flag in [1, -1]:
        # A controls Z and reads X. B removes the sign on Schmidt bit one.
        blocks = []
        for bit in [0, 1]:
            v = stack(A[0], flag * (-1) ** bit * A[1]) / m.sqrt(2)
            v[4:, :] *= flag
            blocks.append(v)
        incoming = join(*blocks)
        check(incoming.H * incoming, M / 8)
        completeness = m.zeros(8)
        for f, t, turn in F:
            K = root(f / 8) * incoming**-1
            completeness += K.H * K
            basis = m.matrix([[1, t], [-m.conj(t), 1]]) / m.sqrt(1 + abs(t) ** 2)
            basis[:, 1] *= w ** (-turn)
            check(basis.H * basis, m.eye(2))
            for row in basis.tolist():
                out = (
                    K
                    * sum(
                        x * m.diag([row[i] * z for z in t0[i, :]])
                        for i, x in enumerate(blocks)
                    )
                    * P.T
                )
                signals = out * (Z - 2 * m.eye(4))
                norms = [m.norm(signals[:, j]) for j in range(4)]
                assert min(norms) > 0
                read = m.diag([1 / z for z in norms]) * signals.H
                errs.append(check(read * read.H, m.eye(4)))
                amps = read * out
                for j in range(4):
                    recovered = m.diag([m.conj(Z[j, h]) * amps[j, h] for h in range(4)])
                    errs.append(check(recovered, norms[j] * m.eye(4) / 2))
                    weights[j] += norms[j] ** 2 / 4
                    leaves += 1
        check(completeness, m.eye(8))
for y in total:
    check(y, m.eye(4))
check(weights, m.ones(4, 1) / 4)
assert leaves == 384
print(leaves, "leaves, each corrected operator scalar, four equiprobable rows.")
print("Maximum residual", m.nstr(max(errs), 5))
