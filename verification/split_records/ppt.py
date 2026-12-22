"""Exact check of the PPT upper bound 666648/800010. Requires SymPy."""

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

from sympy import Matrix, Rational, diag, eye, kronecker_product, ones, sqrt, zeros

# Tetrahedron t_0=(1,0), t_1,t_2,t_3=(1,sqrt(2) omega^j)/sqrt(3),
# j=0,1,2, with omega=exp(2 pi i/3). Take b_j equal to columns
# of the positive Gram square root. Use the following ON basis for B:
# (1,1,1,1)/2, (3,-1,-1,-1)/sqrt(12), (0,1,omega,omega^2)/sqrt(3)
# and the conjugate of the third vector. The A index is outermost.
K = ((0, 1, 6), (4, 5, 3), (2, 7))
L = ((0, 1, 7), (4, 5, 2), (3, 6))


def assemble(parts, blocks):
    result = zeros(8)
    for indices, block in zip(parts, blocks):
        for i, row in enumerate(indices):
            for j, col in enumerate(indices):
                result[row, col] = block[i, j]
    return result


def partial_transpose(m):
    return Matrix(8, 8, lambda i, j: m[4 * (j // 4) + i % 4, 4 * (i // 4) + j % 4])


def positive(m, parts):
    blocks = [m.extract(idx, idx) for idx in parts]
    assert m == m.T and assemble(parts, blocks) == m
    for b in blocks:
        for k in range(1, b.rows + 1):
            assert b[:k, :k].det().expand() > 0


f = sqrt(2)
a, b, u, d, h = 240663, -4941, 17219, -12261, 1407
H = assemble(
    K,
    [
        Matrix([[a, b, f * b], [b, u - 2 * d, f * d], [f * b, f * d, u - d]]),
        Matrix([[a, -b, f * b], [-b, u + 2 * h, f * h], [f * b, f * h, u + h]]),
        Matrix([[u + 2 * h - d, -f * (d + h)], [-f * (d + h), u + h - 2 * d]]),
    ],
)
R = assemble(
    L,
    [
        Matrix([[2844, 3465, -1711], [3465, 4224, -2085], [-1711, -2085, 1031]]),
        Matrix([[235362, 1458, -81689], [1458, 10, -506], [-81689, -506, 28354]]),
        Matrix([[10160, 2470], [2470, 602]]),
    ],
)
J = H - partial_transpose(R)
positive(R, L)
positive(J, K)

# The K blocks are eigenspaces of the cyclic rotation fixing t_0.
# Up to normalization the next generator implements (01)(23).
U = kronecker_product(Matrix([[1, f], [f, -1]]), diag(3, 2 * ones(3) - 3 * eye(3)))
assert (H * U - U * H).expand() == zeros(8)

# The north-pole signal is supported on K[0].
v = Matrix([sqrt(sqrt(3) - Rational(5, 4)), -Rational(1, 2), sqrt(2 - sqrt(3))])
j0 = J.extract(K[0], K[0])
# Rational bounds, all obtained by squaring positive numbers.
p, q, r = [Rational(x, 10**8) for x in (69429878, 51763809, 141421357)]
assert (p**2 + Rational(5, 4)) ** 2 < 3 < (2 - q * q) ** 2 and 2 > q * q
assert r * r > 2
# After conjugating by diag(1,-1,1), every j0 entry is positive
# and affine in sqrt(2). Bound at the less favorable endpoint.
sign = diag(1, -1, 1)
m = sign * j0 * sign
s = Rational(141421356, 10**8)
assert s * s < 2
lower = m.applyfunc(lambda x: min(x.subs(f, s), x.subs(f, r)))
assert all(x > 0 for x in lower)
assert all(x >= 0 for x in m - lower)
y = Matrix([p, Rational(1, 2), q])
assert (y.T * lower * y)[0] > Rational(400005, 2)
assert H.trace() == 666648
assert H.trace() / (2 * 400005) < Rational(8333, 10000) < Rational(5, 6)
print("PPT witness verified. Lambda <= 666648/800010 < 8333/10000.")
