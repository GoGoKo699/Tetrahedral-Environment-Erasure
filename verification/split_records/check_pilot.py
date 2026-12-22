"""Exact pilot checks, principal-minor test and restricted optimum."""

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

import sympy as sym

s = sym.sqrt(3)
I = sym.I
q = sym.Rational
a, r = sym.symbols("a r", real=True)
Z = sym.Matrix([[1, 1, 1, 1], [1, 1, I, -I], [1, -I, 1, I], [1, I, -I, 1]])
C = sym.eye(4) + (Z - sym.eye(4)) / s
B = (1 - s / 2) * sym.eye(4) + s * sym.ones(4) / 2
R = 2 * C[:, 0] * C[0, :] - C
assert (Z.H * Z / 4 - C.multiply_elementwise(B)).expand() == sym.zeros(4)


def quotient(p, H):
    M = Z.H * sym.diag(*p) * Z
    return sym.Matrix(4, 4, lambda i, j: sym.expand_complex(M[i, j] / H[i, j]).expand())


def twirl(M):
    return sym.Matrix(
        4, 4, lambda i, j: sum(M[i ^ k, j ^ k] for k in range(4)) / 4
    ).expand()


b = (1 - a) / 3
p = [(227 - 96 * s) / 104] + [(32 * s - 93) / 104] * 3
probs = [a, b, b, b]
G = quotient(probs, C)
D = quotient(p, R)
assert twirl(G) == twirl(D) == B
pilot = {a: q(9, 40), r: q(3, 8)}
linear = (2 * s - 1) / 11 + (171 * s / 143 - q(2367, 1144)) * r


def pos(z):
    z = sym.expand(z)
    u, v = z.as_coeff_Add()
    if v == 0:
        return u > 0
    w = sym.expand(v / s)
    assert w.is_rational and u.is_rational
    if w > 0:
        return u >= 0 or 3 * w * w > u * u
    return u > 0 and u * u > 3 * w * w


def check_positive(z):
    assert pos(z), z


for e in [1, -1]:
    M = G + e * r * D
    A, L, H, W = M[0, 0], M[1, 1], M[0, 1], M[1, 2]
    re, im = W.as_real_imag()
    gap = (A * (L + 2 * re) - 3 * H**2).expand()
    F1 = L - re + s * im
    F2 = L - re - s * im
    bounds = [F1, F2, gap] + [x + e * r * y for x, y in zip(probs, p)]
    for f in bounds:
        check_positive(f.subs(pilot))
    for x, y in zip(probs, p):
        check_positive((x + e * r * y).subs(pilot) - q(6, 1000))
    for f in [F1, F2, gap / (A + L + 2 * re)]:
        check_positive(
            sym.radsimp(f.subs(pilot) / (4 * (1 + e * q(3, 8)))) - q(38, 100000)
        )
    if e == -1:
        assert F2.subs(a, linear).expand() == 0
        check_positive(F2.diff(a))
        for t in [0, 1]:
            check_positive(-gap.diff(a).subs({a: 0, r: t}))
        assert gap.diff(a, 2) == -8
        det = gap.subs(a, linear).expand()
        assert (
            det
            - (2842479 * s - 5027166) / 40898 * r * r
            - (4639 * s - 9420) / 1573 * r
            - (104 * s - 96) / 121
        ).expand() == 0
        check_positive(-det.coeff(r, 2))
        check_positive(det.coeff(r, 0))
        check_positive(-gap.subs({r: q(1, 2), a: q(9, 40)}) - q(379, 1000))
        check_positive(p[0] / 2 - q(9, 40) - q(66, 1000))
        bounds = bounds[:1] + bounds[3:]
    ends = [q(37788558, 10**8), q(37788559, 10**8)]
    for f in bounds:
        # Linear terms and concave quadratics attain minima at endpoints.
        f = f.subs(a, linear).expand()
        assert f.diff(r, 2) <= 0
        for x in ends:
            check_positive(f.subs(r, x))
for sign, x in zip([1, -1], ends):
    check_positive(sign * det.subs(r, x))
print(
    "Pilot positivity, normalization, phase weights and restricted endpoint verified."
)
x, y, z = sym.symbols("x y z", real=True)
t = [x, y, z, 1 - x - y - z]
M = quotient(t, C)
d = [M.minor_submatrix(i, i).det().expand() for i in range(4)]
for i in range(4):
    for j in range(i):
        assert (
            d[i]
            - d[j]
            - 12
            * (t[i] - t[j])
            * (1 + s * sum(u * u for u in t) - (1 + s) * (t[i] + t[j]))
        ).expand() == 0
assert (
    d[0].subs({x: 1 - 3 * y, z: y}).subs(y, (2 * s - 1) / (6 * s)) - (24 * s - 41) / 27
).expand() == 0
print("Principal minor identities verified.")

# Directly verify the Hadamard form used in the rank argument.
H = sym.Matrix([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]) / 2
v = sym.Matrix([x, y, z])
law = H * sym.Matrix([1, x, y, z]) / 2
M = H * quotient(law, C) * H
h = s / 2
beta = 1 - h
alpha = 1 + 3 * h
skew = sym.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
N = sym.Matrix([[0, z, y], [z, 0, x], [y, x, 0]])
expected = sym.diag(alpha, beta * sym.eye(3) - h * N + I * s * skew)
expected[0, 1:] = h * v.T
expected[1:, 0] = h * v
assert (M - expected).expand() == sym.zeros(4)
rho_max = s * beta / 2
check_positive(sym.radsimp(beta - h**2 * rho_max**2 / alpha - rho_max))
print("Hadamard block identity and strict rank obstruction verified.")
