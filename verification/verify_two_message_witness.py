"""Reproduce the explicit two-message protocol on the tetrahedral marker channel."""

from math import isclose, sqrt
from itertools import product


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(k, a):
    return tuple(k * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def mean(ensemble):
    return tuple(sum(weight * vector[k] for weight, vector in ensemble) for k in range(3))


def cycle(a, power):
    return tuple(a[(k - power) % 3] for k in range(3))


def check_ensemble(ensemble, target):
    assert all(weight >= 0 for weight, _ in ensemble)
    assert isclose(sum(weight for weight, _ in ensemble), 1, abs_tol=1e-13)
    assert all(isclose(x, y, abs_tol=1e-13) for x, y in zip(mean(ensemble), target))


def check_pure(ensemble):
    assert all(isclose(dot(a, a), 1, abs_tol=1e-13) for _, a in ensemble)


def score(a, b, markers):
    return min((1 + dot(a, r)) * (1 + dot(b, r)) for r in markers)


def main():
    signs = tuple(
        sign for sign in product((1, -1), repeat=3) if sign[0] * sign[1] * sign[2] == 1
    )
    markers = tuple(scale(1 / sqrt(3), sign) for sign in signs)
    r = markers[0]
    q = 2 - sqrt(3)
    u = sqrt(2 * sqrt(3) - 3)
    a = (q, -u, -u)
    b_plus = (q, u, u)
    x1, x3 = 1 + dot(a, r), 1 + dot(a, markers[2])
    normal = (x1 + x3, sqrt(2) * x1)
    offset = sqrt(3) * (x3 - x1)
    z_minus = add(scale(2 * offset / dot(normal, normal), normal), (-q, -sqrt(2) * u))
    b_minus = (z_minus[0], z_minus[1] / sqrt(2), z_minus[1] / sqrt(2))
    lam = (b_minus[0] - b_minus[1]) / (b_minus[0] - b_minus[1] + u - q)

    bob_split = ((lam, b_plus), (1 - lam, b_minus))
    x = mean(bob_split)
    rho = dot(x, r)
    assert 0 < rho < 1
    check_ensemble(bob_split, scale(rho, r))
    check_pure(bob_split)

    weight = (2 * u - q) / (sqrt(3) + 2 * u - q)
    alice = [(weight, r)] + [((1 - weight) / 3, cycle(a, j)) for j in range(3)]
    check_ensemble(alice, (0, 0, 0))
    check_pure(alice)

    kappa = (-30 - sqrt(33)) / 51
    residual = (1 - rho) / (1 - kappa)
    bob_at_marker = [(1 - residual, r)]
    for marker in markers[1:]:
        tangent = add(marker, scale(1 / 3, r))
        tangent = scale(1 / sqrt(dot(tangent, tangent)), tangent)
        direction = add(scale(kappa, r), scale(sqrt(1 - kappa**2), tangent))
        bob_at_marker.append((residual / 3, direction))
    check_ensemble(bob_at_marker, x)
    check_pure(bob_at_marker)
    for _, direction in bob_at_marker[1:]:
        assert isclose(score(r, direction, markers), 2 * (1 + kappa), abs_tol=1e-13)
    assert isclose(score(a, b_plus, markers), (2 - 2 / sqrt(3)) ** 2, abs_tol=1e-13)
    assert isclose(score(a, b_minus, markers), x3 * (1 - b_minus[0] / sqrt(3)), abs_tol=1e-13)

    # The even sign flips preserve markers and send the first direction to each orbit point.
    def rotate(sign, vector):
        return tuple(s * v for s, v in zip(sign, vector))

    first = [(1 / 4, rotate(sign, x)) for sign in signs]
    check_ensemble(first, (0, 0, 0))
    total = 0
    for sign, (gamma, first_direction) in zip(signs, first):
        rotated_alice = [(weight, rotate(sign, ai)) for weight, ai in alice]
        check_ensemble(rotated_alice, (0, 0, 0))
        for i, (alice_weight, ai) in enumerate(rotated_alice):
            branches = bob_at_marker if i == 0 else [(v, cycle(b, i - 1)) for v, b in bob_split]
            branches = [(v, rotate(sign, b)) for v, b in branches]
            check_ensemble(branches, first_direction)
            for bob_weight, bi in branches:
                total += gamma * alice_weight * bob_weight * score(ai, bi, markers)

    assert isclose(total, 0.572574609712405, abs_tol=1e-13)
    print(f"Two-message success {total:.15f}")


if __name__ == "__main__":
    main()
