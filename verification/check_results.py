#!/usr/bin/env python3
"""Reproduce the finite measurements used in the analytical account."""

from decimal import Decimal as D, getcontext
from itertools import product
from math import sqrt


getcontext().prec = 60
TOLERANCE = D("1e-52")
SIGNS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
SQRT3 = D(3).sqrt()
TETRAHEDRON = tuple(tuple(D(sign) / SQRT3 for sign in row) for row in SIGNS)


def check_close(actual, expected):
    if abs(actual - expected) > TOLERANCE:
        raise AssertionError(f"Expected {expected}, obtained {actual}")


def dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


def tetra_distribution(direction):
    return tuple((1 + dot(direction, vertex)) / 4 for vertex in TETRAHEDRON)


def tetra_twirl(left, right):
    for shift, signs in product(range(3), SIGNS):
        yield (
            tuple(signs[i] * left[(i + shift) % 3] for i in range(3)),
            tuple(signs[i] * right[(i + shift) % 3] for i in range(3)),
        )


def check_bell_readout():
    marker_vectors = []
    bell_vectors = (
        (1, 0, 0, 1),
        (0, 1, 1, 0),
        (0, -1j, 1j, 0),
        (1, 0, 0, -1),
    )
    for signs, vertex in zip(SIGNS, TETRAHEDRON, strict=True):
        x, y, z = map(float, vertex)
        first = sqrt((1 + z) / 2)
        ket = (first, complex(x, y) / (2 * first))
        marker = tuple(a * b.conjugate() for a, b in product(ket, repeat=2))
        marker_vectors.append(marker)
        # Each corrected diagonal entry is the same, so this check also covers
        # a reference system of arbitrary dimension.
        for bell, phase, probability in zip(
            bell_vectors, (1, *signs), (1 / 2, 1 / 6, 1 / 6, 1 / 6), strict=True
        ):
            amplitude = dot(tuple(complex(v).conjugate() for v in bell), marker) / sqrt(2)
            if abs(phase * amplitude - sqrt(probability)) > 1e-14:
                raise AssertionError("Bell branch did not yield the prescribed scalar identity")

    for i, j in product(range(4), repeat=2):
        gram = dot(tuple(a.conjugate() for a in marker_vectors[i]), marker_vectors[j])
        if abs(gram - (1 if i == j else 1 / 3)) > 1e-14:
            raise AssertionError("Marker Gram matrix failed")
    print("Bell readout: Gram matrix and four corrected identity branches verified")


def check_deterministic():
    # Bob's conditional measurement when Alice's outcome is the first vertex.
    p = (D(1) / 2, D(1) / 6, D(1) / 6, D(1) / 6)
    q = tuple(D(value) / 342 for value in (75, 169, 49, 49))
    q_orbit = (q, (q[0], q[3], q[1], q[2]), (q[0], q[2], q[3], q[1]))
    law = ((D(7) / 64, p), *((D(19) / 64, state) for state in q_orbit))
    check_close(sum(weight for weight, _ in law), D(1))
    for _, state in law:
        check_close(sum(state), D(1))
        check_close(dot(state, state), D(1) / 3)
    for index in range(4):
        check_close(sum(weight * state[index] for weight, state in law), D(1) / 4)

    def fidelity(state):
        return sum((a * b).sqrt() for a, b in zip(p, state, strict=True)) ** 2

    for state in q_orbit:
        check_close(fidelity(state), D(49) / 57)
    achieved = sum(weight * fidelity(state) for weight, state in law)
    check_close(achieved, D(7) / 8)
    # Evaluate the analytic upper bound at the trace-weighted mean dot product.
    upper = 1 - 1 / (6 * (1 + 1 / D(6).sqrt()))
    if not D("0.88164965") < upper < D("0.88164967"):
        raise AssertionError("Unexpected deterministic upper bound")
    print(f"Deterministic: one-way fidelity {achieved:.6f}, SEP upper bound {upper:.9f}")


def flat_pair():
    x = 2 - SQRT3
    y = (2 * SQRT3 - 3).sqrt()
    a, b = (x, y, y), (x, -y, -y)
    check_close(dot(a, a), D(1))
    check_close(dot(b, b), D(1))
    return a, b


def branch_probabilities(a, b):
    return tuple(4 * p * q for p, q in zip(tetra_distribution(a), tetra_distribution(b), strict=True))


def check_heralded():
    a, b = flat_pair()
    t = dot(a, b)
    check_close(t, 13 - 8 * SQRT3)
    success_trace = 4 / (1 - t)
    failure_trace = 4 - success_trace
    success_pairs = list(tetra_twirl(a, b))
    failure_pairs = list(tetra_twirl(a, a))
    effects = [
        (trace / len(pairs), left, right)
        for trace, pairs in ((success_trace, success_pairs), (failure_trace, failure_pairs))
        for left, right in pairs
    ]
    check_close(sum(weight for weight, _, _ in effects), D(4))
    for i in range(3):
        check_close(sum(weight * left[i] for weight, left, _ in effects), D(0))
        check_close(sum(weight * right[i] for weight, _, right in effects), D(0))
        for j in range(3):
            check_close(sum(weight * left[i] * right[j] for weight, left, right in effects), D(0))

    probability = (1 + t / 3) / 4
    for left, right in success_pairs:
        for entry in branch_probabilities(left, right):
            check_close(entry, probability)
    sep = success_trace * probability
    one_way = 2 * probability
    check_close(sep, 2 / (3 * SQRT3))
    check_close(one_way, (8 - 4 * SQRT3) / 3)
    for index in range(3):
        check_close(sum(left[index] for left, _ in success_pairs), D(0))
    print(f"Exact heralding: one-way {one_way:.9f}, SEP {sep:.9f}")
    return success_pairs, t, probability, one_way, sep


def bloch_ket(direction):
    x, y, z = map(float, direction)
    first = sqrt((1 + z) / 2)
    return first, complex(x, y) / (2 * first)


def overlap(left, right):
    return dot(tuple(value.conjugate() for value in left), right)


def check_interactive(one_way, sep):
    q, u, _ = flat_pair()[0]
    check_close(sum(D(1) / 2 for _ in SIGNS), D(2))
    for j in range(3):
        check_close(sum(q * signs[j] / 2 for signs in SIGNS), D(0))

    trace = D(0)
    success = D(0)
    marker_kets = tuple(bloch_ket(vertex) for vertex in TETRAHEDRON)
    for signs in SIGNS:
        conditional = []
        for axis, parity in product(range(3), (-1, 1)):
            a = tuple(D(sign) * (q if j == axis else parity * u) for j, sign in enumerate(signs))
            b = tuple(D(sign) * (q if j == axis else -parity * u) for j, sign in enumerate(signs))
            weight = (2 * u - parity * q) / (6 * u)
            fraction = (1 - parity * q / u) / 2
            if not weight > 0 or not 0 < fraction < 1:
                raise AssertionError("Invalid conditional effect")
            conditional.append((weight, a))
            check_close(dot(a, a), D(1))
            check_close(dot(b, b), D(1))
            for j in range(3):
                check_close((1 - fraction) * a[j] + fraction * b[j], q * signs[j])

            leaf_trace = weight * fraction / 2
            trace += leaf_trace
            probabilities = branch_probabilities(a, b)
            for probability in probabilities:
                check_close(probability, probabilities[0])
            success += leaf_trace * probabilities[0]

            ket_a, ket_b = bloch_ket(a), bloch_ket(b)
            magnitude = sqrt(float(leaf_trace * probabilities[0]))
            for marker in marker_kets:
                complex_amplitude = sqrt(float(leaf_trace)) * overlap(ket_a, marker)
                complex_amplitude *= overlap(ket_b, marker).conjugate()
                corrected = complex_amplitude * complex_amplitude.conjugate() / abs(complex_amplitude)
                if abs(corrected - magnitude) > 1e-14:
                    raise AssertionError("The corrected branch is not a scalar identity")

        check_close(sum(weight for weight, _ in conditional), D(2))
        for j in range(3):
            check_close(sum(weight * a[j] for weight, a in conditional), D(0))

    check_close(trace, 4 / (1 - dot(*flat_pair())))
    check_close(success, sep)
    if not one_way < success:
        raise AssertionError("Two-message optimum must exceed the one-way optimum")
    print(f"Interactive exact heralding: two-message optimum {success:.9f}")


def main():
    check_bell_readout()
    check_deterministic()
    *_, one_way, sep = check_heralded()
    check_interactive(one_way, sep)


if __name__ == "__main__":
    main()
