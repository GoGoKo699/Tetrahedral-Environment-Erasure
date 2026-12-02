"""Check complex bath effects and reference-preserving receiver filters."""
import numpy as np

SIGNS = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
R = SIGNS / np.sqrt(3)
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
QUBIT_ID = np.eye(2)
SYSTEM_ID = np.eye(4)
TOL = 4e-13


def ket(a):
    projector = (QUBIT_ID + np.einsum("j,jkl->kl", a, PAULI)) / 2
    eig, v = np.linalg.eigh(projector)
    np.testing.assert_allclose(eig, [0, 1], atol=TOL, rtol=0)
    return v[:, 1]


def verify_complete_measurement(name, measurement, expected_yield):
    markers = np.array([np.kron(ket(r), ket(r).conj()) for r in R])
    povm_sum = np.zeros((4, 4), dtype=complex)
    corrected_choi = np.zeros((16, 16), dtype=complex)
    yield_total = 0.0
    for alpha, a, b in measurement:
        assert alpha > 0
        bath_vector = np.kron(ket(a), ket(b).conj())
        povm_sum += 4 * alpha * np.outer(bath_vector, bath_vector.conj())
        diagonal = np.sqrt(4 * alpha) * (markers @ bath_vector.conj())
        square = np.abs(diagonal) ** 2
        score = min(square)
        yield_total += score
        if score > TOL:
            accept = np.sqrt(score) / diagonal
            reject = np.sqrt(np.maximum(0.0, 1 - np.abs(accept) ** 2))
            np.testing.assert_allclose(np.abs(accept) ** 2 + reject ** 2, np.ones(4), atol=TOL, rtol=0)
            np.testing.assert_allclose(accept * diagonal, np.sqrt(score) * np.ones(4), atol=TOL, rtol=0)
            choi_ket = np.diag(accept * diagonal).ravel()
            corrected_choi += np.outer(choi_ket, choi_ket.conj())
        else:
            assert score == 0 or np.isclose(score, 0, atol=TOL)
    np.testing.assert_allclose(povm_sum, SYSTEM_ID, atol=TOL, rtol=0)
    np.testing.assert_allclose(yield_total, expected_yield, atol=TOL, rtol=0)
    identity_choi = np.outer(SYSTEM_ID.ravel(), SYSTEM_ID.ravel())
    np.testing.assert_allclose(corrected_choi, expected_yield * identity_choi, atol=TOL, rtol=0)
    print(f"{name}: complete measurement and exact accepted Choi map, yield {yield_total:.15f}")


def main():
    e = np.eye(3)[0]
    pauli = [(1 / 4, s * e, t * e) for s in (-1, 1) for t in (-1, 1)]
    verify_complete_measurement("Pauli", pauli, 1 - 1 / np.sqrt(3))

    antipodal = [(a, -a) for axis in np.eye(3) for a in (axis, -axis)]
    sep_witness = [(1 / 12, a, b) for a, b in antipodal]
    sep_witness.extend((1 / 8, r, r) for r in R)
    verify_complete_measurement("Separable benchmark", sep_witness, 5 / 9)

    q = 2 - np.sqrt(3)
    u = np.sqrt(2 * np.sqrt(3) - 3)
    t_flat = 13 - 8 * np.sqrt(3)
    weight_flat = 1 / (1 - t_flat)
    sep_optimum = []
    for axis in range(3):
        a = np.full(3, u)
        b = np.full(3, -u)
        a[axis] = b[axis] = q
        sep_optimum.extend((weight_flat / 12, a * signs, b * signs) for signs in SIGNS)
    sep_optimum.extend(((1 - weight_flat) / 4, r, r) for r in R)
    verify_complete_measurement("Optimal separable", sep_optimum, 1 / 3 + 4 * np.sqrt(3) / 27)

    k = (-30 - np.sqrt(33)) / 51
    one_way = []
    for a in R:
        one_way.append((-k / (4 * (1 - k)), a, a))
        for other in R:
            if not np.array_equal(other, a):
                transverse = other + a / 3
                b = k * a + np.sqrt(1 - k * k) * transverse / np.linalg.norm(transverse)
                one_way.append((1 / (12 * (1 - k)), a, b))
    verify_complete_measurement("Optimal one-way", one_way, (25 - np.sqrt(33)) / 36)


if __name__ == "__main__":
    main()
