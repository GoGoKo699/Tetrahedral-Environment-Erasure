"""Numerical lower-bound search for the two-message value, using NumPy and SciPy.

This routine fits Alice's continuous support with a finite collection. Its
values are attainable lower bounds, subject to numerical solver tolerances.
Continuous upper certification is a separate calculation.
"""

import argparse
import numpy as np
from scipy.optimize import differential_evolution, linprog

MARKERS = np.array(((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))) / np.sqrt(3)


def alice_directions(count):
    z = (np.arange(count) + 0.5) / count * 2 - 1
    angle = np.arange(count) * np.pi * (3 - np.sqrt(5))
    xy_radius = np.sqrt(1 - z * z)
    sphere = np.column_stack((xy_radius * np.cos(angle), xy_radius * np.sin(angle), z))

    q = 2 - np.sqrt(3)
    u = np.sqrt(2 * np.sqrt(3) - 3)
    signs = np.sqrt(3) * MARKERS
    flat = [np.roll((q, u, u), i) * sign for i in range(3) for sign in signs]
    return np.vstack((sphere, MARKERS, np.eye(3), -np.eye(3), flat))


def roof_coefficients(directions):
    x = np.maximum(1 + directions @ MARKERS.T, 1e-20)
    inverse_sum = np.sum(1 / x, axis=-1, keepdims=True)
    p = 1 / (inverse_sum * x)
    delta = np.maximum(1 / 3 - np.sum(p * p, axis=-1, keepdims=True), 0)
    s = np.sqrt((p - 1 / 3) ** 2 + (2 / 3) * delta)
    denominator = inverse_sum * np.sum(p * s, axis=-1, keepdims=True)
    coefficients = (p + s) / denominator
    intercept = np.sum(coefficients, axis=-1) - 4 / (3 * denominator[:, 0])
    return x, intercept, coefficients @ MARKERS


def search(count, seed):
    directions = alice_directions(count)
    first_likelihoods, intercept, slope = roof_coefficients(directions)
    completeness = np.vstack((np.ones(len(directions)), directions.T))

    def optimize_alice(x):
        pointwise = np.min(first_likelihoods * (1 + x @ MARKERS.T), axis=-1)
        leaf_values = np.minimum(pointwise, intercept + slope @ x)
        return linprog(
            -leaf_values,
            A_eq=completeness,
            b_eq=(1, 0, 0, 0),
            bounds=(0, None),
            method="highs",
        )

    def objective(x):
        if x @ x > 1:
            return 1
        return optimize_alice(x).fun

    # The even sign flips preserve the problem and can make coordinates 1 and 2
    # nonnegative while keeping both choices of sign for coordinate 3.
    result = differential_evolution(
        objective, ((0, 1), (0, 1), (-1, 1)), seed=seed, popsize=15, tol=1e-5,
    )
    solution = optimize_alice(result.x)
    support = solution.x > 1e-8
    print(f"Two-message numerical lower bound {-solution.fun:.12f}")
    print("First Bloch direction", result.x)
    print("Alice support", directions[support])
    print("Alice trace-normalized weights", solution.x[support])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directions", type=int, default=4500)
    parser.add_argument("--seed", type=int, default=3)
    args = parser.parse_args()
    search(args.directions, args.seed)
