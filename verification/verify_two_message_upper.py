"""Cover all first-effect Bloch means and all middle measurement directions."""
from argparse import ArgumentParser
from ctypes import CDLL, POINTER, byref, c_double, c_int, c_uint64
from math import cos, nextafter, pi, sin, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.optimize import linprog


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bound", type=float, nargs="?", default=0.574)
    parser.add_argument("--max-depth", type=int, default=11)
    args = parser.parse_args()
    if not 0 < args.bound <= 1 or not 1 <= args.max_depth <= 20:
        parser.error("bound must belong to (0,1] and max depth to [1,20]")
    with TemporaryDirectory() as directory:
        certify_cover(args, Path(directory))


def certify_cover(args, build_dir):
    certified_target = nextafter(args.bound, 0.0)

    source = Path(__file__).with_name("two_message_cover.cpp")
    module = build_dir / "two_message_cover.so"
    subprocess.run(
        ["g++", "-std=c++17", "-O3", "-fPIC", "-shared", "-fno-fast-math",
         "-ffp-contract=off", str(source), "-o", str(module)],
        check=True,
    )
    library = CDLL(str(module))
    vector = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    library.approximate_cuts.argtypes = [vector, vector]
    library.approximate_cuts.restype = None
    library.two_message_box.argtypes = [
        vector, vector, vector, c_double, c_int, POINTER(c_uint64),
    ]
    library.two_message_box.restype = c_int
    library.rejected_direction.argtypes = [vector]

    a = sample_directions()
    cuts = np.empty((len(a), 5, 4))
    for direction, plane_set in zip(a, cuts):
        library.approximate_cuts(direction, plane_set)
    dual_matrix = np.column_stack((-a, -np.ones(len(a))))
    visited = c_uint64()
    checked_boxes = 0
    checked_a_cells = 0
    deepest_pass = 0

    def certify(center, half, dual, depth):
        nonlocal checked_a_cells
        max_a_depth = min(24, depth + 4)
        passed = library.two_message_box(
            center, half, dual, certified_target, max_a_depth, byref(visited),
        )
        checked_a_cells += visited.value
        return passed

    stack = [(np.array([0.5, 0.5, 0.0]), np.array([0.5, 0.5, 1.0]), np.zeros(3), 0)]
    offsets = np.array(
        [(i,j,k) for i in (-1,1) for j in (-1,1) for k in (-1,1)]
    )
    while stack:
        center, half, dual, depth = stack.pop()
        nearest = np.maximum(np.abs(center) - half, 0)
        if nearest @ nearest > 1 or nearest[2] > center[1] + half[1]:
            continue
        if center[1] - half[1] > center[0] + half[0]:
            continue
        checked_boxes += 1
        if checked_boxes % 400 == 0:
            print(f"{checked_boxes=} {checked_a_cells=} {deepest_pass=} {len(stack)=}", flush=True)
        if certify(center, half, dual, depth):
            deepest_pass = max(deepest_pass, depth)
            continue
        feasible_center = center / max(1, np.linalg.norm(center))
        constraints = dual_matrix
        scores = np.min(cuts[:,:,0] + cuts[:,:,1:] @ feasible_center, axis=1)
        passed = False
        for _ in range(18 if depth >= 5 else 1):
            candidate = linprog(
                (0, 0, 0, 1), A_ub=constraints, b_ub=-scores,
                bounds=(None, None), method="highs-ds",
            )
            if not candidate.success:
                break
            dual = candidate.x[:3].copy()
            if certify(center, half, dual, depth):
                deepest_pass = max(deepest_pass, depth)
                passed = True
                break
            rejected = np.empty(5)
            library.rejected_direction(rejected)
            direction = rejected[:3].copy()
            planes = np.empty((5, 4))
            library.approximate_cuts(direction, planes)
            score = np.min(planes[:,0] + planes[:,1:] @ feasible_center)
            if score - direction @ dual <= candidate.fun + 1e-6:
                break
            constraints = np.vstack((constraints, np.r_[-direction, -1]))
            scores = np.append(scores, score)
        if passed:
            continue
        if depth == args.max_depth:
            rejected = np.empty(5)
            library.rejected_direction(rejected)
            raise RuntimeError(f"Unresolved box at {center} with half-widths {half}, sampled dual {candidate.x}, rejected {rejected}")
        next_half = half / 2
        for displacement in offsets:
            stack.append((center + next_half * displacement, next_half, dual, depth + 1))

    print(f"Certified P_two <= {args.bound} using {checked_boxes} root boxes, "
          f"{checked_a_cells} directional cells, root depth {deepest_pass}")


def sample_directions():
    count = 450
    golden = pi * (3 - sqrt(5))
    out = []
    for k in range(count):
        z = 1 - (2 * k + 1) / count
        radius = sqrt(1 - z * z)
        out.append([radius * cos(k * golden), radius * sin(k * golden), z])
    q = 2 - sqrt(3)
    u = sqrt(2 * sqrt(3) - 3)
    for signs in ([1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]):
        direction = np.array(signs) / sqrt(3)
        out.extend((direction, -direction))
        for axis in range(3):
            a = u * np.array(signs, dtype=float)
            a[axis] = q * signs[axis]
            out.append(a)
        for axis in range(3):
            a = -u * np.array(signs, dtype=float)
            a[axis] = q * signs[axis]
            out.append(a)
    return np.array(out)


if __name__ == "__main__":
    main()
