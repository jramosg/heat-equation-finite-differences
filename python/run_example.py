"""Compare three finite-difference schemes for diffusion with relaxation."""

import argparse
import csv
from pathlib import Path

import numpy as np


LENGTH = 2.0
CELLS = 20
TIME_STEP = 0.01
DIFFUSION = 0.18
RELAXATION = 0.7
EQUILIBRIUM = 1.2
OUTPUT_STEPS = (40, 80)
METHODS = (0.0, 1.0, 0.5)
MODES = np.array([0.0, 1.0, 2.0])
COEFFICIENTS = np.array([[-0.40, -0.24], [0.25, 0.14], [0.12, -0.07]])
COLUMNS = (
    "time", "profile", "x", "forward_euler", "backward_euler",
    "crank_nicolson", "exact",
)


def neumann_operator(cells, h, diffusion, relaxation):
    """Build the spatial operator for u minus the equilibrium."""
    diagonal = -2.0 * np.ones(cells + 1)
    neighbors = np.ones(cells)
    laplacian = np.diag(diagonal) + np.diag(neighbors, 1) + np.diag(neighbors, -1)
    laplacian[0, 1] = laplacian[-1, -2] = 2.0
    return diffusion / h**2 * laplacian - relaxation * np.eye(cells + 1)


def snapshots(operator, initial, dt, steps, theta):
    """Advance both initial profiles and return values at the requested steps."""
    eye = np.eye(operator.shape[0])
    left = eye - theta * dt * operator
    right = eye + (1.0 - theta) * dt * operator
    values = initial.copy()
    saved = {}
    for n in range(1, max(steps) + 1):
        rhs = right @ values
        values = np.linalg.solve(left, rhs) if theta else rhs
        if n in steps:
            saved[n] = values.copy()
    return saved


def example_rows():
    h = LENGTH / CELLS
    x = np.linspace(0.0, LENGTH, CELLS + 1)
    frequencies = MODES * np.pi / LENGTH
    basis = np.cos(x[:, None] * frequencies)
    initial = basis @ COEFFICIENTS
    operator = neumann_operator(CELLS, h, DIFFUSION, RELAXATION)
    computed = [snapshots(operator, initial, TIME_STEP, OUTPUT_STEPS, theta)
                for theta in METHODS]

    for step in OUTPUT_STEPS:
        time = step * TIME_STEP
        decay = np.exp(-(RELAXATION + DIFFUSION * frequencies**2) * time)
        exact = basis @ (decay[:, None] * COEFFICIENTS)
        samples = [values[step] for values in computed] + [exact]
        for profile in range(COEFFICIENTS.shape[1]):
            for j, node in enumerate(x):
                yield (time, profile + 1, node,
                       *(EQUILIBRIUM + values[j, profile] for values in samples))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("results_python.csv"))
    path = parser.parse_args().output
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(COLUMNS)
        writer.writerows(example_rows())
    print(path.resolve())


if __name__ == "__main__":
    main()
