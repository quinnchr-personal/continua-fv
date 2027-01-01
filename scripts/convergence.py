#!/usr/bin/env python3
"""Measure the error of the burgers1d driver against the exact solution.

Runs the driver on a series of meshes, prints the error on each one and the
observed order of accuracy, and optionally plots the results:

    python3 scripts/convergence.py
    python3 scripts/convergence.py --plot
"""

import argparse
import math
import subprocess
from pathlib import Path

import numpy as np

DRIVER = Path(__file__).resolve().parent.parent / "build" / "apps" / "burgers1d"

# The initial condition is smooth until characteristics cross and a shock forms,
# at t = 1 / max(-u0'(x)) = 1 / pi. The exact solution below holds until then.
SHOCK_TIME = 1.0 / math.pi


def initial_condition(x):
    """Must match the initial condition in apps/burgers1d.cpp."""
    return 1.0 + 0.5 * np.sin(2.0 * np.pi * x)


def exact_solution(x, t):
    """Solve u = u0(x - u t): u is constant along lines that move at speed u.

    Before the shock, u - u0(x - u t) increases with u, so there is exactly one
    solution, and it lies between the smallest and largest initial values.
    Bisection halves that interval until it is down to rounding error.
    """
    low = np.full_like(x, 0.5)
    high = np.full_like(x, 1.5)
    for _ in range(60):
        middle = 0.5 * (low + high)
        too_high = middle > initial_condition(x - middle * t)
        high = np.where(too_high, middle, high)
        low = np.where(too_high, low, middle)
    return 0.5 * (low + high)


def run_driver(driver, n, t):
    """Run the driver with n cells to time t. Returns centroids and values."""
    command = [str(driver), "-n", str(n), "-ts_max_time", str(t)]
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    x, u = np.loadtxt(result.stdout.splitlines()).T
    return x, u


def main():
    parser = argparse.ArgumentParser(description="Convergence study for burgers1d")
    parser.add_argument("--time", type=float, default=0.15, help="final time (default 0.15)")
    parser.add_argument("--cells", type=int, nargs="+", default=[50, 100, 200, 400, 800])
    parser.add_argument("--plot", action="store_true", help="show the solutions and the errors")
    parser.add_argument("--driver", type=Path, default=DRIVER, help="burgers1d program to run")
    parser.add_argument("--min-order", type=float, help="fail if the final order is below this")
    args = parser.parse_args()

    if not 0.0 <= args.time < SHOCK_TIME:
        parser.error(f"--time must be from 0 to {SHOCK_TIME:.3f}, before the shock forms")
    if not args.driver.exists():
        parser.error(f"{args.driver} not found: build the project first")

    solutions = []
    errors = []
    print(f"t = {args.time}")
    print(f"{'cells':>6}  {'L1 error':>10}  {'max error':>10}  {'L1 order':>8}")
    for i, n in enumerate(args.cells):
        x, u = run_driver(args.driver, n, args.time)
        difference = np.abs(u - exact_solution(x, args.time))
        l1 = difference.mean()  # all cells have the same width and the domain length is 1
        order = ""
        if i > 0:
            order = f"{math.log(errors[-1] / l1) / math.log(n / args.cells[i - 1]):.2f}"
        print(f"{n:>6}  {l1:>10.3e}  {difference.max():>10.3e}  {order:>8}")
        solutions.append((n, x, u))
        errors.append(l1)

    if args.min_order is not None:
        order = math.log(errors[-2] / errors[-1]) / math.log(args.cells[-1] / args.cells[-2])
        if not order >= args.min_order:
            raise SystemExit(f"FAILED: order {order:.2f} is below {args.min_order}")

    if args.plot:
        import matplotlib.pyplot as plt

        figure, (left, right) = plt.subplots(1, 2, figsize=(11, 4.5))
        for n, x, u in solutions:
            left.plot(x, u, label=f"{n} cells")
        x = np.linspace(0.0, 1.0, 1000)
        left.plot(x, exact_solution(x, args.time), "k--", label="exact")
        left.set(xlabel="x", ylabel="u", title=f"Solution at t = {args.time}")
        left.legend()

        cells = np.array(args.cells, dtype=float)
        right.loglog(cells, errors, "o-", label="L1 error")
        right.loglog(cells, errors[0] * cells[0] / cells, "k--", label="first order")
        right.set(xlabel="cells", ylabel="error", title="Convergence")
        right.legend()
        figure.tight_layout()
        plt.show()


if __name__ == "__main__":
    main()
