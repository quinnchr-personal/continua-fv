#!/usr/bin/env python3
"""Measure the error of the burgers1d driver against the exact solution.

Runs the driver on a series of meshes, prints the error on each one and the
observed order of accuracy, and optionally plots the results:

    python3 scripts/convergence.py
    python3 scripts/convergence.py --plot
    python3 scripts/convergence.py --nu 0.05
    python3 scripts/convergence.py --nu 0.05 --options "-ts_type cn -pc_type lu" --dt-per-dx 1
"""

import argparse
import math
import shlex
import subprocess
from pathlib import Path

import numpy as np

DRIVER = Path(__file__).resolve().parent.parent / "build" / "apps" / "burgers1d"

# The initial condition is smooth until characteristics cross and a shock forms,
# at t = 1 / max(-u0'(x)) = 1 / pi. exact_inviscid holds until then. With
# viscosity the solution stays smooth, so exact_viscous holds at any time.
SHOCK_TIME = 1.0 / math.pi

# exact_viscous loses accuracy to rounding when nu is too small: see there.
SMALLEST_NU = 0.005


def initial_condition(x):
    """Must match the initial condition in apps/burgers1d.cpp."""
    return 1.0 + 0.5 * np.sin(2.0 * np.pi * x)


def exact_inviscid(x, t):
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


def exact_viscous(x, t, nu):
    """Solve Burgers' equation with viscosity nu by the Cole-Hopf transformation.

    In a frame moving at the mean speed 1, u = 1 + v(x - t, t), where v starts as
    0.5 sin(2 pi x). Substituting v = -2 nu phi_x / phi turns Burgers' equation
    into the heat equation phi_t = nu phi_xx, with the initial condition
    phi = exp(cos(2 pi x) / (8 pi nu)). Each term of its cosine series decays at
    its own rate, exp(-nu (2 pi k)^2 t).

    The initial phi varies by a factor of exp(1 / (4 pi nu)), which grows quickly
    as nu gets smaller, until rounding errors swamp the small values.
    """
    # Cosine coefficients of the initial phi, from samples over one period. The
    # -1 scales phi to at most 1; a constant factor cancels in phi_x / phi.
    samples = 256
    y = np.arange(samples) / samples
    phi = np.exp((np.cos(2.0 * np.pi * y) - 1.0) / (8.0 * np.pi * nu))
    a = np.fft.rfft(phi).real / samples
    a[1:-1] *= 2.0

    wavenumber = 2.0 * np.pi * np.arange(a.size)
    a *= np.exp(-nu * wavenumber**2 * t)
    angle = np.outer(x - t, wavenumber)
    phi = np.cos(angle) @ a
    phi_x = -np.sin(angle) @ (wavenumber * a)
    return 1.0 - 2.0 * nu * phi_x / phi


def exact_solution(x, t, nu):
    return exact_viscous(x, t, nu) if nu > 0.0 else exact_inviscid(x, t)


def run_driver(driver, n, t, nu, options):
    """Run the driver with n cells to time t. Returns centroids and values.

    options is a list of further command line arguments for the driver.
    """
    command = [str(driver), "-n", str(n), "-nu", str(nu), "-ts_max_time", str(t)]
    command += options
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    x, u = np.loadtxt(result.stdout.splitlines()).T
    return x, u


def main():
    parser = argparse.ArgumentParser(description="Convergence study for burgers1d")
    parser.add_argument("--time", type=float, default=0.15, help="final time (default 0.15)")
    parser.add_argument("--nu", type=float, default=0.0, help="viscosity (default 0)")
    parser.add_argument("--cells", type=int, nargs="+", default=[50, 100, 200, 400, 800])
    parser.add_argument("--plot", action="store_true", help="show the solutions and the errors")
    parser.add_argument("--driver", type=Path, default=DRIVER, help="burgers1d program to run")
    parser.add_argument("--options", default="", help="more driver options, as one quoted string")
    parser.add_argument(
        "--dt-per-dx",
        type=float,
        help="time step divided by cell width (default: the driver chooses the time step)",
    )
    parser.add_argument("--min-order", type=float, help="fail if the final order is below this")
    args = parser.parse_args()

    if args.nu != 0.0 and not args.nu >= SMALLEST_NU:
        parser.error(f"--nu must be 0 or at least {SMALLEST_NU}")
    if not args.time >= 0.0:
        parser.error("--time must not be negative")
    if args.nu == 0.0 and args.time >= SHOCK_TIME:
        parser.error(f"--time must be below {SHOCK_TIME:.3f}, when the shock forms, if --nu is 0")
    if args.dt_per_dx is not None and not args.dt_per_dx > 0.0:
        parser.error("--dt-per-dx must be positive")
    if not args.driver.exists():
        parser.error(f"{args.driver} not found: build the project first")

    solutions = []
    errors = []
    print(f"t = {args.time}, nu = {args.nu}")
    print(f"{'cells':>6}  {'L1 error':>10}  {'max error':>10}  {'L1 order':>8}")
    for i, n in enumerate(args.cells):
        options = shlex.split(args.options)
        if args.dt_per_dx is not None:
            options += ["-ts_dt", str(args.dt_per_dx / n)]  # the domain length is 1
        x, u = run_driver(args.driver, n, args.time, args.nu, options)
        difference = np.abs(u - exact_solution(x, args.time, args.nu))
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
        left.plot(x, exact_solution(x, args.time, args.nu), "k--", label="exact")
        left.set(xlabel="x", ylabel="u", title=f"Solution at t = {args.time}, nu = {args.nu}")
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
