"""Spatial convergence study of the Fortran vibrational eigensolver.

Place beside main.py and parameters.py; run: python grid_convergence.py
Only N changes. Each solver invocation has an independent working directory.
"""
import math
import subprocess
import tempfile
from datetime import datetime
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import parameters as p

ROOT = Path(__file__).resolve().parent
GRID_SIZES = (100, 200, 400, 800, 1600, 3200)
OSCILLATORS = ("harmonic", "morse")
ERROR_HEADER = ("n numerical_energy analytical_energy absolute_energy_error "
                "relative_energy_error_percent L2_error max_pointwise_error "
                "analytical_overlap final_residual inverse_iterations")


# ----------------------------------------------------------------
# ANALYTICAL REFERENCE SOLUTIONS (same conventions as validation.py)
# ----------------------------------------------------------------
def hermite(n, x):
    previous = np.ones_like(x)
    if n == 0:
        return previous
    current = 2 * x
    for k in range(1, n):
        previous, current = current, 2 * x * current - 2 * k * previous
    return current


def laguerre(n, alpha, x):
    previous = np.ones_like(x)
    if n == 0:
        return previous
    current = 1 + alpha - x
    for k in range(1, n):
        previous, current = current, (
            (2 * k + 1 + alpha - x) * current - (k + alpha) * previous
        ) / (k + 1)
    return current


def analytical_solution(name, n, r, lam):
    if name == "harmonic":
        x = np.sqrt(lam) * r
        energy = (2 * n + 1) / lam
        norm = (lam / np.pi)**0.25 / np.sqrt(2**n * math.factorial(n))
        psi = norm * np.exp(-x*x / 2) * hermite(n, x)
    else:
        s = lam - n - 0.5
        if s <= 0:
            return np.nan, np.full_like(r, np.nan)
        energy = 2 * (n + 0.5) / lam - (n + 0.5)**2 / lam**2
        y = 2 * lam * np.exp(-r)
        log_norm = 0.5 * (np.log(2*s) + math.lgamma(n+1)
                          - math.lgamma(n+2*s+1))
        psi = np.exp(log_norm + s*np.log(y) - y/2) * laguerre(n, 2*s, y)
    return energy, psi


def integrate(y, h):
    return h * (0.5*y[0] + np.sum(y[1:-1]) + 0.5*y[-1])


# ----------------------------------------------------------------
# READ AND VALIDATE SOLVER OUTPUT; CALCULATE ERRORS
# ----------------------------------------------------------------
def analyse_results(results, name, r, h, num_states, lam, tol):
    N = len(r) - 2
    ev = np.loadtxt(results / f"eigenvalues_{name}.dat", ndmin=2)
    vec = np.loadtxt(results / f"eigenvectors_{name}.dat", ndmin=2)
    hist = np.loadtxt(results / f"r_history_{name}.dat", ndmin=2)
    if (ev.shape != (num_states, 2)
            or not np.array_equal(ev[:, 0], np.arange(1, num_states+1))
            or vec.shape != (N*num_states, 3)
            or hist.shape[1] != 3
            or not all(np.all(np.isfinite(a)) for a in (ev, vec, hist))):
        raise ValueError(f"Unexpected {name} output in {results}")

    rows = []
    for n in range(num_states):
        state = n + 1
        block = vec[vec[:, 0] == state]
        block = block[np.argsort(block[:, 1])]
        if not np.array_equal(block[:, 1], np.arange(1, N+1)):
            raise ValueError(f"Missing/duplicate grid indices: {name}, n={n}")
        numerical = np.zeros(N+2)
        numerical[1:-1] = block[:, 2]
        if not np.isclose(integrate(numerical**2, h), 1.0,
                          rtol=0, atol=1e-8):
            raise ValueError(f"Wavefunction not normalized: {name}, n={n}")

        exact_energy, exact = analytical_solution(name, n, r, lam)
        numerical_energy = ev[n, 1]
        abs_error = abs(numerical_energy - exact_energy)
        rel_error = 100 * abs_error / abs(exact_energy)

        # Sign alignment only; never rescale the analytical infinite-domain
        # solution to the finite box, so truncation effects remain visible.
        if integrate(numerical * exact, h) < 0:
            numerical = -numerical
        difference = numerical - exact
        l2_error = np.sqrt(integrate(difference**2, h))
        max_error = np.max(np.abs(difference))
        overlap = integrate(numerical * exact, h)

        history = hist[hist[:, 0] == state]
        history = history[np.argsort(history[:, 1])]
        if (len(history) == 0 or not np.array_equal(history[:, 1],
                                                   np.arange(1, len(history)+1))
                or np.any(history[:, 2] < 0)):
            raise ValueError(f"Invalid residual history: {name}, n={n}")
        residual = history[-1, 2]
        if residual > tol:
            raise ValueError(f"Residual exceeds tolerance: {name}, n={n}")
        rows.append([n, numerical_energy, exact_energy, abs_error, rel_error,
                     l2_error, max_error, overlap, residual, len(history)])
    return np.asarray(rows, dtype=float)


# ----------------------------------------------------------------
# OBSERVED ORDER AND FIGURES
# ----------------------------------------------------------------
def observed_order(coarse, fine, h_coarse, h_fine):
    # Zero errors and missing analytical bound states are not log-defined.
    if not (np.isfinite(coarse) and np.isfinite(fine)
            and coarse > 0 and fine > 0):
        return np.nan
    return np.log(coarse / fine) / np.log(h_coarse / h_fine)


def plot_errors(path, name, h, tables, col, ylabel, suffix):
    fig, ax = plt.subplots(figsize=(9, 6))
    for n in range(tables.shape[1]):
        error = tables[:, n, col]
        valid = np.isfinite(error) & (error > 0)
        if np.any(valid):
            ax.loglog(h[valid], error[valid], "o-", label=f"n={n}")
    # Reference line anchored to the finest positive ground-state error.
    valid = np.flatnonzero(np.isfinite(tables[:, 0, col])
                           & (tables[:, 0, col] > 0))
    if len(valid):
        k = valid[-1]
        ax.loglog(h, tables[k, 0, col]*(h/h[k])**2, "k--",
                  label=r"$O(h^2)$ reference")
    ax.set(title=f"{name.title()}: {ylabel} convergence",
           xlabel="Grid spacing h", ylabel=ylabel)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path / f"{name}_{suffix}.png", dpi=400)
    return fig


def plot_orders(path, name, orders):
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for ax, col, label in zip(axes, (5, 6), ("Eigenvalue", "Wavefunction L2")):
        for n in np.unique(orders[:, 4]).astype(int):
            rows = orders[orders[:, 4] == n]
            ax.plot(rows[:, 1], rows[:, col], "o-", label=f"n={n}")
        ax.axhline(2, color="black", linestyle="--", label="Expected order 2")
        ax.set(xlabel="Finer grid size N", ylabel="Observed order p", title=label)
        ax.grid(alpha=0.25)
        ax.legend()
    fig.suptitle(f"{name.title()}: observed convergence orders")
    fig.tight_layout()
    fig.savefig(path / f"{name}_observed_orders.png", dpi=400)
    return fig


# ----------------------------------------------------------------
# MAIN EXPERIMENT
# ----------------------------------------------------------------
def main():
    rmin, rmax, lam = float(p.rmin), float(p.rmax), float(p.lam)
    num_states = int(p.num_states)
    bis_tol, inv_tol = float(p.bis_tol), float(p.inviter_tol)
    if not (rmin < rmax and lam > 0 and 1 <= num_states <= 6
            and bis_tol > 0 and inv_tol > 0):
        raise ValueError("Check parameters (current Fortran capacity: six states).")
    sources = sorted((ROOT / "solver_scripts").glob("*.f"))
    if not sources:
        raise FileNotFoundError("No Fortran sources found in solver_scripts/")

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    run = ROOT / "error_analysis" / "grid_convergence" / f"run_{stamp}"
    figures = run / "figures"
    figures.mkdir(parents=True, exist_ok=False)
    (run / "simulation_parameters.dat").write_text(
        f"rmin = {rmin}\nrmax = {rmax}\nlam = {lam}\n"
        f"num_states = {num_states}\nbis_tol = {bis_tol}\n"
        f"inviter_tol = {inv_tol}\nN = {GRID_SIZES}\n"
        "compiler_flags = -g -Wall -fcheck=all\n", encoding="utf-8")
    print(f"Saving convergence study in {run}", flush=True)

    records = {name: [] for name in OSCILLATORS}
    spacings = []
    # Temporary binary is separate from the original project executable.
    with tempfile.TemporaryDirectory(prefix="qm_grid_") as temp:
        solver = Path(temp) / "solver"
        subprocess.run(["gfortran", "-g", "-Wall", "-fcheck=all",
                        *map(str, sources), "-o", str(solver)],
                       cwd=ROOT, check=True)
        for N in GRID_SIZES:
            case = run / f"N_{N}"
            results = case / "results"
            results.mkdir(parents=True)
            params = f"{N}\n{rmin}\n{rmax}\n{lam}\n{num_states}\n{bis_tol}\n{inv_tol}\n"
            (case / "input.dat").write_text(params, encoding="utf-8")
            print(f"Running N = {N} ...", flush=True)
            # Fortran's relative results/ paths now resolve inside this case.
            with (case / "solver.log").open("w", encoding="utf-8") as log:
                result = subprocess.run([str(solver)], cwd=case, input=params,
                                        text=True, stdout=log,
                                        stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"Solver failed for N={N}. See {case/'solver.log'}")
            r = np.loadtxt(results / "1d_grid.dat", ndmin=1)
            h = (rmax-rmin)/(N+1)
            if (r.shape != (N+2,) or not np.allclose(r, np.linspace(rmin, rmax, N+2),
                                                   rtol=1e-10, atol=1e-12)):
                raise ValueError(f"Unexpected spatial grid for N={N}")
            spacings.append(h)
            for name in OSCILLATORS:
                table = analyse_results(results, name, r, h, num_states, lam, inv_tol)
                records[name].append(table)
                np.savetxt(case / f"{name}_errors.dat", table,
                           fmt=["%d"] + ["%.15e"]*8 + ["%d"], header=ERROR_HEADER)
                print(f"  {name:8s}: max eigenvalue error = {np.nanmax(table[:,3]):.6e}")

    h = np.asarray(spacings)
    for name in OSCILLATORS:
        tables = np.asarray(records[name])
        combined = np.vstack([np.column_stack((np.full(num_states, N),
                                               np.full(num_states, h[i]), tables[i]))
                              for i, N in enumerate(GRID_SIZES)])
        np.savetxt(run / f"{name}_convergence.dat", combined,
                   fmt=["%d", "%.15e", "%d"] + ["%.15e"]*8 + ["%d"],
                   header="N h " + ERROR_HEADER)
        orders = []
        for i in range(1, len(GRID_SIZES)):
            for n in range(num_states):
                orders.append([GRID_SIZES[i-1], GRID_SIZES[i], h[i-1], h[i], n,
                               observed_order(tables[i-1,n,3], tables[i,n,3], h[i-1], h[i]),
                               observed_order(tables[i-1,n,5], tables[i,n,5], h[i-1], h[i])])
        orders = np.asarray(orders)
        np.savetxt(run / f"{name}_orders.dat", orders,
                   fmt=["%d", "%d", "%.15e", "%.15e", "%d", "%.10e", "%.10e"],
                   header="N_coarse N_fine h_coarse h_fine n p_energy p_wavefunction_L2")
        print(f"\n{name.upper()} — observed order for the two finest grids")
        print(f"{'n':>4} {'Eigenvalue p':>16} {'Wavefunction p':>16}")
        for row in orders[orders[:, 1] == GRID_SIZES[-1]]:
            print(f"{int(row[4]):4d} {row[5]:16.6f} {row[6]:16.6f}")
        plot_errors(figures, name, h, tables, 3, "Absolute eigenvalue error", "energy_convergence")
        plot_errors(figures, name, h, tables, 5, "Wavefunction L2 error", "wavefunction_convergence")
        plot_orders(figures, name, orders)
    print(f"\nStudy complete. All data and figures saved to:\n{run}")
    plt.show()


if __name__ == "__main__":
    main()
