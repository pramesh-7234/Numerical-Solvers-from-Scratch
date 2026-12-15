import os
import math
import numpy as np
import matplotlib.pyplot as plt
import parameters as p

os.makedirs("figures/validation", exist_ok=True)
os.makedirs("error_analysis", exist_ok=True)

# ----------------------------------------------------------------
# SAVE TERMINAL OUTPUT TO A VALIDATION REPORT
# ----------------------------------------------------------------

report_path = "error_analysis/validation_results.dat"

# Clear the previous report at the beginning of each run.
with open(report_path, "w", encoding="utf-8"):
    pass


def report(*args, **kwargs):
    """Write the same formatted output to the terminal and report."""
    print(*args, **kwargs)

    with open(report_path, "a", encoding="utf-8") as f:
        print(*args, file=f, **kwargs)


# ----------------------------------------------------------------
# EXTRACTING NUMERICAL DATA
# ----------------------------------------------------------------

rarray = np.loadtxt("results/1d_grid.dat")

N = len(rarray) - 2
h = rarray[1] - rarray[0]
lam = p.lam

harmonic_eigenvalues = np.loadtxt(
    "results/eigenvalues_harmonic.dat",
    usecols=1, ndmin=1
)

morse_eigenvalues = np.loadtxt(
    "results/eigenvalues_morse.dat",
    usecols=1, ndmin=1
)

num_states = len(harmonic_eigenvalues)

# ----------------------------------------------------------------
# LOADING NUMERICAL EIGENFUNCTIONS
# ----------------------------------------------------------------

def load_eigenvectors(filepath, num_states):

    data = np.loadtxt(filepath, ndmin=2)

    eigvecs = np.zeros((num_states, N + 2))

    for state in range(1, num_states + 1):

        mask = data[:, 0].astype(int) == state

        indices = data[mask, 1].astype(int)
        values = data[mask, 2]

        eigvecs[state - 1, indices] = values

    return eigvecs


harmonic_eigvecs = load_eigenvectors(
    "results/eigenvectors_harmonic.dat",
    len(harmonic_eigenvalues)
)

morse_eigvecs = load_eigenvectors(
    "results/eigenvectors_morse.dat",
    len(morse_eigenvalues)
)

# ----------------------------------------------------------------
# TASK 1 AND 2:
# ANALYTICAL EIGENVALUE CALCULATION
# ----------------------------------------------------------------

def harmonic_energy(n):

    return (2 * n + 1) / lam


def morse_energy(n):

    if n + 0.5 >= lam:
        return np.nan

    return (
        2 * (n + 0.5) / lam
        - (n + 0.5)**2 / lam**2
    )


harmonic_analytical_energies = np.array([
    harmonic_energy(n)
    for n in range(len(harmonic_eigenvalues))
])

morse_analytical_energies = np.array([
    morse_energy(n)
    for n in range(len(morse_eigenvalues))
])

# Absolute errors

harmonic_energy_errors = np.abs(
    harmonic_eigenvalues - harmonic_analytical_energies
)

morse_energy_errors = np.abs(
    morse_eigenvalues - morse_analytical_energies
)

# Relative percentage errors

harmonic_relative_errors = (
    100 * harmonic_energy_errors
    / np.abs(harmonic_analytical_energies)
)

morse_relative_errors = (
    100 * morse_energy_errors
    / np.abs(morse_analytical_energies)
)

# ----------------------------------------------------------------
# PRINTING EIGENVALUE COMPARISONS
# ----------------------------------------------------------------

def print_energy_comparison(name, numerical, analytical):

    report("\n" + "=" * 85)
    report(name.upper(), "EIGENVALUE COMPARISON")
    report("=" * 85)

    report(
        f"{'n':<5}"
        f"{'Numerical':>18}"
        f"{'Analytical':>18}"
        f"{'Absolute Error':>20}"
        f"{'Relative Error (%)':>22}"
    )

    for n in range(len(numerical)):

        abs_error = abs(numerical[n] - analytical[n])

        rel_error = (
            100 * abs_error / abs(analytical[n])
        )

        report(
            f"{n:<5}"
            f"{numerical[n]:>18.10f}"
            f"{analytical[n]:>18.10f}"
            f"{abs_error:>20.6e}"
            f"{rel_error:>22.6e}"
        )


print_energy_comparison(
    "Harmonic",
    harmonic_eigenvalues,
    harmonic_analytical_energies
)

print_energy_comparison(
    "Morse",
    morse_eigenvalues,
    morse_analytical_energies
)

# ----------------------------------------------------------------
# PLOTTING EIGENVALUE COMPARISONS
# ----------------------------------------------------------------

fig, axes = plt.subplots(2, 2, figsize=(13, 9))

for row, name, numerical, analytical in [
    (
        0, "Harmonic",
        harmonic_eigenvalues,
        harmonic_analytical_energies
    ),
    (
        1, "Morse",
        morse_eigenvalues,
        morse_analytical_energies
    )
]:

    n = np.arange(len(numerical))

    error = np.abs(numerical - analytical)

    # Numerical vs analytical eigenvalues

    axes[row, 0].plot(
        n, analytical,
        color="black", marker="o",
        linewidth=1.5,
        label="Analytical"
    )

    axes[row, 0].scatter(
        n, numerical,
        color="red", marker="x",
        s=90, linewidths=2,
        label="Numerical", zorder=3
    )

    axes[row, 0].set_title(
        f"{name}: Eigenvalue Comparison"
    )

    axes[row, 0].set_xlabel("Quantum Number (n)")
    axes[row, 0].set_ylabel("Dimensionless Energy")
    axes[row, 0].set_xticks(n)
    axes[row, 0].legend()
    axes[row, 0].grid(alpha=0.3)

    # Absolute eigenvalue errors

    axes[row, 1].semilogy(
        n, error,
        color="royalblue",
        marker="o", linewidth=1.5
    )

    axes[row, 1].set_title(
        f"{name}: Absolute Eigenvalue Error"
    )

    axes[row, 1].set_xlabel("Quantum Number (n)")
    axes[row, 1].set_ylabel("Absolute Error")
    axes[row, 1].set_xticks(n)
    axes[row, 1].grid(alpha=0.3, which="both")

plt.tight_layout()

plt.savefig(
    "figures/validation/eigenvalue_comparison.png",
    dpi=400, bbox_inches="tight"
)

# ----------------------------------------------------------------
# TASK 3:
# ANALYTICAL HARMONIC OSCILLATOR EIGENFUNCTIONS
# ----------------------------------------------------------------

def hermite_polynomial(n, x):
    """
    Physicists' Hermite polynomials calculated
    using the three-term recurrence relation.
    """

    if n == 0:
        return np.ones_like(x)

    if n == 1:
        return 2 * x

    H_prev = np.ones_like(x)
    H_curr = 2 * x

    for k in range(1, n):

        H_next = 2 * x * H_curr - 2 * k * H_prev

        H_prev = H_curr
        H_curr = H_next

    return H_curr


def harmonic_wavefunction(n, r):

    x = np.sqrt(lam) * r

    normalization = (
        (lam / np.pi)**0.25
        / np.sqrt(2**n * math.factorial(n))
    )

    psi = (
        normalization
        * np.exp(-x**2 / 2)
        * hermite_polynomial(n, x)
    )

    return psi


harmonic_analytical_eigvecs = np.array([
    harmonic_wavefunction(n, rarray)
    for n in range(len(harmonic_eigenvalues))
])

# ----------------------------------------------------------------
# TASK 4:
# ANALYTICAL MORSE OSCILLATOR EIGENFUNCTIONS
# ----------------------------------------------------------------

def associated_laguerre(n, alpha, x):
    """
    Generalized associated Laguerre polynomials
    calculated using a three-term recurrence relation.
    """

    if n == 0:
        return np.ones_like(x)

    if n == 1:
        return 1 + alpha - x

    L_prev = np.ones_like(x)
    L_curr = 1 + alpha - x

    for k in range(1, n):

        L_next = (
            (2 * k + 1 + alpha - x) * L_curr
            - (k + alpha) * L_prev
        ) / (k + 1)

        L_prev = L_curr
        L_curr = L_next

    return L_curr


def morse_wavefunction(n, r):

    s = lam - n - 0.5

    # Analytical bound state does not exist

    if s <= 0:
        return np.full_like(r, np.nan)

    y = 2 * lam * np.exp(-r)

    # Logarithmic calculation of normalization constant

    log_normalization = 0.5 * (
        np.log(2 * s)
        + math.lgamma(n + 1)
        - math.lgamma(n + 2 * s + 1)
    )

    psi = (
        np.exp(log_normalization + s * np.log(y) - y / 2)
        * associated_laguerre(n, 2 * s, y)
    )

    return psi


morse_analytical_eigvecs = np.array([
    morse_wavefunction(n, rarray)
    for n in range(len(morse_eigenvalues))
])

# ----------------------------------------------------------------
# ALIGNING NUMERICAL AND ANALYTICAL EIGENFUNCTION SIGNS
# ----------------------------------------------------------------

def align_wavefunction_sign(numerical, analytical):

    overlap = h * np.dot(
        numerical[1:-1],
        analytical[1:-1]
    )

    if overlap < 0:
        return -numerical

    return numerical.copy()


for n in range(len(harmonic_eigenvalues)):

    harmonic_eigvecs[n] = align_wavefunction_sign(
        harmonic_eigvecs[n],
        harmonic_analytical_eigvecs[n]
    )


for n in range(len(morse_eigenvalues)):

    if np.all(np.isfinite(morse_analytical_eigvecs[n])):

        morse_eigvecs[n] = align_wavefunction_sign(
            morse_eigvecs[n],
            morse_analytical_eigvecs[n]
        )

# ----------------------------------------------------------------
# CALCULATING WAVEFUNCTION ERRORS
# ----------------------------------------------------------------

def trapezoidal_integral(y):

    return h * (
        0.5 * y[0]
        + np.sum(y[1:-1])
        + 0.5 * y[-1]
    )


def wavefunction_error(numerical, analytical):

    difference = numerical - analytical

    # L2 error

    l2_error = np.sqrt(
        trapezoidal_integral(difference**2)
    )

    # Maximum pointwise error

    max_error = np.max(np.abs(difference))

    # Inner product between numerical and analytical states

    overlap = trapezoidal_integral(
        numerical * analytical
    )

    return l2_error, max_error, overlap


def print_wavefunction_comparison(
    name, numerical, analytical
):

    report("\n" + "=" * 85)
    report(name.upper(), "WAVEFUNCTION COMPARISON")
    report("=" * 85)

    report(
        f"{'n':<5}"
        f"{'L2 Error':>20}"
        f"{'Maximum Error':>20}"
        f"{'Overlap':>20}"
    )

    for n in range(len(numerical)):

        l2_error, max_error, overlap = wavefunction_error(
            numerical[n], analytical[n]
        )

        report(
            f"{n:<5}"
            f"{l2_error:>20.8e}"
            f"{max_error:>20.8e}"
            f"{overlap:>20.12f}"
        )


print_wavefunction_comparison(
    "Harmonic",
    harmonic_eigvecs,
    harmonic_analytical_eigvecs
)

print_wavefunction_comparison(
    "Morse",
    morse_eigvecs,
    morse_analytical_eigvecs
)

# ----------------------------------------------------------------
# PLOTTING WAVEFUNCTION COMPARISONS
# ----------------------------------------------------------------

def plot_wavefunction_comparison(
    name, numerical, analytical, xlimits
):

    num_states = len(numerical)

    ncols = 2
    nrows = int(np.ceil(num_states / ncols))

    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(13, 3.5 * nrows),
        squeeze=False
    )

    axes = axes.flatten()

    for n in range(num_states):

        ax = axes[n]

        ax.plot(
            rarray, analytical[n],
            color="black",
            linewidth=2,
            label="Analytical"
        )

        ax.plot(
            rarray, numerical[n],
            color="red",
            linestyle="--",
            linewidth=1.8,
            label="Numerical"
        )

        l2_error, max_error, overlap = wavefunction_error(
            numerical[n], analytical[n]
        )

        ax.axhline(
            y=0, color="gray",
            linewidth=0.7, alpha=0.7
        )

        ax.set_title(
            f"n = {n} | L2 Error = {l2_error:.3e}",
            fontweight="bold"
        )

        ax.set_xlabel("r")
        ax.set_ylabel(r"$\psi_n(r)$")

        ax.set_xlim(*xlimits)
        ax.grid(alpha=0.25)
        ax.legend()

    for i in range(num_states, len(axes)):
        axes[i].axis("off")

    fig.suptitle(
        f"{name} Oscillator: Numerical vs Analytical Wavefunctions",
        fontsize=16, fontweight="bold"
    )

    plt.tight_layout(rect=[0, 0, 1, 0.96])

    plt.savefig(
        f"figures/validation/{name.lower()}_wavefunction_comparison.png",
        dpi=400, bbox_inches="tight"
    )


plot_wavefunction_comparison(
    "Harmonic",
    harmonic_eigvecs,
    harmonic_analytical_eigvecs,
    (-2, 2)
)

plot_wavefunction_comparison(
    "Morse",
    morse_eigvecs,
    morse_analytical_eigvecs,
    (-2, 6)
)

# ----------------------------------------------------------------
# TASK 5:
# VERIFICATION OF INTERIOR NODE COUNTS
# ----------------------------------------------------------------

def count_nodes(psi, relative_tol=1e-7):
    """
    Counts sign changes after removing boundary points
    and negligibly small amplitudes in the wavefunction tails.
    """

    interior = psi[1:-1]

    threshold = (
        relative_tol * np.max(np.abs(interior))
    )

    significant = interior[
        np.abs(interior) > threshold
    ]

    signs = np.sign(significant)

    nodes = np.count_nonzero(
        signs[1:] * signs[:-1] < 0
    )

    return nodes


def verify_nodes(name, eigenvectors):

    report("\n" + "=" * 65)
    report(name.upper(), "NODE COUNT VERIFICATION")
    report("=" * 65)

    report(
        f"{'n':<8}"
        f"{'Expected Nodes':>18}"
        f"{'Computed Nodes':>18}"
        f"{'Status':>15}"
    )

    for n, psi in enumerate(eigenvectors):

        computed_nodes = count_nodes(psi)

        status = (
            "PASS" if computed_nodes == n else "FAIL"
        )

        report(
            f"{n:<8}"
            f"{n:>18}"
            f"{computed_nodes:>18}"
            f"{status:>15}"
        )


verify_nodes("Harmonic", harmonic_eigvecs)
verify_nodes("Morse", morse_eigvecs)

# ----------------------------------------------------------------
# TASK 6:
# INVERSE ITERATION RESIDUAL CONVERGENCE
# ----------------------------------------------------------------

harmonic_residuals = np.loadtxt(
    "results/r_history_harmonic.dat",
    ndmin=2
)

morse_residuals = np.loadtxt(
    "results/r_history_morse.dat",
    ndmin=2
)


def plot_residual_history(name, data):

    plt.figure(figsize=(10, 7))

    states = np.unique(data[:, 0].astype(int))

    max_iteration = 1

    report("\n" + "=" * 65)
    report(name.upper(), "INVERSE ITERATION CONVERGENCE")
    report("=" * 65)

    report(
        f"{'n':<8}"
        f"{'Iterations':>18}"
        f"{'Final Residual':>22}"
    )

    for state in states:

        mask = data[:, 0].astype(int) == state

        iterations = data[mask, 1].astype(int)
        residuals = data[mask, 2]

        plt.semilogy(
            iterations, residuals,
            marker="o",
            markersize=6,
            linewidth=1.5,
            label=f"n = {state - 1}"
        )

        max_iteration = max(
            max_iteration, np.max(iterations)
        )

        report(
            f"{state - 1:<8}"
            f"{iterations[-1]:>18}"
            f"{residuals[-1]:>22.8e}"
        )

    # Required convergence tolerance

    plt.axhline(
        y=p.inviter_tol,
        color="black",
        linestyle="--",
        linewidth=1.5,
        label="Convergence Tolerance"
    )

    plt.title(
        f"{name} Oscillator: Inverse Iteration Convergence",
        fontsize=14, fontweight="bold"
    )

    plt.xlabel("Iteration Number")
    plt.ylabel("Eigenpair Residual")

    plt.xticks(
        np.arange(1, max_iteration + 1)
    )

    plt.grid(alpha=0.3, which="both")
    plt.legend()

    plt.tight_layout()

    plt.savefig(
        f"figures/validation/{name.lower()}_residual_convergence.png",
        dpi=400, bbox_inches="tight"
    )


plot_residual_history(
    "Harmonic",
    harmonic_residuals
)

plot_residual_history(
    "Morse",
    morse_residuals
)

# ----------------------------------------------------------------
# DISPLAYING ALL FIGURES
# ----------------------------------------------------------------

plt.show()