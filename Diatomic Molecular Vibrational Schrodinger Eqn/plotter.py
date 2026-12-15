import matplotlib.pyplot as plt 
import numpy as np 
# ----------------------------------------------------------------
# Extracting potential, eigenvalue and eigenvector data
# ----------------------------------------------------------------

rarray = np.loadtxt("results/1d_grid.dat")

potential_data = np.loadtxt("results/potential_data.dat")
harmonic_array = potential_data[:, 0]
morse_array = potential_data[:, 1]

harmonic_eigenvalues = np.loadtxt(
    "results/eigenvalues_harmonic.dat", usecols=1, ndmin=1
)

morse_eigenvalues = np.loadtxt(
    "results/eigenvalues_morse.dat", usecols=1, ndmin=1
)

# ----------------------------------------------------------------
# LOADING EIGENVECTORS
# ----------------------------------------------------------------

def load_eigenvectors(filepath, n_interior, num_states):
    """
    Reads eigenvectors stored as:
    state_index   grid_index   value

    Returns an array of shape (num_states, n_interior + 2),
    including zero boundary values.
    """

    data = np.loadtxt(filepath, ndmin=2)
    eigvecs = np.zeros((num_states, n_interior + 2))

    for state in range(1, num_states + 1):
        mask = data[:, 0].astype(int) == state
        indices = data[mask, 1].astype(int)
        vals = data[mask, 2]

        eigvecs[state - 1, indices] = vals

    return eigvecs


n_interior = len(rarray) - 2

harmonic_eigvecs = load_eigenvectors(
    "results/eigenvectors_harmonic.dat",
    n_interior,
    len(harmonic_eigenvalues)
)

morse_eigvecs = load_eigenvectors(
    "results/eigenvectors_morse.dat",
    n_interior,
    len(morse_eigenvalues)
)

# ----------------------------------------------------------------
# FIXING THE SIGN OF GROUND-STATE WAVEFUNCTIONS
# ----------------------------------------------------------------

def positive_ground_state(psi):
    """
    Adopts the convention that the ground-state wavefunction
    has a positive dominant amplitude.

    Multiplication by -1 does not alter normalization,
    probability density or the eigenvalue equation.
    """

    peak_index = np.argmax(np.abs(psi))

    if psi[peak_index] < 0:
        return -psi

    return psi


harmonic_eigvecs[0] = positive_ground_state(harmonic_eigvecs[0])
morse_eigvecs[0] = positive_ground_state(morse_eigvecs[0])

# ----------------------------------------------------------------
# SCALING WAVEFUNCTIONS FOR VISUALIZATION
# ----------------------------------------------------------------

def scale_wavefunction(psi, energies, i, frac=0.42):
    """
    Scales the maximum absolute amplitude of a wavefunction
    according to the nearest energy-level separation.

    This scaling is purely for visualization and does not
    modify the physically normalized eigenvectors.
    """

    gaps = []

    if i > 0:
        gaps.append(energies[i] - energies[i - 1])

    if i < len(energies) - 1:
        gaps.append(energies[i + 1] - energies[i])

    local_gap = min(gaps) if gaps else 1.0

    amplitude = np.max(np.abs(psi))

    return frac * local_gap * psi / amplitude


# ----------------------------------------------------------------
# POTENTIAL PLOT
# ----------------------------------------------------------------

plt.figure(figsize=(9, 6))

plt.plot(rarray, harmonic_array, color="black",
         label="Harmonic")

plt.plot(rarray, morse_array, color="red",
         label="Morse")

plt.title("Dimensionless Potential Plots")
plt.ylabel("V(r)")
plt.xlabel("r")

plt.legend()
plt.grid(alpha=0.4)

plt.ylim(0, 8)
plt.xlim(-2, 6)

plt.savefig("figures/potential_plot.png",
            dpi=800, bbox_inches="tight")

# ----------------------------------------------------------------
# HARMONIC OSCILLATOR: POTENTIAL, ENERGY LEVELS AND WAVEFUNCTIONS
# ----------------------------------------------------------------

plt.figure(figsize=(10, 8))

plt.plot(rarray, harmonic_array, color="black",
         linewidth=2, label="Harmonic Potential")

for i, energy in enumerate(harmonic_eigenvalues):

    # Energy level
    plt.axhline(y=energy, color="gray",
                linestyle="--", linewidth=0.8, alpha=0.7)

    # Scale the wavefunction for visualization
    psi_scaled = scale_wavefunction(
        harmonic_eigvecs[i],
        harmonic_eigenvalues,
        i,
        frac=0.42
    )

    # Plot wavefunction about its corresponding energy level
    # Ensure the ground-state wavefunction points upwards
    if i == 0:
        if psi_scaled[np.argmax(np.abs(psi_scaled))] < 0:
            psi_scaled = -psi_scaled

        # Plot wavefunction about its corresponding energy level
    line, = plt.plot(
        rarray, energy + psi_scaled,
        linewidth=2, zorder=3
    )

    # Obtain the colour of the corresponding wavefunction
    wave_colour = line.get_color()

    # Calculate and scale the probability density
    peak = np.max(np.abs(psi_scaled))

    probability_density = np.abs(psi_scaled)**2

    density_scaled = (
        1 * peak * probability_density
        / np.max(probability_density)
    )

    # Shade the area under the probability density curve
    plt.fill_between(
        rarray,
        energy,
        energy + density_scaled,
        color=wave_colour,
        alpha=0.30,
        linewidth=0,
        zorder=1.5
    )

    # Energy level annotation
    plt.text(2.05, energy + 0.025,
             f"n={i}, E={energy:.4f}",
             fontsize=11, fontweight="bold",
             va="bottom")

plt.title("Harmonic Oscillator: Energy Levels and Wavefunctions")
plt.xlabel("r", fontsize=12)
plt.ylabel("Dimensionless Energy", fontsize=12)

plt.xlim(-2, 3.5)
plt.ylim(0, 1.2 * max(harmonic_eigenvalues))

plt.grid(alpha=0.2)
plt.legend(loc="upper left")

plt.savefig("figures/harmonic_energy_levels.png",
            dpi=800, bbox_inches="tight")

# ----------------------------------------------------------------
# MORSE OSCILLATOR: POTENTIAL, ENERGY LEVELS AND WAVEFUNCTIONS
# ----------------------------------------------------------------

plt.figure(figsize=(10, 8))

plt.plot(rarray, morse_array, color="red",
         linewidth=2, label="Morse Potential")

for i, energy in enumerate(morse_eigenvalues):

    # Energy level
    plt.axhline(y=energy, color="gray",
                linestyle="--", linewidth=0.8, alpha=0.7)

    # Scale the wavefunction for visualization
    psi_scaled = scale_wavefunction(
        morse_eigvecs[i],
        morse_eigenvalues,
        i,
        frac=0.42
    )

    # Plot wavefunction about its corresponding energy level
    # Ensure the ground-state wavefunction points upwards
    if i == 0:
        if psi_scaled[np.argmax(np.abs(psi_scaled))] < 0:
            psi_scaled = -psi_scaled

        # Plot wavefunction about its corresponding energy level
    line, = plt.plot(
        rarray, energy + psi_scaled,
        linewidth=2, zorder=3
    )

    # Obtain the colour of the corresponding wavefunction
    wave_colour = line.get_color()

    # Calculate and scale the probability density
    peak = np.max(np.abs(psi_scaled))

    probability_density = np.abs(psi_scaled)**2

    density_scaled = (
        1 * peak * probability_density
        / np.max(probability_density)
    )

    # Shade the area under the probability density curve
    plt.fill_between(
        rarray,
        energy,
        energy + density_scaled,
        color=wave_colour,
        alpha=0.30,
        linewidth=0,
        zorder=1.5
    )

    # Energy level annotation
    plt.text(4.1, energy + 0.015,
             f"n={i}, E={energy:.4f}",
             fontsize=11, fontweight="bold",
             va="bottom")

# Dissociation limit
plt.axhline(y=1.0, color="black",
            linestyle=":", linewidth=1.5,
            label="Dissociation Limit")

plt.title("Morse Oscillator: Energy Levels and Wavefunctions")
plt.xlabel("r", fontsize=12)
plt.ylabel("Dimensionless Energy", fontsize=12)

plt.xlim(-2, 6)
plt.ylim(0, max(1.15, 1.2 * max(morse_eigenvalues)))

plt.grid(alpha=0.2)
plt.legend(loc="upper left")

plt.savefig("figures/morse_energy_levels.png",
            dpi=800, bbox_inches="tight")

# ----------------------------------------------------------------
# DISPLAYING ALL FIGURES
# ----------------------------------------------------------------

plt.show()