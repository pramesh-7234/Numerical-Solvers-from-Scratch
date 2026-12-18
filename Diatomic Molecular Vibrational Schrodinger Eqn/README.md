# Diatomic Molecular Vibrational Schrödinger Equation

## Motivation

This project started as an attempt to explore numerical methods
and scientific computing through a problem in quantum mechanics.

Rather than using an existing eigensolver to solve the Schrödinger
equation, I wanted to understand the mathematics behind the problem,
build my own numerical solver from scratch, and see how well it
performs.

The idea was to bring together some of the mathematics, quantum
chemistry and programming that I have been learning and use them
to solve an actual physical problem.

A considerable part of this project involved working out the
mathematics with pen and paper before writing the code.

## The Physical Problem

A diatomic molecule can be thought of as two atoms connected
by a chemical bond. These atoms vibrate about their equilibrium
separation, and their vibrational motion can be described using
the Schrödinger equation.

Two potential energy models are considered in this project:

- **Harmonic potential:** A simple approximation of molecular
  vibrations near the equilibrium bond length.
- **Morse potential:** A more realistic model that accounts for
  anharmonicity and molecular dissociation.

The objective is to numerically calculate the vibrational energy
eigenvalues and their corresponding wavefunctions for both
potentials and investigate how well these models describe
actual molecular vibrations.

![Harmonic and Morse Potentials](./figures/potential_plot.png)

## What Was Done?

The project was divided into four major stages.

### 1. Development of the Numerical Solver

The one-dimensional, time-independent vibrational Schrödinger
equation was transformed into its dimensionless form and
discretized using the finite difference method.

The mathematical structure of the resulting Hamiltonian matrix
was exploited to avoid storing and operating on a full dense
matrix.

The entire numerical eigensolver was implemented in Fortran,
without relying on external numerical linear algebra libraries
for the eigenvalue and eigenvector calculations.

The solver calculates:

- Vibrational energy eigenvalues
- Corresponding normalized eigenfunctions
- Eigenpair residuals
- Wavefunction overlap matrices
- Convergence histories of inverse iteration

The Fortran implementation is available in the
[solver_scripts](./solver_scripts/) directory.

The Python scripts [main.py](./main.py) and
[parameters.py](./parameters.py) are used to compile and execute
the solver and specify the simulation parameters.

### 2. Numerical Validation and Error Analysis

Both the harmonic and Morse potentials have known analytical
solutions, which makes them particularly useful for testing
the accuracy of a numerical eigensolver.

The calculated eigenvalues and eigenfunctions were compared
against their analytical counterparts.

The analysis includes:

- Absolute and relative eigenvalue errors
- L2 wavefunction errors
- Maximum pointwise wavefunction errors
- Normalization and orthogonality checks
- Eigenpair residuals
- Convergence of inverse iteration

Relevant files:

- [validation.py](./validation.py)
- [Validation results](./Error%20and%20Spatial%20Convergence%20Analysis/validation_results.dat)
- [Validation figures](./figures/validation/)

### 3. Spatial Convergence Analysis

An important part of developing a numerical solver is understanding
how its accuracy changes as the computational grid is refined.

The solver was tested using the following numbers of interior
grid points:

N = 100, 200, 400, 800, 1600 and 3200.

The computational domain and physical parameters were kept
unchanged while the grid spacing was progressively reduced.

The convergence of both the eigenvalue and wavefunction errors
was investigated.

The results demonstrated approximately second-order spatial
convergence, consistent with the theoretical accuracy of the
finite difference approximation used in the solver.

Relevant files:

- [grid_convergence.py](./grid_convergence.py)
- [Spatial convergence study](./Error%20and%20Spatial%20Convergence%20Analysis/Spatial%20Convergence%20Study/)

### 4. Experimental Validation

After comparing the solver against analytical solutions, the
next step was to investigate how well the physical models
describe real molecules.

Two diatomic molecules were selected:

- Hydrogen chloride (HCl)
- Carbon monoxide (CO)

Experimentally determined molecular and spectroscopic parameters
were used to construct the respective harmonic and Morse
potentials.

The first six vibrational states were calculated for both
molecules, and the transition wavenumbers were compared against
published experimental data.

Two types of transitions were considered:

- Transitions from the vibrational ground state to subsequent
  excited states.
- Transitions between adjacent vibrational states.

As expected, the Morse potential provided a considerably better
description of the experimental vibrational energy levels than
the harmonic potential.

This part of the project was particularly interesting because
it demonstrated the difference between numerical accuracy and
physical model accuracy. A numerical solver can accurately solve
an equation, but that does not necessarily mean that the equation
itself accurately describes the physical system.

The comparison is not a completely independent prediction,
since experimentally determined spectroscopic constants are
used to construct the potentials.

Relevant files:

- [experimental_validation.py](./experimental_validation.py)
- [Experimental validation results](./Error%20and%20Spatial%20Convergence%20Analysis/experimental_validation/)

## Calculated Energy Levels and Wavefunctions

### Harmonic Potential

![Harmonic Energy Levels](./figures/harmonic_energy_levels.png)

### Morse Potential

![Morse Energy Levels](./figures/morse_energy_levels.png)

## Numerical Methods Used

The following mathematical and numerical methods were explored
and implemented during the project:

- Finite difference discretization
- Gershgorin circle theorem
- Sturm counting
- Bisection method
- Shifted inverse iteration
- Thomas algorithm
- Composite trapezoidal integration

The mathematical theory and implementation of these methods
are discussed in detail in the project report.

## Project Structure

```text
Diatomic Molecular Vibrational Schrodinger Eqn/
│
├── main.py
├── parameters.py
├── plotter.py
├── validation.py
├── grid_convergence.py
├── experimental_validation.py
│
├── solver_scripts/
│   ├── main.f
│   ├── linspace.f
│   ├── potential.f
│   ├── hamiltonian.f
│   ├── gershgorin_bounds.f
│   ├── sturm_counting.f
│   ├── bisection.f
│   ├── inverse_iter.f
│   ├── thomas_algorithm.f
│   ├── eigpair_R.f
│   ├── trapezoidal_int.f
│   └── orthogonality.f
│
├── results/
├── figures/
├── Error and Spatial Convergence Analysis/
│   ├── Spatial Convergence Study/
│   ├── experimental_validation/
│   └── validation_results.dat
│
├── Books/
├── Project Report.pdf
└── README.md
```

## Running the Solver

### Requirements

- GNU Fortran compiler (gfortran)
- Python 3
- NumPy
- Matplotlib

On Ubuntu or other Debian-based Linux distributions, the
Fortran compiler can be installed using:

```bash
sudo apt install gfortran
```

The required Python packages can be installed in a Python
environment using:

```bash
python3 -m pip install numpy matplotlib
```

### Running the Simulation

Open a terminal inside the project directory.

The simulation parameters can be modified in
[parameters.py](./parameters.py).

These include the computational domain, number of interior
grid points, dimensionless physical parameter, number of
vibrational states and convergence tolerances.

The current Fortran implementation supports up to six
vibrational states.

To compile and execute the solver:

```bash
python3 main.py
```

There is no need to compile the individual Fortran files
manually. The Python script takes care of the compilation
and execution.

The numerical results are stored in the `results/` directory.

### Visualization

To generate plots of the potentials, energy levels and
wavefunctions:

```bash
python3 plotter.py
```

### Numerical Validation

To compare the numerical results with the analytical solutions:

```bash
python3 validation.py
```

### Spatial Convergence Analysis

```bash
python3 grid_convergence.py
```

### Experimental Validation

```bash
python3 experimental_validation.py
```

The analysis scripts generate new output files in the
`error_analysis/` directory.

The results from the original study have been preserved in the
[Error and Spatial Convergence Analysis](./Error%20and%20Spatial%20Convergence%20Analysis/)
directory.

## Project Report

A detailed report documenting the entire project is available here:

**[Read the complete project report (PDF)](./Project%20Report.pdf)**

The report covers:

- The physical model
- Mathematical formulation of the problem
- Numerical methods and their underlying theory
- Numerical results and error analysis
- Spatial convergence analysis
- Experimental validation
- Fortran and Python source code
- References

The report also contains internal hyperlinks between the
discussion of the numerical methods and their corresponding
source code.

## What I Learned

Apart from learning several new numerical methods, this project
helped me understand how different numerical methods can be
integrated to solve a particular problem.

More importantly, it made me deeply appreciate how the
mathematical structure of a problem can be exploited to write
computationally efficient code.

It also made me realize the importance of working out the
mathematics with pen and paper before writing even a single
line of code.

Sometimes, spending a little more time with a pencil and a
notebook can save a lot of time in front of a computer.

## References

The following books were particularly helpful during the
development of this project:

- *Numerical Linear Algebra* — Lloyd N. Trefethen and David Bau III.
- *Linear Algebra* - Friedberg, Insel and Spence
- *Numerical Recipes: The Art of Scientific Computing* —
  William H. Press et al.
- *Practical Quantum Mechanics* — Siegfried Flügge.

The sources of the experimental molecular parameters and
spectroscopic data are documented in the project report and
the experimental validation script.

## Acknowledgements

I would like to thank my mentor, Professor Rahul Sharma,
Head of the Department of Chemistry at St. Xavier's College
(Autonomous), Kolkata, for his guidance in matters of
physical and quantum chemistry.

I would also like to acknowledge the assistance of OpenAI's
ChatGPT in generating Python code for data analysis and
visualization, and in helping me prepare the project report
in LaTeX.

---

This project is part of my ongoing journey into numerical
mathematics and scientific computing.

More solvers to come!
