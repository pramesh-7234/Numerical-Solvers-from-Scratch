# Numerical Solvers from Scratch

Welcome!

This repository is a growing collection of projects where I attempt to
build numerical solvers from scratch and use them to solve interesting
problems in mathematics, physics and other areas of science.

## Why from scratch?

There are plenty of excellent numerical libraries out there that can
solve complicated problems with just a few lines of code. But where
is the fun in that if you are trying to understand how things work?

The idea behind these projects is to get my hands dirty with the
mathematics, understand the numerical algorithms, implement them,
make mistakes, debug them and eventually get something that works.

I am particularly interested in how the mathematical structure of a
problem can be exploited to design computationally efficient algorithms.

## The General Approach

Most projects in this repository will follow a similar workflow:

1. Understand the physical or mathematical problem.
2. Work out the mathematics with pen and paper.
3. Explore and select appropriate numerical methods.
4. Implement the numerical solver from scratch.
5. Validate the results against analytical solutions or experimental data.
6. Investigate numerical accuracy and computational efficiency.
7. Document what I learned along the way.

Of course, things rarely go this smoothly in practice!
But don't worry, messing up is part of the journey!! 

## Projects

### 01. Diatomic Molecular Vibrational Schrödinger Equation

A numerical study of the vibrational Schrödinger equation for
diatomic molecules using the harmonic and Morse potentials.

The project involves the development of a numerical eigensolver
using Fortran, with Python being used for visualization, data
analysis and validation.

Numerical methods explored in this project include:

- Finite difference discretization
- Gershgorin circle theorem
- Sturm counting
- Bisection method
- Shifted inverse iteration
- Thomas algorithm
- Numerical integration

The solver is validated against analytical solutions and
experimental vibrational data for HCl and CO.

[Explore the project](./Diatomic%20Molecular%20Vibrational%20Schrodinger%20Eqn)

## Tools and Languages

- Fortran
- Python
- C++ (for future projects)
- LaTeX
- Linux

And, perhaps most importantly, pen and paper.

## A Note

This repository is primarily a record of my learning journey
in numerical mathematics and scientific computing.

The solvers here are not intended to replace established
scientific computing libraries. Rather, they are an attempt
to understand the mathematics and algorithms that make such
libraries possible.

There will undoubtedly be things that can be improved,
and that is very much part of the process.

More projects to come!
