# Two-Particle Molecular Dynamics Simulation (Lennard-Jones Potential)

This project is from independent research and development conducted during my **Master of Science program in Computational Physics**. The entire methodology, analysis, and implementation of all numerical solvers were executed solely by me, and the full work is documented in the accompanying report and code.

---

## Table of Contents

* [About The Project](#about-the-project)
* [Core Objectives](#core-objectives)
* [Languages and Libraries](#languages-and-libraries)
* [Methods Implemented](#methods-implemented)
* [Key Findings](#key-findings)
* [Getting Started](#getting-started)
* [Full Project Report](#full-project-report)
* [Contact](#contact)

---

## About The Project

This work focuses on simulating the basic **two-particle dynamics** of atomic systems using the principles of **Molecular Dynamics (MD)**. The core of the project involves modeling the inter-atomic forces using the **Lennard-Jones (LJ) potential** and computing the time evolution of the particles using the **Velocity Verlet algorithm**.

The project validates the implementation through stability tests, ensuring the conservation of total energy, and analyzing the potential's attractive and repulsive regimes.

## Core Objectives

1.  **Implement Lennard-Jones Potential:** Accurately calculate the potential energy $V(r)$ and the force $F(r)$ between two atoms using the $r^{-12}$ (repulsion) and $r^{-6}$ (attraction) terms.
2.  **Implement Velocity Verlet Integrator:** Develop the Velocity Verlet algorithm to efficiently and stably compute the time evolution of the particles' positions and velocities.
3.  **Verify Energy Conservation:** Perform long-term simulations to demonstrate that the Velocity Verlet algorithm conserves the total energy (Hamiltonian) of the system for sufficiently small time steps ($\Delta t$).
4.  **Analyze Numerical Stability:** Investigate the relationship between the time step size ($\Delta t$) and the system's energy fluctuations to determine the stability limits of the numerical method.

---

## Languages and Libraries

| Category | Tools & Libraries | Competency Demonstrated |
| :--- | :--- | :--- |
| **Language** | Python | Efficient development of the core simulation logic. |
| **Numerical** | NumPy | Advanced array manipulation for position and velocity vectors, and kinetic/potential energy calculations. |
| **Visualization** | Matplotlib | Generating high-quality plots for particle trajectories and energy conservation analysis. |

---

## Methods Implemented

The computational core of the project implements the following techniques:

| Method | Role in Project | Key Implementation Detail |
| :--- | :--- | :--- |
| **Lennard-Jones (LJ) Potential** | Inter-atomic interaction model. | Used the standard $V(r)=4\epsilon[(\sigma/r)^{12}-(\sigma/r)^6]$ form, accurately describing both short-range repulsion and long-range van der Waals attraction. |
| **Velocity Verlet Algorithm** | Time integration. | A symplectic, high-order integrator used to update position and velocity vectors in a manner that intrinsically conserves energy better than simpler methods (like Euler). |
| **Finite Difference Force Check** | Code validation. | The analytical force derived from the LJ potential was successfully compared against a numerical finite-difference approximation to ensure correct implementation. |
| **Energy Conservation Analysis** | Stability test. | Measured the variation in the total Hamiltonian ($\Delta H$) over time for various time steps to confirm the algorithm's stability properties. |

## Key Findings

* **Successful Trajectory Modeling:** The simulation correctly captured characteristic LJ dynamics, including the "bouncing test" where particles approach, repel sharply, and separate.
* **Energy Conservation Confirmed:** For small time steps ($\Delta t < 0.5$), the total energy fluctuations remained minimal and bounded, validating the stability and accuracy of the Velocity Verlet integration.
* **Numerical Instability Identified:** As the time step increased beyond a critical value ($\Delta t \approx 0.75$), the total energy began to fluctuate exponentially, demonstrating the breakdown of numerical stability due to large discretization errors.
* **LJ Potential Efficacy:** The project confirmed that the Lennard-Jones potential and the Velocity Verlet integrator constitute a robust model for studying the fundamental dynamics of simple atomic systems.

---

## Getting Started

### Execution

To run the simulation and generate the results and visualizations, execute the core solver script:

```bash
python Two_Particle_Dynamics.py
```
---

## Full Project Report

For a complete breakdown of the theoretical derivations and full numerical results, please see the final project report:

[**Full Dynamics Project Report (PDF)**](Two_Particle_Dynamics.pdf)

---

## Contact

I'm happy to hear your feedback or answer any questions about this project!

**Author** Rama Khalil

**Email**  rama.khalil.990@gmail.com
