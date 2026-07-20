# Deterministic 2D Wave Equation Solver

A lightweight and deterministic implementation of the classical two-dimensional wave equation using an explicit finite-difference method with leapfrog time integration.

The project serves as a compact reference implementation for scientific computing, numerical simulation, computational physics and software verification. It emphasizes correctness, reproducibility and numerical stability while remaining easy to understand and extend.

---

# Overview

This project simulates how a wave travels across a two-dimensional surface.

Starting from a single disturbance placed at the center of the grid, the program calculates how the wave propagates outward over time while preserving the mathematical properties of the underlying physical system.

At every simulation step, the next state of the wave is computed from the previous states using a deterministic numerical method. Because identical inputs always produce identical outputs, the implementation is fully reproducible and suitable for verification, benchmarking and educational purposes.

Although intentionally compact, the same numerical principles are widely used in scientific computing, engineering and physics to simulate systems governed by partial differential equations.

---

# How It Works

The simulation begins by creating a square two-dimensional grid with a single displacement placed at its center.

For every simulation step:

- The neighboring cells are sampled using a five-point Laplacian stencil.
- The next wave state is computed using leapfrog time integration.
- Periodic boundary conditions allow waves to leave one side of the grid and re-enter from the opposite side.
- Numerical diagnostics verify that important physical quantities remain conserved throughout the simulation.

The result is a stable oscillating wave that propagates naturally across the grid.

---

# Features

- Classical 2D wave equation solver
- Explicit second-order finite-difference method
- Leapfrog time integration
- Five-point Laplacian stencil
- Periodic boundary conditions
- Deterministic execution
- CFL stability verification
- Cross-time discrete energy conservation
- Field sum conservation monitoring
- Double-precision floating-point arithmetic
- Optional visualization using Matplotlib
- Lightweight pure Python implementation

---

# Numerical Method

The solver approximates the continuous wave equation on a regular Cartesian grid using finite differences.

Spatial derivatives are computed with second-order central differences, while time evolution is performed using the leapfrog integration scheme. A second-order initialization ensures consistency with zero initial velocity and allows the simulation to begin without introducing artificial numerical errors.

Periodic boundary conditions are implemented through circular indexing, eliminating artificial edge reflections while maintaining numerical consistency across the domain.

---

# Verification

The implementation continuously validates numerical correctness during execution.

Verification includes:

- CFL stability condition
- Recurrence consistency
- Field sum conservation
- Cross-time discrete energy conservation
- Numerical drift monitoring
- Assertion-based validation

For the reference configuration, both energy and field conservation remain close to machine precision throughout the simulation, demonstrating the correctness and stability of the numerical implementation.

---

# Applications

This project can serve as a reference implementation for:

- Scientific Computing
- Computational Physics
- Numerical Analysis
- Partial Differential Equations (PDEs)
- Finite-Difference Methods
- Wave Propagation Simulation
- Engineering Simulations
- Software Verification
- Numerical Benchmarking
- Scientific Software Development
- Educational Demonstrations
- Deterministic Testing

---

# Design Principles

The implementation prioritizes:

- Correctness
- Determinism
- Reproducibility
- Numerical Stability
- Readability
- Maintainability
- Portability

Rather than maximizing performance, the project focuses on providing a mathematically transparent implementation that is easy to inspect, validate and extend.

---

# Future Improvements

Possible extensions include:

- Variable wave velocity
- Higher-order finite-difference schemes
- Absorbing boundary conditions
- 3D wave propagation
- GPU acceleration
- SIMD optimization
- Native C or Zig implementations
- Adaptive mesh refinement
- Parallel execution
- Performance benchmarking

---

# Repository Structure

```
.
├── wave_solver.py
├── README.md
└── LICENSE
```

The project is intentionally lightweight, making it suitable as a standalone numerical reference implementation or as a starting point for larger simulation systems.

---

# License

MIT License
