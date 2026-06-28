# Computational Astrophysics: N-Body Tree Code Simulation

An efficient N-Body simulation developed as part of a university project for the Computational Astrophysics course (Autumn Semester 2025). 

The project implements the hierarchical Barnes-Hut algorithm utilizing an Octree spatial partitioning scheme to reduce the algorithmic complexity of gravitational force calculations from $O(N^2)$ to $O(N \log N)$.

## Features

### Physics & Numerical Methods
* **Density Profile Verification:** Comparison of initial particle distributions against analytical Hernquist profiles using Poissonian error bars.
* **Unit Scaling:** Mapping of dimensionless simulation constants ($G=1$) to parsecs, solar masses, and years.
* **Time Integration:** Leapfrog stepping scheme for tracking particle positions and velocities over time.
* **Barnes-Hut Algorithm:** Tree-code implementation using 3D Octree spatial partitioning to achieve $O(N \log N)$ algorithmic complexity.

### Parallelization & Hardware Acceleration
* **Kokkos Integration:** Direct $O(N^2)$ solver implemented with the Kokkos framework, utilizing multidimensional range policies and atomic operations for parallel execution.
* **Hybrid Parallelism:** Support for shared-memory parallelization via OpenMP and distributed-memory parallelization via MPI collectives.
* **Codebase Stack:** Built using modern C++ with templates and the Eigen3 library for linear algebra operations.

### Data Output & Analysis
* **File Output (H5hut):** File generation using the H5hut library for collective MPI-IO, exporting multi-timestep particle tracks into `.h5part` formats.
* **Data Analysis:** Jupyter Notebooks and R scripts for generating runtime benchmarks, tracking energy conservation, and recording error metrics.

## Dependencies
Building the project requires the following dependencies:
* **CMake**
* **Eigen3**
* **Kokkos Core**
* **H5hut** (including HDF5)
* **OpenMP**
* **MPI** (e.g., OpenMPI)

## Project Note

This repository contains a public release of a collaborative university project developed together with [github.com/apietak](https://github.com/apietak).
