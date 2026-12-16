# Finite Elements

The goal is to implement a FEM solver in C from scratch and solve some problems.
This means that most of the functionality, including dense and sparse linear algebra, basic algorithms, mesh handling and FEM algorithms is implemented independently without relying on libraries for these purposes. With the exception of the Gmsh C API, which is used to read `.msh` files into a custom format.

# Features

- Dense and sparse linear algebra operations.
- Solve sparse linear equations.
- Mesh import using Gmsh.
- Assembly of the FEM system.
- Application of Dirichlet boundary conditions.

# Requirements and Build

## Requirements

- GCC
- GNU Make
- Gmsh with C API `gmshc.h`

## Build

Use `make` to build. Use `make test` to run all tests.

# Validation

All components of the FEM solver were tested in combination using the 2D Poisson problem with homogeneous Dirichlet boundary conditions on the unit square:
$$\begin{cases}\begin{align}-\Delta u & = f && \text{in }\Omega,\\u &=0 &&\text{on }\partial \Omega\end{align}\end{cases}$$
For simple test problem $f = 2\pi^2\sin(\pi x)\sin(\pi y)$ on the domain $\Omega = [0,1]\times [0,1]$, where the exact solution is known.

```
=======================================
  Poisson Equation on Square FEM TEST  
=======================================
 Mesh size:         Maximum error:
 0.200000             6.4654e-02
 0.100000             1.5710e-02
 0.050000             3.8338e-03
 0.025000             9.0083e-04
 0.012500             2.4156e-04
```

Run this and all other tests with `make test`.

# Futur Goals

- Support additional boundary conditions.
- Extend the support for more element types, including higher-order elements.
- Add performance benchmarks.
- Parallelization.

# Inspiration and References:
- Matrix representation using strides: https://ajcr.net/stride-guide-part-1/. A much more flexible approach than my original idea to represent matrices as multidimensional C arrays.
- Dense matrix operations: https://netlib.org/blas/. Inspiration for in-place matrix operations, which are sufficient for this project and well suited for programming in C.


