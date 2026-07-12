# Numerical Methods in MATLAB

Numerical solvers written from scratch for the Numerical Modelling & Engineering
Simulations module (University of Sussex, BEng Mechanical Engineering).

## Contents
| File | Purpose |
|---|---|
| `sprinklerNetworkSolver.m` | Nonlinear hydraulic pipe-network solver — linearised matrix iteration with Colebrook friction updates |
| `colebrook.m` | Iterative solver for the implicit Colebrook–White friction factor equation |
| `gaussPiv.m` | Gauss elimination with partial pivoting (with `swapRows.m` helper) |
| `Finalproblem1solution.m` – `problem4finalsolution.m` | Applied numerical problems: linear systems, ODE integration, curve fitting |

## Notes
Written to demonstrate the numerical linear algebra underlying FEA/CFD tools:
direct solution, iterative solution of nonlinear systems, and numerical stability
via pivoting. Part of my engineering portfolio: https://konstann.github.io
