# Couette Flow: RK2 vs. BDF2 Time Marching in MATLAB

This MATLAB package compares two second-order finite-difference time-marching
methods for start-up incompressible Couette flow:

1. explicit two-stage Runge-Kutta (Heun/SSPRK2);
2. implicit second-order backward differentiation formula (BDF2).

Both solutions advance to the same physical time and are checked against the
exact transient series. The analytical steady profile, `u/Ue = y/D`, is also
included.

## Live Interactive Simulation

[Launch Live Couette Flow Simulation](https://swamykevin.github.io/Couette-Flow-Explicit-Implicit/)

Run the explicit RK2 and implicit BDF2 numerical solvers directly in your browser without installing MATLAB.

## Physical and book basis

The Couette-flow model, nondimensionalization, initial condition, boundary
conditions, 21-point default grid, and Thomas algorithm follow:

> John D. Anderson, Jr., *Computational Fluid Dynamics: The Basics with
> Applications*, Chapter 9, Sections 9.2-9.3 and Appendix A.

Anderson applies Crank-Nicolson in the worked Couette-flow example. This package
retains the same physical problem but replaces that time integrator with RK2 and
BDF2 to provide an explicit-versus-implicit comparison in which both schemes are
second-order accurate in time.

## Governing equation

For two parallel plates separated by distance `D`, the lower plate is stationary
and the upper plate moves at speed `Ue`. Under the Couette-flow assumptions,

```text
u = u(y,t),       v = 0,       dp/dx = 0,
```

the dimensional x-momentum equation reduces to

```text
rho du/dt = mu d2u/dy2.
```

Using

```text
u* = u/Ue,   y* = y/D,   t* = t/(D/Ue),   Re_D = rho Ue D/mu,
```

and dropping the stars gives

```text
du/dt = (1/Re_D) d2u/dy2,       0 <= y <= 1.
```

The conditions are

```text
u(0,t) = 0,
u(1,t) = 1,
u(y,0) = 0 for 0 <= y < 1.
```

The exact steady solution is `u(y) = y`.

## Diffusion number

Both solvers use

```text
E = dt/(Re_D dy^2).
```

## Explicit RK2

The code uses Heun's two-stage method, also called SSPRK2:

```text
u(1)    = u^n + dt L(u^n),
u^(n+1) = 0.5u^n + 0.5[u(1) + dt L(u(1))],
```

where

```text
L(u) = (1/Re_D) d2u/dy2.
```

With the centered second derivative used here, the RK2 stability condition is

```text
E <= 1/2.
```

RK2 is second-order accurate in time and does not require a matrix solution, but
it needs two spatial-operator evaluations per time step.

## Implicit BDF2

For all steps after start-up,

```text
(3u_j^(n+1) - 4u_j^n + u_j^(n-1))/(2dt)
    = (1/Re_D) d2u_j^(n+1)/dy2.
```

Using centered spatial differences gives

```text
-2E u_(j-1)^(n+1) + (3+4E)u_j^(n+1) - 2E u_(j+1)^(n+1)
    = 4u_j^n - u_j^(n-1).
```

This is a tridiagonal system and is solved in `O(N)` operations with the included
Thomas algorithm.

BDF2 needs `u^n` and `u^(n-1)`. Because only the initial field is known at the
beginning, the first time step is generated with implicit Backward Euler:

```text
-E u_(j-1)^1 + (1+2E)u_j^1 - E u_(j+1)^1 = u_j^0.
```

BDF2 is second-order accurate after start-up and is unconditionally stable for
this linear diffusion problem. A large time step can nevertheless reduce
transient accuracy.

## Default comparison

| Parameter | Value |
|---|---:|
| `Re_D` | 5000 |
| Grid intervals, `N` | 20 |
| Grid points, `N+1` | 21 |
| Final nondimensional time | 3000 |
| RK2 `E` | 0.40 |
| BDF2 `E` | 5.00 |

The default values give `dt_RK2 = 5` and `dt_BDF2 = 62.5`. Therefore, RK2 takes
600 steps and BDF2 takes 48 steps to reach the same final time.

## Run

Open MATLAB in the repository directory and execute:

```matlab
comparison = run_couette_comparison;
```

The command window reports each method's time step, number of steps, runtime,
and infinity-norm error relative to the exact transient solution.

Two 300-dpi figures are written to `results/`:

- `couette_transient_profiles.png`
- `couette_method_comparison.png`

Change the Reynolds number, grid, final time, or diffusion numbers in the
configuration block at the top of `run_couette_comparison.m`.

## Tests

Run:

```matlab
results = runtests('tests');
table(results)
```

The tests check:

- both wall boundary conditions;
- agreement with the exact transient solution;
- correct Backward-Euler initialization of BDF2;
- enforcement of the RK2 diffusion stability limit;
- the Thomas tridiagonal solver.

## Repository structure

```text
CouetteFlow-TimeMarching-MATLAB/
|-- run_couette_comparison.m
|-- README.md
|-- LICENSE
|-- .gitignore
|-- src/
|   |-- solve_couette_rk2.m
|   |-- solve_couette_bdf2.m
|   |-- thomas_tridiagonal.m
|   `-- couette_exact_transient.m
`-- tests/
    `-- test_couette_solvers.m
```

## Interpretation

- Both methods are second-order accurate in time.
- RK2 has a low per-stage cost but remains restricted to `E <= 0.5`.
- BDF2 solves a tridiagonal system but can use a substantially larger time step.
- Stability does not guarantee time accuracy; BDF2 still requires a suitable
  `dt` when the transient development is important.

## License

MIT License. See `LICENSE`.
