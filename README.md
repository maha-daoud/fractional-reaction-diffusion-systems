# Fractional Reaction–Diffusion Systems

A MATLAB implementation of two-component reaction–diffusion systems involving the integral Dirichlet fractional Laplacian. The reaction terms, source terms, initial conditions, diffusion coefficients, fractional orders and time-discretization parameters can be modified independently.

The implementation is based on the original numerical work of Maha Daoud for the article cited below, reorganized and generalized for reusable numerical experiments.

## Mathematical Model

Let the domain be the unit disk. We consider

```math
\begin{cases}
\partial_t u+d_1(-\Delta)^{s_1}u=F(u,v)+f(t,x), \\
\partial_t v+d_2(-\Delta)^{s_2}v=G(u,v)+g(t,x),
\end{cases}
\qquad (t,x)\in(0,T)\times\Omega.
```

For each fractional order between zero and one, homogeneous exterior Dirichlet conditions are imposed by extending the finite element functions by zero outside the domain. The local case (order equal to one) uses the classical Dirichlet stiffness matrix.

## Numerical Method

- P1 finite elements on a two-dimensional triangular mesh of the disk.
- Integral fractional stiffness matrices using singular quadrature routines from Acosta, Bersetche and Borthagaray (ABB).
- Consistent mass matrix and numerical integration of the nonlinear reactions evaluated at quadrature points.
- Crank–Nicolson time discretization.
- Fixed-point iterations or damped Newton iterations with a finite-difference Jacobian.

With load vectors B1 and B2 representing the reaction and source terms, the first fully discrete equation is

```math
\left(M+\frac{\Delta t}{2}d_1 A_{s_1}\right) U^{n+1}
=\left(M-\frac{\Delta t}{2}d_1 A_{s_1}\right)U^n
+\frac{\Delta t}{2}\left[B_1(t_n,U^n,V^n)+B_1(t_{n+1},U^{n+1},V^{n+1})\right].
```

The second equation is analogous. When both orders coincide, the fractional stiffness matrix is assembled only once.

## Requirements


For the fractional stiffness assembly, obtain the original ABB quadrature files from the authors' [repository](https://github.com/fbersetche/A-short-FE-implementation-for-a-2d-homogeneous-Dirichlet-problem-of-a-Fractional-Laplacian). Place these five files in `external/abb/`:

- `data.mat`
- `triangle_quad.m`
- `edge_quad.m`
- `vertex_quad.m`
- `comp_quad.m`

These external files are not included in the public archive. No extra quadrature files are required for a purely local problem.

## Running the Code

Set the MATLAB Current Folder to the extracted project directory, then run

```matlab
main
```

The default example is a manufactured polynomial reaction-diffusion system, with a coarse mesh and a short final time for a quick test.

### Exponential Reaction–Diffusion System

To run the exponential example directly in the MATLAB Command Window:

```matlab
cfg = parameters('exponential');
cfg.s1 = 0.75;
cfg.s2 = 0.75;
cfg.d1 = 1;
cfg.d2 = 2;
cfg.beta = 3;
cfg.h = 1/4;
cfg.dt = 0.01;
cfg.tf = 0.5;
cfg = problem_definition(cfg);
solution = solve_system(cfg);
plot_results(solution,cfg);
```

In this example,

```math
F(u,v)=-u\exp(v^\beta),\qquad
G(u,v)=u\exp(v^\beta),\qquad f=g=0.
```

The initial data are

```math
u_0(x)=(1-|x|^2)^{s_1},\qquad
v_0(x)=\tfrac12(1-|x|^2)^{s_2},\qquad x\in\Omega.
```

These demonstration parameters differ from those used in the long-time numerical experiments reported in the article, which were performed on the IECL computing cluster and required several days of computation.

### Custom Systems

The model is not restricted to the exponential reaction. For example, the following implements a simple mass-transfer reaction:

```matlab
cfg = parameters('custom');
cfg.s1 = 0.6;
cfg.s2 = 0.8;
cfg.d1 = 1;
cfg.d2 = 2;
cfg.F = @(u,v) -u.*v.^2;
cfg.G = @(u,v)  u.*v.^2;
cfg.f = @(t,x,y) zeros(size(x));
cfg.g = @(t,x,y) zeros(size(x));
cfg.u0 = @(x,y) max(0,1-x.^2-y.^2).^cfg.s1;
cfg.v0 = @(x,y) 0.5*max(0,1-x.^2-y.^2).^cfg.s2;
solution = solve_system(cfg);
plot_results(solution,cfg);
```

Use elementwise MATLAB operators in these functions. For the built-in examples, call `problem_definition(cfg)` after changing the orders, diffusion coefficients or exponent, since these quantities enter the stored function handles. For a manually customized example, do not call it after assigning the custom functions.

To select Newton's method, set `cfg.solver = 'newton'`. If nonlinear convergence fails, reduce the time step or change the solver.

## Numerical Validation

The manufactured examples use

```math
u(t,x)=e^{-t}(1-|x|^2)^{s_1},\qquad
v(t,x)=2e^{-t}(1-|x|^2)^{s_2}.
```

The source terms are constructed accordingly using the known fractional Laplacian of these power functions on the disk.

To run basic verification checks:

```matlab
addpath('tests')
smoke_test
```

For a preliminary spatial convergence study, run

```matlab
convergence_test
```

The study estimates rates from the prescribed target mesh sizes; it is not a certified convergence estimate. Temporal, nonlinear, quadrature and polygonal-geometry errors can affect the observed rates.

The reformulated assembly and fixed-point algorithm have been independently checked using a Python transcription on coarse meshes. See `VALIDATION.md` for the limited checks performed. 

## Output

The solver stores the mesh, nodal approximations, output times and discrete infinity-norm history. By default, the `results/` directory contains:

- `solution.mat`
- `norm_history.csv`
- `final_surfaces.png`
- `norm_history.png`


## References

**M. Daoud, E.-H. Laamri and A. Baalal.**  
[A class of fractional parabolic reaction-diffusion systems with control of total mass: Theory and numerics](https://doi.org/10.1007/s11868-023-00576-w).  
*Journal of Pseudo-Differential Operators and Applications*, 2024.

**G. Acosta, F. M. Bersetche and J. P. Borthagaray.**  
[A short FE implementation for a 2D homogeneous Dirichlet problem of a fractional Laplacian](https://doi.org/10.1016/j.camwa.2017.05.026).  
*Computers & Mathematics with Applications*, 74(4), 784–816, 2017.

**B. Dyda.**  
[Fractional calculus for power functions and eigenvalues of the fractional Laplacian](https://doi.org/10.2478/s13540-012-0038-8).  
*Fractional Calculus and Applied Analysis*, 15(4), 536–555, 2012.

**M. Daoud and E.-H. Laamri.**  
[Fractional Laplacians: A Short Survey](https://doi.org/10.3934/dcdss.2021027).  
*Discrete and Continuous Dynamical Systems – S*, 15(1), 95–116, 2022.

## Author

**Maha Daoud**

[Personal Website](https://sites.google.com/view/mahadaoud/) | [Simulation Gallery](https://sites.google.com/view/mahadaoud/simulation-gallery)
