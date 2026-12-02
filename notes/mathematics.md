# Mathematical specification and derivations

## Baseline and depth problem

For dimension d=1 or 2, solve u_t=kappa Delta u on Omega=(0,1)^d, t>0,
with homogeneous Dirichlet data on every boundary and kappa=1. Coordinates,
time and temperature are nondimensional. The temperature is an excess above
the fixed wall temperature, not an unspecified Celsius measurement.

The smooth initial datum is the product of sin(pi x_j). The exact solution is
exp(-d kappa pi^2 t) times that product. It satisfies boundary compatibility.
The reference horizon is T=0.05. Quantities of interest include discrete L2
and maximum nodal error, energy, extrema and cost at a fixed error threshold.

The nonsmooth pulse is 1 inside a disk of radius 0.12 centred at (0.5,0.5),
and zero elsewhere. It satisfies the wall conditions and has an interior jump.
Its evolution is used for smoothing and energy/extrema diagnostics, not for
claiming smooth-solution convergence order. A separate nonnegative single-node
spike deliberately stresses CN at a large step. That grid-dependent spike
is a finite-grid failure diagnostic, not a mesh-refinement family.

For differences of two solutions, integration by parts gives
d/dt (1/2 integral u^2) = -kappa integral |grad u|^2 <=0.
Homogeneous Dirichlet data and positive diffusivity yield uniqueness by this
energy identity. The standard heat equation is well posed for square-integrable
initial data, including the pulse, with instantaneous interior smoothing for t>0.

## Spatial stencil and boundaries

Use N subintervals in each direction, h=1/N. In 1D,
(A_h U)_i=kappa (U_(i-1)-2U_i+U_(i+1))/h^2.
In 2D add the same second difference in the y coordinate. Values outside the
interior array are the imposed zero boundary values, not periodic neighbours.

With D=tridiag(1,-2,1), the 2D matrix is
A_h=(kappa/h^2)(D tensor I + I tensor D).
The array uses indexing='ij' and C-order flattening. Dirichlet unknowns are
eliminated. A_h is symmetric negative definite. Indeed its quadratic form is
minus the weighted sum of squared nearest-neighbour differences, including
differences to the zero boundary. A zero quadratic form would require a constant
field connected to a zero wall, hence the zero field.

There are (N-1)^d interior degrees of freedom. For smooth data the centred
stencil has spatial truncation error O(h^2). This statement does not assert
second-order convergence at t=0 for a discontinuous datum.

## Derive the two time schemes

The semidiscrete problem is U'=A_h U+F(t).

Forward Euler gives FTCS:
U^(n+1)=U^n+dt A_h U^n+dt F(t_n).
In 2D, with r=kappa dt/h^2, the unforced update has central weight 1-4r
and four neighbour weights r. The 1D central weight is 1-2r.

Trapezoidal time integration gives Crank–Nicolson:
(I-dt A_h/2)U^(n+1)=(I+dt A_h/2)U^n+dt(F^n+F^(n+1))/2.
Both schemes are one-step methods and require no multistep start-up.
Initial values are evaluated at interior nodes. Time is partitioned uniformly:
dt=T/M with integer M, so there is no endpoint step adjustment.

For a smooth solution, FTCS has O(dt+h^2) global error, while CN has
O(dt^2+h^2). These statements require stability and sufficient regularity.

## Stability, sign and extrema are different questions

The Dirichlet eigenvectors are products of sin(p_j pi i_j/N). The eigenvalues are
lambda_p=-(4 kappa/h^2) sum_j sin^2(p_j pi/(2N)).
This is a finite-matrix analysis for the actual bounded-domain operator.

For z=|lambda_p|dt, amplification factors are g_FE=1-z and
g_CN=(1-z/2)/(1+z/2). FTCS requires z<=2 for all resolved modes.
On the uniform equal-spacing grid:

- sufficient mesh-independent FTCS limit: r<=1/(2d);
- exact finite-grid limit: r<=1/[2d cos^2(pi/(2N))];
- in 2D with unequal spacings: kappa dt(1/hx^2+1/hy^2)<=1/2 is sufficient.

Thus the 1D r<=1/2 limit becomes r<=1/4 in 2D. The finite-grid spectral
limit is slightly larger; the sufficient nonnegative-weight condition remains
r<=1/(2d). High-frequency modes expose the instability boundary. The smooth
lowest mode alone can continue to decay above the global stability threshold.

Since A_h is symmetric negative definite, CN has |g|<1 for finite dt>0.
It is unconditionally contractive in the discrete L2 energy norm. Its exact
discrete identity is
E_(n+1)-E_n = dt h^d W^T A_h W <=0,
where W=(U^(n+1)+U^n)/2 and E=1/2 h^d U^T U, for the unforced problem.
However, g_CN<0 when z>2 and tends to -1 as z tends to infinity. Rapid
spatial modes can alternate sign and decay much more slowly than in the PDE.

A negative modal factor is not by itself a proof of negative temperatures:
the reconstructed sum of modes matters. The nonnegative spike experiment
directly demonstrates a negative nodal temperature, while its energy decays.
CN's sufficient positivity condition is r<=1/d: the right matrix then has
nonnegative entries and the inverse of the left M-matrix is nonnegative.
This sufficient condition differs from the nonnegative-modal-factor condition
and is not claimed to be necessary. The pulse runs use r<=0.2, safely within
both methods' sufficient 2D positivity bounds.

Dirichlet walls exchange heat with the domain. Total heat is not conserved;
its decrease for the nonnegative pulse is physically consistent. Energy decay
and maximum-principle behaviour, rather than false mass conservation, are the
primary fidelity diagnostics.

## Separate spatial and temporal errors

Spatial study: N=8,16,32,64, T=0.05, initial sine product. FTCS uses
r=0.005/d before rounding the step count upward; CN uses M=1000.
The exact semidiscrete reference is exp(lambda_h T) times the sampled mode.
Its difference from the continuum exact solution is the pure spatial error.
The computed solution's difference from it is the temporal error. Every
reported spatial row checks temporal/spatial error <5%. On the finest mesh,
halving dt also checks that the measured total error hardly changes.

Temporal study: fix N=16 and manufacture u*(x,t)=exp(-t) phi(x), with
phi=x(1-x) in 1D and phi=x(1-x)y(1-y) in 2D. Use the analytic source
f=exp(-t)(-phi-kappa Delta phi), where Delta phi=-2 in 1D and
-2[x(1-x)+y(1-y)] in 2D. Central second differences reproduce these
quadratics exactly, so the spatial truncation error is zero apart from
round-off. This is a forced verification case, not the unforced baseline.
The source uses t_n for FTCS and the average of t_n and t_(n+1) for CN.
FTCS uses M=128,256,512,1024 and CN M=4,8,16,32, all at T=0.1.

Orders fit the finest three of four errors in log-log coordinates. L2 means
sqrt(h^d sum_i error_i^2); Linf means max_i |error_i|. No continuous L2 norm
or cell-average interpretation is claimed. The semidiscrete separation is
independent of the time-stepping implementation. A tiny matrix-exponential
test independently corroborates the CN implementation.

## Efficiency experiment

Use an unforced two-mode exact solution with initial profile
sin(pi x)sin(pi y)+0.25 sin(3pi x)sin(2pi y), and T=0.05.
The second mode reduces dependence on a single eigenmode but does not remove
the possibility of cancellation between spatial and temporal errors.

Candidates: N=8,16,24,32,48,64. FTCS takes r values 0.2,0.1,0.05
subject to integer step counts. CN takes M=8,16,32,64,128. For each
method select the fastest measured candidate with L2 error <=1e-3, then
<=1e-4. Both methods have the same error ceiling; their actual errors differ.

Each candidate has one warm-up and three timed solves; report the median and
retain all repetitions. Timing includes grid/initial setup, sparse assembly,
factorization and integration. It excludes analytical error evaluation, plots
and I/O. Sparse LU is reused across the steps within one CN run; a fresh
factorization is included in each repeated run. scipy.sparse.linalg.splu
with COLAMD ordering performs a direct solve, so no iterative tolerance is
present. FTCS uses the matrix-free stencil. Both have the same spatial operator.

The study measures these implementations and this finite candidate set. It
does not establish a universal winner or a globally optimal parameter pair.
Sub-millisecond results are especially sensitive to machine noise. Repeated
halving of h in 2D makes explicit work grow approximately like h^-4 for a
fixed time horizon at fixed r; sparse direct CN has factorization and memory
costs which this small-grid experiment does not exhaust.

## Limitations

No material interfaces, variable diffusivity, measured data, nonrectangular
geometry, nonlinear source or alternative wall conditions are modelled.
No ADI method is claimed: the chosen depth route uses a sparse direct solve.
The grid-dependent CN spike is a failure diagnostic, not a physical point
source with fixed integral mass. Cost conclusions are local to this benchmark.
