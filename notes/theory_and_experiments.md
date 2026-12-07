# How the theory, experiments and intuition fit together

Companion to the revised 16-slide talking deck. These are preparation notes, not additional spoken material. Numerical observations below come from the existing `data/results.json` and `data/cn_spike.npz`; the presentation revision did not rerun or replace the saved timing benchmark.

## 1. What exactly is our project?

The core solves the **1D heat equation** with FTCS and Crank–Nicolson. The depth extension solves the **2D heat equation** on a square, with a five-point spatial stencil and a sparse direct CN solve. CN itself belongs to the core comparison; it is not the depth extension.

Both dimensions use constant diffusivity, uniform spatial grids and fixed zero-temperature Dirichlet walls. We prescribe initial conditions and exact reference solutions. This is verification of a numerical model, not calibration or validation using measured data.

The argument follows four questions:

| Question | Theory | Experiment | Talk slides |
|---|---|---|---|
| Does it converge? | Both methods have spatial order 2; FTCS time order 1, CN time order 2 for smooth solutions | Separated spatial and temporal refinement in 1D and 2D | 3–5 |
| Is it stable? | Every eigenmode must avoid amplification in magnitude | High and low modes on both sides of the FTCS limit; CN at the same steps | 6–8 |
| Does it preserve diffusion behaviour? | Energy dissipation and maximum principle are different properties | Small-step hot disk; large-step CN spike | 9–13 |
| Is it efficient enough? | Stability and accuracy constrain useful step sizes | Fastest tested candidate satisfying each common error ceiling | 14 |

## 2. What is CN's theoretical stability condition?

After spatial discretisation, the unforced problem is

\[
U'=A_hU.
\]

Our Dirichlet diffusion matrix is symmetric negative definite. It has an orthogonal basis of eigenvectors with eigenvalues \(\lambda<0\). Write an individual mode as \(a(t)v\). Its amplitude solves \(a'=\lambda a\), with exact one-step factor \(e^{\lambda\Delta t}=e^{-z}\), where \(z=|\lambda|\Delta t\geq0\).

The numerical factors are

\[
g_{\mathrm{FTCS}}=1-z,
\qquad
g_{\mathrm{CN}}=\frac{1-z/2}{1+z/2}.
\]

For FTCS, \(|g|\leq1\) requires \(z\leq2\) for **every** resolved eigenvalue. Let \(r=\kappa\Delta t/h^2\). On our grid with \(N\) intervals per coordinate and dimension \(d\),

\[
\lambda_{\boldsymbol p}=-\frac{4\kappa}{h^2}
\sum_{j=1}^d\sin^2\!\left(\frac{p_j\pi}{2N}\right),
\qquad
r\leq\frac{1}{2d\cos^2(\pi/(2N))}.
\]

This is the exact finite-grid FTCS contraction bound. The familiar sufficient bounds are \(r\leq1/2\) in 1D and \(r\leq1/4\) in 2D. At \(N=32\), the exact bounds are approximately 0.50121 and 0.25060, so our chosen values genuinely straddle them.

For CN,

\[
|1-z/2|\leq1+z/2\qquad(z\geq0).
\]

Thus \(|g_{\mathrm{CN}}|\leq1\) for every step size, strictly less than one for finite \(z>0\). **There is no CFL upper bound on the step size for discrete \(L^2\) stability of this linear diffusion problem.** Orthogonality matters: contraction of every mode gives contraction of every vector, and of the difference between two solutions. This is a stability guarantee, not an arbitrary-step accuracy or positivity guarantee.

## 3. Did we stress-test those predictions?

Yes, with distinct experiments serving distinct purposes. We did not search for a CN instability threshold, because the theory says none exists in this norm for this operator.

### Modal stability tests: 60 steps, N = 32

| Dimension | FTCS r below / above bound | Highest-mode norm after 60 steps, relative to initial norm | CN first-step factor above the FTCS bound: theory / measured |
|---|---|---|---|
| 1D | 0.49 / 0.51 | 0.06425 / 7.91857 | 0.0086958 / 0.0086958 |
| 2D | 0.24 / 0.26 | 0.004966 / 76.61552 | 0.0184030 / 0.0184030 |

Both low and high modes were run with both methods, at all four applicable dimension/step combinations. We compare the measured histories with \(|g|^n\). The largest absolute discrepancy across the saved histories is approximately \(4.4\times10^{-13}\). This is absolute agreement; once a predicted CN amplitude is extremely small, round-off prevents meaningful relative agreement.

The lowest mode still decays above the global FTCS limit. Stability must protect against **any** perturbation, including rapid grid-scale oscillations. A smooth test that excites only the lowest mode can therefore conceal instability. In 2D, diffusion acts in two directions, doubling the worst-case eigenvalue magnitude at the same grid spacing; this halves the sufficient explicit step.

### Stronger CN large-step test: nonnegative spike, r = 10

The 2D spike test uses \(N=32\), \(\Delta t=10/32^2\), and 12 CN steps. This is forty times the usual 2D FTCS stability bound. It still has decreasing energy, while the first minimum is **−0.8416067**. We stress CN's physical behaviour, rather than demonstrate a failure of its \(L^2\) stability.

We did **not** perform a systematic search for the sharp CN positivity threshold. The small-step pulse and large-step spike demonstrate success in one controlled regime and failure in another; they do not locate the first step size at which a negative value appears.

## 4. Why can CN remain stable and still oscillate?

Think of a mode as a pattern of alternating hot and cold deviations. Exact diffusion multiplies its amplitude by \(e^{-z}\), a positive factor that approaches zero for rapid modes or long time steps.

FTCS takes a straight-line step based on the current rate of cooling. If that step is too large, it overshoots zero so far that the next amplitude has greater magnitude: \(g<-1\).

CN's averaging avoids that growth, but for \(z>2\) its factor is negative. For very large \(z\), \(g\) approaches −1. The pattern then reverses sign each step with little damping, even though the physical mode should have almost disappeared. In standard terminology, CN is A-stable but not L-stable; the mode formula is the explanation that matters here.

A negative **modal** factor alone does not prove a negative **nodal temperature**, because a temperature field is a sum of modes. Our spike experiment supplies the direct nodal counterexample. It contains many high frequencies, whose numerical sign reversals combine to create negative values.

## 5. What does energy theory say?

For the unforced PDE with zero walls, integration by parts gives

\[
E(t)=\frac12\int_\Omega u^2\,dx,
\qquad
\frac{dE}{dt}=\kappa\int_\Omega u\Delta u\,dx
=-\kappa\int_\Omega|\nabla u|^2\,dx\leq0.
\]

The boundary term vanishes because \(u=0\). Steep temperature differences drive diffusion, and diffusion reduces those differences. This dissipates squared temperature.

Our discrete diagnostic is \(E_h^n=\tfrac12h^d(U^n)^TU^n\). For CN, let \(W=(U^{n+1}+U^n)/2\). Then

\[
\begin{aligned}
E_h^{n+1}-E_h^n
&=h^dW^T(U^{n+1}-U^n)\\
&=\Delta t\,h^dW^TA_hW\leq0.
\end{aligned}
\]

There is **no step-size restriction** in this identity. For FTCS, the modal contraction condition gives the energy-decay guarantee. The identity concerns the unforced problem; our separately forced time-refinement test need not obey the same unforced energy law.

Energy here means an \(L^2\) functional, **not physical total heat**. In the dimensionless constant-capacity model, heat content is proportional to

\[
H(t)=\int_\Omega u\,dx,
\qquad H'(t)=\kappa\int_{\partial\Omega}\partial_nu\,ds.
\]

Our colder walls allow heat to leave. There is no conservation claim for these Dirichlet boundaries.

## 6. What does theory say about extrema and positivity?

The heat maximum principle gives \(0\leq u(x,t)\leq1\) when the initial data lie in \([0,1]\) and the walls are zero. Locally, a smooth interior peak has \(\Delta u\leq0\), so it cannot heat itself further; an interior valley has \(\Delta u\geq0\), so it cannot deepen itself. This is the intuition, with the maximum principle supplying the rigorous statement.

For FTCS in \(d\) dimensions,

\[
U_i^{n+1}=(1-2dr)U_i^n+r\sum_{\text{2d neighbours}}U_j^n.
\]

If \(r\leq1/(2d)\), all weights are nonnegative and sum to one, including known zero boundary neighbours. A weighted average preserves the range of its inputs.

CN needs a separate argument. Write \(B=I-\Delta tA_h/2\), \(C=I+\Delta tA_h/2\), so the update matrix is \(P=B^{-1}C\).

- \(B\) is a strictly diagonally dominant M-matrix, hence \(B^{-1}\) is entrywise nonnegative.
- The central entry of \(C\) is \(1-dr\); its neighbour entries are \(r/2\). Therefore \(C\geq0\) entrywise when \(r\leq1/d\).
- Hence \(P\geq0\) under that condition. Also \(A_h\mathbf1\leq0\), so \(B\mathbf1-C\mathbf1=-\Delta tA_h\mathbf1\geq0\), implying \(P\mathbf1\leq\mathbf1\).
- Consequently \(0\leq U\leq\mathbf1\) implies \(0\leq PU\leq\mathbf1\).

Thus **\(r\leq1\) in 1D and \(r\leq1/2\) in 2D are sufficient CN positivity and maximum-bound conditions**. They are not claimed necessary. Exceeding them removes this guarantee; it does not mean every run immediately becomes negative. Positivity of matrix entries is also different from nonnegativity of every eigenvalue: do not confuse this condition with \(g_{\mathrm{CN}}\geq0\).

## 7. What did the physical-behaviour experiments show?

| Test | Parameter choice | Energy | Extrema | Interpretation |
|---|---|---|---|---|
| 2D disk, FTCS and CN | N=48, 346 steps to T=0.03, r≈0.19977 | Both decrease throughout | Both remain in [0,1]; final maxima ≈0.10952 and 0.10979 | Consistent with the sufficient bounds and diffusion behaviour |
| 2D spike, CN | N=32, r=10, 12 steps | First step: 75.15% of initial energy; step 12: 10.58% | First minimum −0.84161 | Direct failure of positivity despite contraction |

The disk's recorded minima include the zero boundary, so they equal zero. Its heat content decreases as heat escapes. Nearly overlapping FTCS and CN curves at a small step are consistent with both approximating the same solution; they do not establish that the methods behave identically at arbitrary steps.

Why does the spike not contradict energy decay? A number can cross from +1 to −0.84 while its square falls from 1 to roughly 0.71. The actual field contains many nodes, but the same distinction applies: **squares measure size and discard sign**. A smaller sum of squares does not imply nonnegative entries.

## 8. Does empirical agreement verify the theory?

Use the phrase **“the observations agree with the theoretical prediction and verify the implementation on these tests.”** Avoid “our experiments prove unconditional stability.”

The spectral argument and energy identity establish general guarantees under stated assumptions. A finite set of successful runs cannot establish a statement covering every grid, step size and initial condition. Our experiments can reveal coding errors, demonstrate the predicted mechanisms, and check numerical agreement with independent formulas.

There is an important asymmetry: one genuine counterexample is enough to reject a universal claim. The negative spike result disproves “CN always preserves nonnegative temperatures,” even though successful pulse runs could never prove that claim.

These tests are numerical verification. Validation against real-world heat measurements would be a separate task, requiring evidence about whether the chosen PDE, diffusivity and boundary conditions represent the physical object.
