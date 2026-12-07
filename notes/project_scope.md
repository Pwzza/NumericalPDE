# Deciding the scope of Project 3

**Planning note for discussion.** The working choice is the heat equation with FTCS and Crank–Nicolson (CN), following the existing code. The presentation scope is still open.

## What the stars mean

Choose **one** core direction. The pack offers heat, wave and periodic advection, or a justified proposal of your own. The wave and advection tasks do not carry over to heat.

- **★ Core** asks whether two schemes solve the chosen problem reliably. Every project needs a verified core.
- **★★ Depth** adds a substantial question with its own analysis and evidence. One well-tested extension is enough to pursue this route.
- **★★★ Open** allows more original extensions. It is optional and still needs a verified baseline.

The stars describe scope. Dimension B, which covers depth and novelty, is worth **15%**. A core project can reach the top of Dimensions A and C. Protect the time needed to explain and verify the core.

## ★ What the heat project must establish

The heat-specific instructions on page 1 of the pack and the general evidence requirements on pages 2–3 of the brief apply together. The following table describes the whole project. The talk can select its clearest evidence.

| Question | What to cover |
|---|---|
| What should the solution do? | Specify the domain, time horizon, units, diffusivity, compatible initial and boundary data, and quantity of interest. Give an exact reference. Explain decay and the bounds expected for nonnegative data. |
| How do the schemes approximate it? | Derive FTCS and **one** of backward Euler or CN. Justify the choice, stencil, initialisation and boundary treatment. Both current methods are one-step. Explain the implicit solve, library options and numerical accuracy checks. |
| How accurate are they? | Report grid-weighted $L^2$ and maximum nodal errors. Estimate spatial and temporal orders separately. Show how the other error is controlled in each study. Refining both together without this check is insufficient. |
| What keeps errors bounded? | Choose an analysis that fits the actual grid and boundaries. Derive the FTCS restriction over all modes, distinguish the finite-grid limit, and explain the implicit method's stability. Record the assumptions on the Problem Definition Sheet, item 5. |
| Could the test expose failure? | Include a smooth reference and a deliberate stress test. Probe both sides of the FTCS limit with a high mode. Show why the smooth sine alone can miss growth. Say what observation would contradict the prediction. |
| Does the result behave like diffusion? | Measure modal decay, positivity or extrema, and oscillation. For CN explain how a high mode can alternate sign while remaining bounded. Use signed values or extrema alongside norms. |
| What does useful accuracy cost? | Compare measured costs for the same problem, final time, error norm and tolerance. State what the timing includes. The methods may use different grids and step counts. |
| How far can we trust the conclusion? | Give limitations, reproducible parameters, checks and a one-command run. Identify what the team derived, implemented and delegated to libraries. |

### A compact mathematical argument for our choice

Start with a rod on $0<x<1$, zero temperature at both ends and constant $\kappa>0$. Our code takes $\kappa=1$ in dimensionless units.

$$
u_t=\kappa u_{xx},\qquad u(x,0)=\sin(\pi x),\qquad
u(x,t)=e^{-\kappa\pi^2t}\sin(\pi x).
$$

The exact solution makes a good **accuracy** test. It excites only the slowest sine mode, so add the fastest grid mode for **stability**. For **positivity**, start with a nonnegative profile. A signed high mode by itself cannot test preservation of nonnegative temperatures.

Use the centred Dirichlet matrix $A_h$ in $U'=A_hU$. Its orthogonal sine modes respect the zero walls. For an eigenvalue $\lambda<0$, write $z=-\lambda\Delta t>0$. Compare one step on that mode.

| Exact evolution of the discrete spatial mode | FTCS | CN |
|---|---|---|
| $e^{-z}$ | $1-z$ | $(1-z/2)/(1+z/2)$ |

This one comparison explains both failures.

1. **FTCS can grow.** Requiring every multiplier to have magnitude at most one gives the uniform 1D bound $r=\kappa\Delta t/h^2\leq1/2$. With $N$ **subintervals** in our code, the exact finite-grid bound is $1/[2\cos^2(\pi/(2N))]$. The pack counts interior nodes instead. For our $N=32$, the limit is about $0.50121$, so $0.49$ and $0.51$ genuinely straddle it.
2. **CN can damp too slowly.** Its multiplier stays inside the unit circle but tends to $-1$ for large $z$, while exact diffusion tends to zero. A signed modal coefficient shows alternation. A negative nodal minimum from nonnegative initial data separately demonstrates loss of positivity.

## ★★ Which extension is worth presenting?

The implicit comparison, high-mode test, nonsmooth example and listed diagnostics already belong to the core. Repeating them alone does not earn depth.

| Possible route from the pack | Additional question and evidence | Position in this project |
|---|---|---|
| **2D heat with a sparse direct solve or ADI** | Does the 1D analysis predict what changes on a plate? Derive the five-point operator, explain the solve, verify the new limit and check both orders against independent references. | **Recommended.** The sparse direct route and its tests already exist. ADI is optional. |
| Systematic sweep in $r$ | For a fixed spike, when does the first-step minimum fall below a declared tolerance? Bracket the crossing, refine the sweep and check grid sensitivity. Limit the claim to this datum and test. | A focused alternative if you prefer 1D. The existing pairs of stability runs and one large-step spike do not locate this threshold. |
| Variable diffusivity | Specify the physical operator, discretise it consistently, revisit the stability argument and verify against a suitable reference. | New model and tests. |
| Higher-order spatial scheme | Derive the interior stencil and boundary closure, then demonstrate improved spatial order with time error controlled. | New method and tests. |

### What 2D adds

Keep the same two time integrators. On the unit square with zero walls, the exact smooth solution is $e^{-2\kappa\pi^2t}\sin(\pi x)\sin(\pi y)$. The two directional eigenvalues add. With equal spacing, the mesh-independent FTCS limit tightens from $1/2$ to $1/4$. The unknown count grows from $N-1$ to $(N-1)^2$. CN now solves a sparse system whose factorisation can be reused at fixed step size. These changes motivate measuring cost.

## What we already have

These are saved results, reviewed without rerunning the experiments. See the [evidence tables](evidence.md), [mathematical notes](mathematics.md), [experiment definitions](../heat/experiments.py) and [saved measurements](../data/results.json).

| Evidence | Finding | Interpretation |
|---|---|---|
| Separate refinement in 1D and 2D | Both schemes give spatial order about 2. Time orders are about 1 for FTCS and 2 for CN. | The spatial study checks time contamination against exact semidiscrete evolution. The time study uses a **forced** quadratic-in-space solution for which the stencil is exact. |
| 1D FTCS, $r=0.51$, 60 steps | The lowest mode retains about $0.74$ of its initial norm. The highest grows to $7.92$ times its initial norm. | The same grid and step can make the smooth test look safe while another mode grows. |
| 2D FTCS, $r=0.24$ and $0.26$ | The highest mode decays below the limit and grows above it. | This independently tests the change predicted by the second dimension. |
| 2D disk and spike | The small-step disk smooths. For the nonnegative spike at $r=10$, CN gives a first minimum of $-0.842$ while discrete energy falls. | Energy decay alone cannot certify positivity. This single spike does not identify a universal threshold. |
| 2D two-mode timing | FTCS was faster at $L^2$ tolerance $10^{-3}$. CN was faster at $10^{-4}$. | These are the fastest tested candidates on one machine, including setup. The ranking can depend on target, grid choices and timing noise. |

**Coverage decision.** The saved extrema, spike and matched-cost experiments are 2D. With the 2D route, introduce the plate before presenting these results and label their dimension. A short 1D signed trace and minimum would make the baseline easier to defend independently. If dropping 2D entirely, add 1D fidelity and matched-cost evidence. The brief requires a matched comparison for the project and does not explicitly require repeating it in each dimension.

## Suggested overall structure

**Central question — When can we trust a heat simulation, and which scheme reaches the accuracy we need at lower cost?**

These are sections, with no slide count fixed. The optional timing assumes the previous ten-minute format.

| Section | Argument to make | If 10 min |
|---|---|---:|
| 1. What heat should do | Establish the rod, exact sine decay and nonnegative-data bounds. Define what would count as failure. | 1 min |
| 2. Two ways to advance the same grid | Derive the updates from one spatial matrix. Use a single mode to predict growth, decay and sign changes. | 2 min |
| 3. Test the 1D predictions | Show separate orders and the low/high contrast across the FTCS limit. Explain the purpose of each initial condition. | 2 min |
| 4. Move from rod to plate | Explain the added neighbours, tighter bound and sparse solve. Verify the 2D predictions in a compact comparison. | 2 min |
| 5. Can a stable answer be physically wrong? | Pair the CN spike minimum or signed centre trace with falling energy. Use the small-step pulse as a control. | 1.5 min |
| 6. Choose a scheme | Compare costs at both tolerances. Give a conditional recommendation, one limitation and the reproduction route. | 1.5 min |

**Keep in the report or backup material** the full derivations, boundary rows, well-posedness argument, exact finite-grid algebra, forcing derivation, all meshes and norms, solver settings, timing protocol, test details and audit evidence. Show enough of each argument in the talk to explain why its experiment is meaningful.

## Project obligations outside the talk

- Week 10 covers the definition sheet, analysis pathway, roles, repository and reference. The extra question memo applies to the authentic-situation route.
- Week 11 covers two working schemes, sanity checks and a stability or fidelity experiment. Week 12 covers separate refinement, diagnostics, draft claims and peer review. Week 13 covers the presentation, viva preparation and clean reproduction.
- Submit the report PDF with AI claim audit and individual contribution statements, code archive with README and run instructions, and slides PDF. The brief gives Monday of Week 15 at 23:59 for common submission.
- Record independent checks of material AI-assisted claims. Each member should be ready to explain the model, one scheme, one verification result and one limitation. The existing reproduction command is `python run_all.py` from the repository root after installing dependencies.

## Decisions before drafting

1. Keep the existing 2D depth route, pursue a 1D threshold study, or concentrate on core only?
2. Lead with the contrast between smooth and high modes, or open with the negative CN spike and return to explain it? The proposed order builds from the rod. The spike gives a stronger opening if the plate stays.
3. Decide how much derivation belongs in the talk once the emphasis is fixed.

Next comes a slide-by-slide Markdown prototype. The LaTeX template and PDF build wait for approval of that prototype.

## Course sources

- [Problem Pack](../../Materials/Project%203%20PDE%20IBVP%20Learning%20Materials-20261125/01_Project_Brief/problem_pack.pdf) — heat on p. 1, depth on p. 2, required evidence on p. 3.
- [Project 3 Brief](../../Materials/Project%203%20PDE%20IBVP%20Learning%20Materials-20261125/01_Project_Brief/Project_3_Brief.pdf) — scope and assessment on pp. 1 and 4, implementation and evidence on pp. 2–3, submission on p. 3.
- [Problem Definition Sheet](../../Materials/Project%203%20PDE%20IBVP%20Learning%20Materials-20261125/01_Project_Brief/problem_definition_sheet.pdf) — assumptions, planned tests and extension after core verification.
