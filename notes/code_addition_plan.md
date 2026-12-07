# Code additions and experiments for the final report

The [21-slide progress presentation](../slides/slide_draft.md) asks why FTCS can look stable at $r=0.51$. The report will answer that question on the rod, compare FTCS, BTCS and CN, and extend the tests to the plate. The complete timing study belongs in the report. This file records the approved implementation plan. See [computed evidence](evidence.md) for the measurements and verification results.

## Evidence at the start of the revision

| Evidence | Status |
|---|---|
| Rod and plate FTCS and CN solvers, separate convergence studies in two norms | Available in `heat/solver.py`, `heat/experiments.py` and `data/results.json`. |
| Smooth versus highest mode at two ratios | Saved for $N=32$, 60 steps. The records give norm ratios. Their signed amplification factors come from formulas. |
| Worksheet grid with $N=100$, rectangular pulse, signed mode traces and convergence by wave number | New runs required. Slide predictions are analytical. |
| BTCS in either dimension | New method. Implement and verify before presenting its measurements. |
| Plate fields, refinement, selected stability and pulse tests | FTCS and CN evidence exists. Use the smooth fields and convergence curves for the brief presentation preview. |
| Cost | The saved search covers FTCS and CN on the plate only. Redo it for three methods and both dimensions under one timing protocol. |

## Notation and course sources

Follow **Lecture 5, slides 6–12**, **Lecture 6, slides 5 and 25**, and the **von Neumann Analysis Worksheet, p. 1**. Use $N$ intervals, $h=1/N$, $x_j=jh$, $N-1$ interior nodes, $U_j^n$ at $t_n=n\Delta t$, and $r=\kappa\Delta t/h^2$. Use $M=\operatorname{tridiag}(1,-2,1)$, $D_h=h^{-2}M$ and $L_h=\kappa D_h$. Use $\xi$ for the Fourier angle and $\theta_k=k\pi h$ for a sampled Dirichlet angle. The heat Problem Pack, p. 1, counts interior nodes with $N$. Its 99 corresponds to `Grid(100, dim=1)` here. Keep that conversion explicit in the written report.

The second von Neumann assumption motivates two separate questions. The boundary conditions select the admissible basis. Projection of the initial data onto that basis determines which coefficients start nonzero. The rod excludes the exact checkerboard angle $\pi$ but still admits growing modes at $r=0.51$.

## Part I. Code needed for the progress presentation

### 1. Add BTCS to the existing solver

In `heat/solver.py` keep the matrix-free FTCS path and current CN sparse solve. Add `BTCS` to the method validation, experiment loops, legends, tests and reporting. Both `Grid.matrix()` and `Grid.laplacian()` already include $\kappa$. Keep the initial interior samples and zero-wall elimination. Each method needs only $U^0$ to start.

For a known source $f_h$ the implicit steps are

$$
\begin{aligned}
(I-\Delta tL_h)U^{n+1}&=U^n+\Delta t f_h(t_{n+1}),\\
(I-\tfrac12\Delta tL_h)U^{n+1}
&=(I+\tfrac12\Delta tL_h)U^n+
\tfrac12\Delta t[f_h(t_n)+f_h(t_{n+1})].
\end{aligned}
$$

FTCS takes the source at $t_n$. Set the source to zero outside the manufactured time test. Factor each fixed left matrix once with SciPy `splu`, CSC storage and `permc_spec='COLAMD'`. Reuse the factor at every step. Keep the FTCS guard specific to FTCS. No new boundary API or third-party dependency is necessary.

Add a signed projection $a_k^n=(v^{(k)})^TU^n/[(v^{(k)})^Tv^{(k)}]$, $v_j^{(k)}=\sin(jk\pi h)$. Store $a_k^n$ itself, its magnitude, and the predicted signed history. The old reporting code takes absolute values for some macros, so use distinct names for signed and unsigned results.

### 2. Predict first, then run the deliberately weak control

In `heat/experiments.py` save a prediction record before the measurements. Show the smooth control first in the presentation. Keep the true order of the work clear in the report. Record the worksheet’s requested $h,\Delta t,r,G(\pi)$ alongside the actual finite-grid factor.

Use $\kappa=1$, $N=100$, $h=0.01$, 60 uniform steps. The two runs have $\Delta t=0.000049,0.000051$. Compare step numbers, with actual physical times labelled. Keep the saved $N=32$ run as an independent check. Never label its results as measurements on the worksheet grid.

| $r$ | $G(\pi)$ | $G(\theta_1)$ | $G(\theta_{99})$ | Predicted smooth norm ratio | Predicted highest norm ratio |
|---:|---:|---:|---:|---:|---:|
| 0.49 | −0.96 | 0.999516 | −0.959516 | 0.97140 | 0.08378 |
| 0.51 | −1.04 | 0.999497 | −1.039497 | 0.97025 | 10.21849 |

Run the following three initial conditions at each ratio.

1. **Original sine.** $U_j^0=\sin(\pi j/100)$. Save profiles and the lowest and highest projections. Both short runs should look smooth. In floating point, high-mode leakage can eventually grow.
2. **Highest sine.** $U_j^0=\sin(99\pi j/100)$. It vanishes at both ends. Compare signed projections directly to $G^n$ and norm ratios to $|G|^n$. Alternation occurs on both sides. Growth only above the bound is the prediction to challenge.
3. **Rectangular pulse.** Initialise one on nodes $40\le j\le60$ inclusive and zero elsewhere. Use integer indices to remove endpoint ambiguity. Its mode-99 coefficient is about $-0.018924$. Track that projection separately from the total norm. Save profiles at steps 0, 20 and 60. If useful for the figure, also show step 100 with its own label. The pulse mixes modes, so its total norm need not follow a single geometric progression.

Explicitly override the FTCS guard only for labelled failure tests. Record both changes requested by the worksheet, the changed initial data and the deliberate override. Check that the default still rejects the above-limit run. A resolved mode that grows below the limit or shrinks above it in the highest-mode test would contradict the prediction. Examine the actual $r$, projection, grid convention and boundary samples before interpreting discrepancies.

**Outputs.** `data/rod_predictions.json`, `data/rod_modes.csv` and `data/rod_profiles.npz`. Include both grid-weighted and maximum norm ratios. After these runs, use the measured $N=100$ values consistently across slides 07–12. Retain $N=32$ in the report for comparison.

### 3. Verify convergence in both norms for all three methods

Extend `refinement(dim)`. Use smooth exact data for formal rates. Keep the discontinuous pulse for the stress experiment, since its lack of initial smoothness can affect measured orders.

- **Space.** Use $T=0.05$, $N=8,16,32,64$ and the fundamental sine. Retain the existing small FTCS ratio $0.005/d$ in dimension $d$. Start BTCS with the same ratio and CN with the existing 1000 steps. Compare numerical error against the sampled PDE solution. Use the exact semidiscrete sine evolution to measure time contamination separately. Report the ratio of temporal to spatial components and repeat the finest grid with half the step. Aim below 5% contamination in both norms.
- **Time.** Fix $N=16$, $T=0.1$. Retain the manufactured solution $u_*=e^{-t}\phi$, $\phi=x(1-x)$ on the rod and $\phi=x(1-x)y(1-y)$ on the plate. Supply $f=e^{-t}(-\phi-\kappa\Delta\phi)$. Centred differences differentiate each quadratic coordinate exactly. Use 128, 256, 512 and 1024 steps for FTCS and BTCS and 4, 8, 16 and 32 for CN. Label this forced verification separately from the unforced cooling problem.
- **Report.** At each level record $\|e\|_{2,h}=(h^d\sum_j|e_j|^2)^{1/2}$ and $\|e\|_\infty=\max_j|e_j|$. Give adjacent rates and the log–log slope on the finest three levels. Expect space order 2 for all, time orders 1, 1 and 2 for FTCS, BTCS and CN. Extend the existing order checks to both norms. Display measured rates even if they differ from theory.

**Outputs.** Extend the existing spatial and temporal CSV files and generate the rod comparison for slide 13. Keep all raw levels for the report.

### 4. Make the FTCS mode figure answer two distinct questions

**Refinement at fixed physical mode.** For $k=1,4,8$ run FTCS on $N=32,64,128,256$ with $\kappa=1$, $r=0.25$ and $T=1/512$. These choices give whole step counts of 8, 32, 128 and 512. Compare with $e^{-\kappa(k\pi)^2T}\sin(k\pi x)$ in both norms. The short horizon keeps mode 8 measurable. Expect slope near two along this coupled path. This experiment supplements the separated studies. Keep $k$ fixed as $N$ changes.

**Amplification at fixed grid.** For each $k=1,\ldots,99$ advance one pure sine on $N=100$. Measure $a_k^1/a_k^0$ and overlay $1-4r\sin^2(k\pi h/2)$ at both ratios. Expect zero growing modes at 0.49 and precisely modes 92–99 at 0.51. Mark $k=1$, the first crossing and $k=99$. Save the maximum discrepancy. This directly checks the part of the spectrum the opening experiment missed.

**Outputs.** `data/ftcs_mode_refinement.csv` and `data/ftcs_spectrum.csv`. Use two panels for slide 14. If space is tight, move the maximum-norm curves to the report and retain both norms on slide 13.

### 5. Compare decay, extrema and oscillation on the rod

Use the same $N=100$, $\kappa=1$ and $r=0.49,0.51,10$ for FTCS, BTCS and CN. Include small, moderate and large steps for the two implicit methods in the report. Keep deliberately divergent FTCS demonstrations short and label the stopping step.

| Diagnostic | Initial data | What the figure must establish |
|---|---|---|
| Modal decay | Highest sine | Plot signed $a^n/a^0$, measured magnitude and exact semidiscrete $e^{\lambda_k n\Delta t}$. Compare to each method’s $G^n$. |
| Positivity and extrema | One at the centre node, zero elsewhere | Track wall-inclusive minimum, maximum and signed centre. Compare first-step values at each ratio. |
| Oscillation versus growth | Same two tests, with separate axes | Show the alternating CN trace beside its decreasing norm. Keep the growing FTCS trace on its own scale. |
| Smoothing of a jump | Same rectangular pulse as the opening test | In the report compare the three profiles at common physical times with extrema and energy. |

Use 12 steps for bounded histories, retain the 60-step FTCS boundary study separately, and limit extreme FTCS growth at $r=10$ to a few labelled steps. Only compare successive ratios before the signal hits roundoff. Check signed histories directly with mixed absolute and relative tolerances.

**Theory to include in the report.** With zero walls, BTCS has an entrywise nonnegative inverse by the discrete minimum principle. CN has a nonnegative update under the sufficient condition $r\le1/d$ because its left inverse is nonnegative and its right matrix then has nonnegative entries. FTCS uses nonnegative weights for $r\le1/(2d)$. Explain why energy decay alone cannot certify positivity. At $r=10$ predict a positive, strongly damped BTCS high mode and a slowly alternating CN mode. Test the negative spike value separately.

**Output.** `data/fidelity_1d.csv` and selected profiles. Show the sign of each factor, the minimum and the grid norm in the report.

### Figure checklist for the presentation

| Slides and figure | Source or change |
|---|---|
| 02–03, Figures 1–2 | Draw the exact cooling profiles and the two time rows of the three-point stencil. |
| 05, Figure 3 | Plot the signed Fourier factor and the band $[-1,1]$. Reuse the same axes for the later reveal. |
| 07, Figure 4 | Show smooth controls only. Use the new worksheet profiles once measured. |
| 08–10, Figures 5–7 | Draw admissible sines, enlarge the high-frequency end of the curve, then overlay the initial spectrum. |
| 11–12, Figures 8–9 | Compare the three initial profiles. Reveal the measured high-mode growth and pulse oscillations. |
| 13–14, Figures 10–11 | Add BTCS to separated convergence. Plot the two FTCS mode tests. |
| 15–17, Figures 12–14 | Compare modal decay magnitude, spike extrema and signed oscillation. Give each diagnostic one slide. |
| 19–20, Figures 15–16 | Use the plate fields and FTCS/CN refinement data. |

## Part II. Full plate investigation for the final report

Reuse the five-point stencil and sparse Kronecker matrix already in `Grid`. With equal spacings the plate operator is $L_h^{(2)}=L_h\otimes I+I\otimes L_h$ using the rod operator on the right. Zero walls leave $(N-1)^2$ unknowns. The product mode $(p,q)$ has eigenvalue $\lambda_p+\lambda_q$. This gives the exact finite-grid FTCS limit

$$
r\le\frac{1}{4\cos^2(\pi/(2N))}.
$$

The presentation needs only the short $1/4$ argument, the simple plate picture and the existing FTCS/CN convergence figure. The final report will include the following work.

1. **Assembly and solves.** Reuse the existing sparse direct CN path for BTCS with its own left matrix. Verify a hand matrix, zero walls and a nonsymmetric product mode such as $(3,2)$ to detect coordinate swaps. State storage, ordering, factor reuse and direct-solve accuracy checks.
2. **Predict and cross the boundary.** Retain $N=32$, $r=0.24,0.26$ and 60 steps for the lowest and highest products. Compare each measured factor with its prediction. Add signed BTCS histories, a central square pulse and near-limit runs immediately below, at and above the exact threshold. At equality the extreme FTCS mode should alternate with constant magnitude. Test both implicit methods over several larger steps.
3. **Convergence by method and mode.** Repeat both separated tests and both norms for all three methods. Extend the fixed-mode FTCS study to $(1,1),(3,2),(4,4)$ at a stable fixed ratio such as $0.125$. Choose a grid-aligned short horizon. Explain the doubling of the fundamental decay rate.
4. **Diffusion behaviour.** Preserve the saved $N=48$ disk pulse and $N=32$ CN spike as baselines. Apply the same pulse and spike to all methods under matched grid and time settings. Show signed centre histories, grid energy, extrema, and high-mode decay. Use one colour scale for temperatures and a separate symmetric scale for signed errors. Keep the short unstable demonstrations separate.
5. **Numerical evidence.** Export `data/fidelity_2d.csv`, plate modal traces, error tables and selected fields. Document known initial data, each reference solution, actual step sizes and deviations from predictions.

## Part III. Cost versus stability for FTCS, BTCS and CN

### Hypotheses to test

FTCS avoids a linear solve and should often have the lowest cost per step. At fixed final time its stability restriction forces approximately four times as many steps whenever $h$ halves. Near the uniform limit this means roughly eight times as many node updates on the rod and sixteen on the plate.

BTCS and CN can take larger stable steps but pay for factorisation and repeated solves. BTCS remains first order in time and strongly damps stiff modes. CN is second order in time for smooth data. To balance $O(h^2)$ space error, BTCS generally needs $\Delta t=O(h^2)$ while CN can often use $\Delta t=O(h)$ in scaled units. Large CN steps may still be unsuitable for sharp profiles. Total runtime rankings and any crossover are empirical questions.

### A. Fix the mesh and vary the step

For each dimension take $N=32$, $T=0.05$, $\kappa=1$. Sweep nominal ratios from roughly one eighth to 32 times the exact FTCS limit. Include the step counts immediately either side of that limit. Round up to an integer number of steps, deduplicate and use $\Delta t=T/\text{steps}$ to recompute actual $r$. Keep $T$ identical.

For each stable candidate record total seconds, setup, factorisation within setup, marching time, number of steps, time per step, both final errors and the exact stability classification. Outside timing, apply the same step to a unit central spike and record its first minimum and the signed fastest-mode factor. Mark unsafe FTCS choices as excluded. Demonstrate their growth only in the separate mode test. Give skipped timing cells no numeric value.

**Figure.** Align total time, final error and spike minimum against actual $r$. Mark the uniform and exact FTCS limits. Explain whether stability, the requested accuracy or the spike condition limits the useful step.

### B. Match accuracy while allowing different grids

Use the same two-mode problem within each dimension and $T=0.05$. The exact rod solution is

$$
e^{-\kappa\pi^2t}\sin(\pi x)+\tfrac14e^{-9\kappa\pi^2t}\sin(3\pi x).
$$

For the plate set $S_{pq}=\sin(p\pi x)\sin(q\pi y)$ and use

$$
e^{-2\kappa\pi^2t}S_{11}+\tfrac14e^{-13\kappa\pi^2t}S_{32}.
$$

- Search $N=8,16,24,32,48,64$ for all three schemes. Include the fixed-grid ratio sweep on each grid, the earlier explicit ratios $0.05,0.1,0.2$ and implicit step counts $2,4,8,16,32,64,128$. Deduplicate by dimension, method, grid and actual step count.
- At each $L^2_h$ target $10^{-3}$ and $10^{-4}$, select the fastest tested stable run meeting the target for each method. Include achieved maximum error. Show “none tested met the target” when appropriate. Inspect signed space and time contributions to detect cancellation.
- Repeat selection with the additional requirement that the one-step spike minimum is at least $-10^{-12}$. Report the extra time or a change of winner. This is a sensitivity test for one specified nonnegative datum.
- Plot measured error against total time, highlight qualifying runs and show timing spread. Tabulate actual grid, ratio, steps, both errors and total cost. State whether fewer steps offset cost per solve and whether CN’s time order changes the outcome.

### Timing protocol

Use one warm-up and seven measured repetitions with `perf_counter`. Batch very short runs with fresh setup per solve and retain raw samples and batch sizes. Compare medians and interquartile ranges. Interleave methods and repeat close comparisons. Record the machine, software and thread settings.

Time the complete solve including grid, initial state, assembly, factorisation and all steps. Exclude plotting, references, diagnostics, history storage and I/O. Measure setup and marching separately for explanation. Avoid counting factorisation twice. Record sparse factor nonzero counts to explain the extra plate cost. Keep the earlier plate-only timings separate from the new run.

**Outputs.** `data/cost_accuracy.csv`, `data/timing_samples.csv`, `data/matched_choices.csv` and report figures for fixed-grid cost, matched accuracy and the spike sensitivity comparison.

## Implementation and verification order after approval

1. Preserve existing working edits and the saved baseline. Extend `heat/solver.py` and `tests/test_numerics.py` first. Test one interior node by hand, BTCS source timing, positivity, eigenmode updates, the FTCS guard and agreement with a tiny dense reference. For both direct methods report sampled scaled residuals $\|Ax-b\|_\infty/(\|A\|_\infty\|x\|_\infty+\|b\|_\infty)$. These solvers have no iterative stopping tolerance.
2. Add the rod experiments to `heat/experiments.py`. Store predictions before execution. Compare observed signed factors, both convergence norms and extrema. Investigate mismatches instead of replacing theory with a fitted threshold.
3. Update `heat/plots.py` and `heat/reporting.py` for three methods, measured signs, labels, run metadata and the figure checklist. Keep predictions and measurements distinct in generated tables. Produce vector PDFs and preview PNGs. Refresh the presentation from the verified rod results and the saved plate preview.
4. For the full report, complete Parts II and III. Keep a short presentation run possible without rerunning the timing search. Preserve `python run_all.py` as the full reproduction command and `--plots-only` for replay from saved data. Test selection against synthetic ties, failed targets and excluded unstable rows.
5. Update the evidence map, solver/library responsibilities, limitations and claim audit. Include genuine individual contributions and human review when available. Use the same story in the report, with full derivations, raw tables and supporting diagnostics there. Keep the talk at 21 frames.
6. Build the approved LaTeX Beamer slides separately from the report experiments. Replace pending figures only with verified outputs, compile twice and inspect each PDF page. Preserve the earlier decks.
