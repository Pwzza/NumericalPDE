# AI-assisted claim audit

Draft generated with an AI assistant on 2026-12-02. The assistant authored the
code, experiment design, figures, documentation and slide text. All reported
numerical results were executed. Team review remains pending; automated
verification is not represented as independent human approval.

| Material claim | Independent check executed | Evidence / disposition |
|---|---|---|
| 2D operator has the correct coupling and scale | Hand-written 4-by-4 matrix on N=3 | `test_hand_matrix_2d`, pass |
| FTCS and CN implement their stated updates | One-node rational value and analytic sine amplification | Corresponding unit tests, pass |
| CN is second order in time | Independent dense matrix exponential on a tiny random initial vector | `test_small_system_reference`, pass |
| Manufactured source removes spatial error | Analytic polynomial source tested against assembled matrix | Forcing identity test, pass |
| Stability limit must cover high frequencies | Above-limit high eigenmode growth and below-limit controls | Unit test and `stability_modes`, pass |
| Stable CN can violate positivity | Nonnegative spike gives a negative value while energy decays | Unit test, JSON diagnostics, pass |
| Spatial and temporal refinement are separate | Semidiscrete analytical error decomposition; exact quadratic spatial stencil | CSV contamination checks and measured orders, pass |
| Explicit pulse respects bounds | Random positive initial-data test plus full pulse history | Bound and energy checks, pass |
| Cost comparison uses the same accuracy ceiling | Exact continuum two-mode errors, stored candidates and timings | Targets achieved by both methods, pass |

Human follow-up: reproduce the run, derive both schemes without the code,
challenge the time-refinement design, explain the CN sign/energy distinction,
and review scope/limitations. Record actual reviewer names and dates only after
they perform those actions. Each member must provide their own contribution
statement and be able to explain one scheme, verification result and limitation.

## Presentation revision, 2026-12-06

Reorganised the 16-slide talk around the four evidence questions. Added the
previously saved CN mode measurements, explicit CN stability and sufficient
positivity conditions, and a separate continuum/discrete energy explanation.
Updated figures to display pulse minima and the spike's energy and minimum
side by side. Added a timed speaking script and detailed explanation notes.
All numerical values are from the existing saved experiment record; the
solver, experiment design and benchmark timings were not changed. The
revision distinguishes implementation verification from proof and physical
validation. Human review status remains unchanged.

## Three-method revision, 2026-12-07

| Claim or change | Check and evidence |
|---|---|
| BTCS uses the new time level and reuses a fixed factorisation | Hand-derived one-node value, a time-dependent source test and a small dense linear system comparison. |
| The fixed rod has growing FTCS modes at $r=0.51$ even though the smooth sine decays | Saved worksheet-grid predictions, separate measured mode coefficients and ratios, and a sweep over all 99 angles. Modes 92 through 99 grow. |
| The same mode can decay at very different rates and can alternate without growing | Compare signed measurements against the three amplification formulas and exact semidiscrete evolution. |
| A large CN step can violate positivity while the squared norm falls | Run the identical nonnegative unit-spike test on all three methods and record extrema and energy in both dimensions. |
| The two implicit methods have different time orders | Refine time with the exact-in-space manufactured reference and evaluate both error norms. |

The test and experiment checks passed on the development machine. Record actual team review, ownership and contribution statements separately.
