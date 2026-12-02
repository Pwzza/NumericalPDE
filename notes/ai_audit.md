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
