# Suggested 10-minute route

Use `talk.pdf`; the detailed reference deck is `main.pdf`.
Times are rehearsal targets, not guarantees. Total: 600 seconds.

| Short slide | Detailed slide | Topic | Seconds | Main speaking point |
|---:|---:|---|---:|---|
| 1 | 1 | Opening | 20 | Can a stable heat calculation still be physically wrong? |
| 2 | 2 | Evidence | 30 | Explain what each check contributes. |
| 3 | 3 | 1D baseline | 35 | State the PDE, walls and known solution. |
| 4 | 5 | CN update | 45 | Contrast current-time FTCS with averaging and a linear solve. |
| 5 | 9 | Stability experiment | 45 | The highest mode grows; the lowest can hide instability. |
| 6 | 10 | 2D extension | 25 | Four neighbours, more unknowns, tighter explicit step. |
| 7 | 11 | Model and stencil | 40 | Explain the five-point operator and exact solution. |
| 8 | 13 | 2D stability | 45 | Derive the 1/4 bound from the centre weight. |
| 9 | 14 | Spatial order | 40 | Point to the measured slopes and contamination check. |
| 10 | 15 | Time order | 45 | Explain why the manufactured quadratic removes spatial error. |
| 11 | 18 | Pulse | 30 | Describe smoothing from discontinuous initial data. |
| 12 | 19 | Fidelity | 40 | Energy decreases, values stay bounded, heat can leave the walls. |
| 13 | 20 | CN counterexample | 50 | A negative temperature coexists with decreasing energy. |
| 14 | 24 | Matched cost | 45 | Same ceiling, different mesh/steps, machine-specific costs. |
| 15 | 26 | Limitations | 25 | Specify the idealised geometry and limits of timing claims. |
| 16 | 27 | Conclusions | 40 | Accuracy, stability and physical fidelity are separate tests. |

If this exceeds ten minutes in rehearsal, first reduce time on the opening,
smooth-field context and implementation descriptions. Keep the separation
argument, 2D stability derivation and CN counterexample. The full deck contains
the 1D convergence plots, longer derivations, signed error maps, spike maps,
complete cost protocol and task-coverage table for discussion.
