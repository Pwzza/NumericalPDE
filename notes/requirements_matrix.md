# Requirement-to-evidence map

| Project 3 requirement | Implementation and evidence |
|---|---|
| Complete IBVP, units, boundaries, reference | `notes/mathematics.md`, smooth exact sine product, zero walls, dimensionless variables |
| Two justified schemes, boundary handling and startup | FTCS/CN derivations; eliminated boundary nodes; one-step methods |
| Smooth and stressful tests | Exact sine product; disk pulse; high-frequency mode; nonnegative spike |
| Separate spatial/time refinement | Four mesh sizes, semidiscrete contamination check and dt halving; exact-in-space manufactured temporal test |
| Applicable stability argument | Symmetric negative definite matrix and exact Dirichlet eigenspectrum |
| Stability experiment capable of failing | Highest mode at r=0.51 in 1D and r=0.26 in 2D; below-limit controls |
| Diffusion fidelity | Energy decay, extrema/positivity and pulse smoothing; CN negative spike |
| Measured cost at a matched accuracy target | Two-mode exact benchmark; targets 1e-3 and 1e-4; full integration timings |
| Substantial depth extension | 2D five-point spatial discretization and sparse direct CN solve, with new refinement and stability evidence |
| Reproduction and limitations | `python run_all.py`; environment metadata; limitations in mathematics and slides |
| AI disclosure and independent checking | `notes/ai_audit.md`; eight tests plus 17 experiment assertions |
| Team ownership / individual statements | Still requires each team member's actual review and contribution record |

The deck is a draft of the presentation, not the final written report. No
fabricated peer feedback, individual contribution, instructor approval or
human audit is included. Depth scope does not replace any core evidence.
