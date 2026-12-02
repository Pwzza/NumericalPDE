# MTH321 Project 3: Trustworthy Heat Evolution

**Core:** the 1D heat equation, FTCS versus Crank–Nicolson (CN).
**Depth:** the 2D heat equation on a square, using a five-point Laplacian and a sparse direct solve for CN.

This follows Project 2's structure: reusable numerical code, saved evidence, PDF/PNG figures and a Madrid-theme Beamer draft. It is a numerical model study, with prescribed mathematical data rather than fitted observations. The 2D extension is the substantial depth item; CN itself is part of the required heat core.

## Reproduce

From this directory, using Python 3.12 or another compatible Python:

```powershell
python -m pip install -r requirements.lock.txt
python run_all.py
```

The command runs eight independent tests, all experiments, 17 acceptance checks, figures, evidence tables and slide macros. A typical run takes under a few minutes on the development machine; measured costs vary across systems. No network or data downloads are needed after installing dependencies.

```powershell
python run_all.py --plots-only
python run_all.py --plots-only --slides
python -m unittest discover -s tests -v
```

`--plots-only` requires the saved JSON and NPZ files. `--slides` additionally requires a LaTeX installation with Beamer and `pdflatex`. See `slides/README.md` for both deck builds.

## Files

| Location | Purpose |
|---|---|
| `heat/solver.py` | 1D/2D grid, explicit stencil, sparse CN solve, exact references |
| `heat/experiments.py` | Separated refinement, stability, stress and matched-cost studies |
| `heat/plots.py` | Regenerate all 14 PDF/PNG figures from saved results |
| `heat/reporting.py` | Data-linked slide macros and numerical evidence |
| `tests/test_numerics.py` | Hand matrices, analytical modes, forcing and failure tests |
| `data/` | JSON, CSV and compressed numerical fields |
| `figures/` | Figure pairs in PDF and PNG |
| `notes/mathematics.md` | Problem statement, derivations, stability and interpretation |
| `notes/evidence.md` | Actual computed results and acceptance checks |
| `notes/requirements_matrix.md` | Mapping from brief requirements to evidence |
| `notes/ai_audit.md` | AI claim audit with independent checks and team-review status |
| `notes/viva_questions.md` | Questions to rehearse before presenting |
| `slides/main.tex` | Detailed 28-slide Beamer draft |
| `slides/talk.tex` | 16-slide route for a 10-minute presentation |

The PDF slide decks and the source remain drafts. Team names, contribution statements and independent human mathematical review remain to be completed by the team. No report, peer review, submission or Git publication is claimed.

## Numerical conventions

- All quantities are dimensionless; diffusivity is 1. Domain: (0,1) or (0,1)^2.
- N is the number of subintervals per axis. Boundary values are zero and eliminated. There are N−1 or (N−1)^2 unknowns.
- Every time step has the same size, dt=T/steps. No shortened final step.
- The primary errors are discrete grid-weighted L2 and maximum nodal error.
- Spatial error is measured against the continuum exact solution. The temporal contribution is checked independently using an exact semidiscrete eigenmode.
- Temporal refinement uses an analytic manufactured solution that the spatial stencil differentiates exactly. Its forcing is essential and is clearly distinguished from the unforced baseline.
- Cost includes setup, sparse assembly/factorization (CN) and all time steps. Plotting and error evaluation are excluded. Each candidate uses a warm-up and three timed repetitions.
- Conclusions apply to the supplied models, mesh range, implementation and machine. Stable CN can oscillate and violate positivity. The experiments distinguish these properties.

## Provenance

Requirements come from the supplied Project 3 Brief (pp. 1–3) and Problem Pack (heat core p. 1, depth p. 2), in the neighbouring Materials folder. Project 2's `slides/main.tex` informed Madrid styling, the 4:3 aspect ratio, frame numbering, mathematical exposition and figure-led discussion. All numerical results here are newly generated; no Project 2 numerical values are reused.
