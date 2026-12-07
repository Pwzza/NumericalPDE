# MTH321 Project 3: Trustworthy Heat Evolution

**Core.** The 1D heat equation with FTCS, BTCS and Crank–Nicolson (CN).
**Depth.** The 2D heat equation on a square with a five-point Laplacian and sparse direct solves for BTCS and CN.

This follows Project 2's structure: reusable numerical code, saved evidence, PDF/PNG figures and a Madrid-theme Beamer draft. It is a numerical model study, with prescribed mathematical data rather than fitted observations. The 2D extension is the substantial depth item; CN itself is part of the required heat core.

## Reproduce

From this directory, using Python 3.12 or another compatible Python:

```powershell
python -m pip install -r requirements.lock.txt
python run_all.py
```

The command runs the numerical tests, experiments and acceptance checks, then generates figures, evidence tables and slide macros. The repeated timing sweep can take several minutes depending on the machine.

```powershell
python run_all.py --plots-only
python run_all.py --plots-only --slides
python run_all.py --skip-cost --slides
python -m unittest discover -s tests -v
```

`--plots-only` uses the saved JSON and NPZ files. `--skip-cost` repeats the numerical studies using the saved timings. `--slides` compiles the 21-slide Beamer deck with `pdflatex`.

## Files

| Location | Purpose |
|---|---|
| `heat/solver.py` | 1D/2D grid, FTCS stencil, sparse BTCS/CN solves, exact references |
| `heat/experiments.py` | Separated refinement and full experiment runner |
| `heat/studies.py` | Worksheet-grid stability, signed modes and diffusion diagnostics |
| `heat/benchmark.py` | Fixed-grid stability sweep and matched-accuracy comparisons |
| `heat/plots.py`, `heat/presentation_plots.py` | Regenerate PDF and PNG figures from saved results |
| `heat/reporting.py` | Data-linked slide macros and numerical evidence |
| `tests/test_numerics.py` | Hand matrices, analytical modes, forcing and failure tests |
| `data/` | JSON, CSV and compressed numerical fields |
| `figures/` | Figure pairs in PDF and PNG |
| `notes/mathematics.md` | Problem statement, derivations, stability and interpretation |
| `notes/evidence.md` | Actual computed results and acceptance checks |
| `notes/requirements_matrix.md` | Mapping from brief requirements to evidence |
| `notes/ai_audit.md` | AI claim audit with independent checks and team-review status |
| `notes/viva_questions.md` | Questions to rehearse before presenting |
| `notes/theory_and_experiments.md` | Detailed theory, measured stress tests, intuition and limits of empirical evidence |
| `slides/main.tex` | 21-slide Beamer progress presentation |
| `slides/talk.tex` | Compatibility entry point to the same deck |
| `slides/presentation_script.md` | Spoken paragraphs matched to the revised talk |

The PDF slide decks and the source remain drafts. Team names, contribution statements and independent human mathematical review remain to be completed by the team. No report, peer review, submission or Git publication is claimed.

## Numerical conventions

- All quantities are dimensionless; diffusivity is 1. Domain: (0,1) or (0,1)^2.
- N is the number of subintervals per axis. Boundary values are zero and eliminated. There are N−1 or (N−1)^2 unknowns.
- Every time step has the same size, dt=T/steps. No shortened final step.
- The primary errors are discrete grid-weighted L2 and maximum nodal error.
- Spatial error is measured against the continuum exact solution. The temporal contribution is checked independently using an exact semidiscrete eigenmode.
- Temporal refinement uses an analytic manufactured solution that the spatial stencil differentiates exactly. Its forcing is essential and is clearly distinguished from the unforced baseline.
- Cost includes setup, sparse assembly and factorisation for BTCS/CN, and all time steps. Each eligible candidate uses a warm-up and seven timed samples.
- Conclusions apply to the supplied models, mesh range, implementation and machine. Stable CN can oscillate and violate positivity. The experiments distinguish these properties.

## Provenance

Requirements come from the supplied Project 3 Brief (pp. 1–3) and Problem Pack (heat core p. 1, depth p. 2). The presentation uses Lecture 5 and the von Neumann worksheet notation and the original 4:3 Madrid Beamer style.
