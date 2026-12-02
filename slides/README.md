# Heat-equation slide drafts

`main.tex` is the detailed 28-slide draft, matching Project 2's content length,
Madrid theme, 4:3 aspect ratio, frame numbers and mathematical/figure-led style.
`talk.tex` selects 16 of those slides for a 10-minute speaking route. It does
not maintain a separate copy of the content or results.

From this directory:

```powershell
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error talk.tex
pdflatex -interaction=nonstopmode -halt-on-error talk.tex
```

`results_macros.tex` is generated from actual saved data by `python run_all.py`
or `python run_all.py --plots-only` from the parent directory. Do not type new
measurements directly into the slides. Numerical figures have PDF and PNG
copies; the deck uses the PDF copies. Keep the `figures` directory beside
`slides` when transferring the source. The project ZIP preserves this layout.

The short route selects detailed slides 1,2,3,5,9,10,11,13,14,15,18,19,20,24,26,27.
Suggested time allocation is in `speaking_route.md`. The full deck is meant
for review and discussion; presenting all 28 pages with derivations in ten
minutes would require rushing. Use the full source to decide which evidence
the team wants to expand or remove.

Speaker notes (`\note{...}`) contain interpretation and evidence locations.
To produce notes pages, add `\setbeameroption{show notes}` before
`\begin{document}` in a separate working copy. Team names can be entered in
the preamble after roles are agreed. This is a draft, not a final submission.
