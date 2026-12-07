# Heat-equation progress presentation

Open [main.pdf](main.pdf) for the 21-frame talk. [The speaking script](presentation_script.md) has one short cue per page. [The speaking route](speaking_route.md) allocates ten minutes.

From the repository root, use:

~~~powershell
python run_all.py --plots-only --slides
~~~

This command regenerates figures and result macros from the saved data, compiles the original 4:3 Madrid Beamer format and refreshes both PDF names. The canonical source is [main.tex](main.tex). [talk.tex](talk.tex) is a compatibility entry point to the same presentation.

Run `python run_all.py --skip-cost --slides` to repeat the numerical studies and build the deck using the saved timings. Omit `--skip-cost` to rerun the full cost benchmark. The worksheet-grid predictions and measurements are in `data/` with the detailed results in `notes/evidence.md`.
