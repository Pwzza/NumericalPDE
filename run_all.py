"""One-command experiments, checks, figures and data-linked slide labels."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from heat.experiments import run_all
from heat.plots import make_plots


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--plots-only',action='store_true',help='Use saved data without recomputing numerical results.')
    parser.add_argument('--slides',action='store_true',help='Also compile the Beamer deck (requires pdflatex).')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    if not args.plots_only:
        subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-v'],cwd=root,check=True)
        run_all(root)
    make_plots(root)
    from heat.reporting import write_evidence
    write_evidence(root)
    if args.slides:
        for name in ('main','talk'):
            for _ in range(2):
                subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',name+'.tex'],cwd=root/'slides',check=True,stdout=subprocess.DEVNULL)
    print('Finished: data/, figures/, notes/evidence.md and slides/results_macros.tex')


if __name__=='__main__': main()
