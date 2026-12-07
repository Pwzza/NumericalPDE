"""One-command experiments, checks, figures and data-linked slide labels."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys
from heat.experiments import run_all
from heat.plots import make_plots


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--plots-only',action='store_true',help='Use saved data without recomputing numerical results.')
    parser.add_argument('--slides',action='store_true',help='Also compile the Beamer deck (requires pdflatex).')
    parser.add_argument('--skip-cost',action='store_true',help='Repeat numerical studies using saved timings.')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    if not args.plots_only:
        subprocess.run([sys.executable,'-m','unittest','discover','-s','tests','-v'],cwd=root,check=True)
        run_all(root, skip_cost=args.skip_cost)
    make_plots(root)
    from heat.reporting import write_evidence
    write_evidence(root)
    if args.slides:
        for _ in range(2):
            build = subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error','main.tex'],
                                   cwd=root/'slides', stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                   text=True, errors='replace')
            if build.returncode:
                print(build.stdout, file=sys.stderr)
                build.check_returncode()
        shutil.copyfile(root/'slides/main.pdf', root/'slides/talk.pdf')
    print('Finished: data/, figures/, notes/evidence.md and slides/results_macros.tex')


if __name__=='__main__': main()
