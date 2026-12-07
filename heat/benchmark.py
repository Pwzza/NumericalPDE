"""Matched accuracy and stability sweeps with complete-solve timing."""
from math import ceil
import os
import platform
from time import perf_counter

import numpy as np
import scipy

from .solver import Grid, METHODS, l2, smooth, solve


T = .05
RATIOS = (.125, .25, .5, .8, .95, 1, 1.05, 1.5, 2, 4, 8, 16, 32)


def integrate(dim, N, method, steps, profile=None):
    start = perf_counter() if profile is not None else None
    grid = Grid(N, dim)
    initial = smooth(grid, multimode=True)
    if profile is not None:
        profile['grid_seconds'] = perf_counter() - start
    return solve(grid, method, initial, T, steps, profile=profile)


def benchmark():
    rows = []
    for dim in (1, 2):
        for N in (8, 16, 24, 32, 48, 64):
            grid = Grid(N, dim)
            limit = grid.spectral_dt_limit()
            sweep = {ceil(T/(q*limit)) for q in RATIOS}
            sweep.update((ceil(T/limit)-1, ceil(T/limit), ceil(T/limit)+1))
            exact = smooth(grid, T, multimode=True)
            spike = np.zeros(grid.shape)
            spike[(N//2-1,)*dim] = 1
            modes = [(1,)*dim, (3,) if dim == 1 else (3, 2)]
            semi = sum(w*np.exp(T*grid.eigenvalue(p))*grid.mode(p)
                       for w, p in zip((1, .25), modes))
            for method in METHODS:
                extra = ({ceil(T*grid.kappa/(r*grid.h**2)) for r in (.05, .1, .2)}
                         if method == 'FTCS' else {2, 4, 8, 16, 32, 64, 128})
                for steps in sorted((sweep | extra) - {0}):
                    dt = T/steps
                    r = dt*grid.kappa/grid.h**2
                    stable = bool(method != 'FTCS' or dt <= limit*(1+1e-12))
                    row = dict(dimension=dim, method=method, N=N, dof=grid.dof,
                               steps=steps, dt=dt, r=r, ratio_to_limit=dt/limit,
                               stable=stable, sweep=steps in sweep)
                    if stable:
                        profile = {}
                        u = integrate(dim, N, method, steps, profile)
                        spike_min = min(0., float(solve(grid, method, spike, dt, 1).min()))
                        row.update(l2=l2(grid, u-exact), linf=float(abs(u-exact).max()),
                                   temporal_l2=l2(grid, u-semi), spatial_l2=l2(grid, semi-exact),
                                   modal_errors=[
                                       dict(mode=p, space=float((semi-exact)@v/(v@v)),
                                            time=float((u-semi)@v/(v@v)))
                                       for p in modes for v in [grid.mode(p)]],
                                   spike_minimum=spike_min, spike_pass=spike_min >= -1e-12,
                                   setup_seconds=profile['grid_seconds']+profile['solver_setup_seconds'],
                                   **profile, timings_seconds=[])
                    rows.append(row)
    eligible = [row for row in rows if row['stable']]
    # Reproducible interleaving reduces systematic timing drift between methods.
    rng = np.random.default_rng(321)
    for row in eligible:
        args = (row['dimension'], row['N'], row['method'], row['steps'])
        start = perf_counter()
        integrate(*args)
        row['batch_count'] = max(1, min(512, ceil(.020/max(perf_counter()-start, 1e-9))))
    for repetition in range(7):
        print(f'Timing pass {repetition+1}/7 for {len(eligible)} stable candidates...', flush=True)
        for index in rng.permutation(len(eligible)):
            row = eligible[index]
            args = (row['dimension'], row['N'], row['method'], row['steps'])
            count = row['batch_count']
            start = perf_counter()
            for _ in range(count):
                integrate(*args)
            row['timings_seconds'].append((perf_counter()-start)/count)
    for row in eligible:
        q1, median, q3 = np.quantile(row['timings_seconds'], (.25, .5, .75))
        row.update(median_seconds=float(median), q1_seconds=float(q1), q3_seconds=float(q3),
                   seconds_per_step=float(median)/row['steps'])
    environment = dict(machine=platform.machine(), processor=platform.processor(),
                       platform=platform.platform(), python=platform.python_version(),
                       numpy=np.__version__, scipy=scipy.__version__,
                       thread_settings={key: os.environ.get(key) for key in
                                        ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')})
    return dict(candidates=rows, selected=select(eligible), repetitions=7, environment=environment,
                warmups=1, final_time=T,
                caveat='Timings and winners apply to this candidate set and machine.')


def select(rows):
    choices = []
    for dim in (1, 2):
        for target in (1e-3, 1e-4):
            for method in METHODS:
                for require_spike in (False, True):
                    candidates = [x for x in rows if x['stable'] and x['dimension'] == dim
                                  and x['method'] == method and x['l2'] <= target
                                  and (not require_spike or x['spike_pass'])]
                    selection = dict(dimension=dim, target=target, method=method,
                                     require_spike=require_spike, found=bool(candidates))
                    if candidates:
                        selection.update(min(candidates, key=lambda x: (
                            x['median_seconds'], x['N'], x['steps'])))
                    choices.append(selection)
    return choices
