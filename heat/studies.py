"""Signed mode and diffusion diagnostics for the rod and plate."""
import json
import numpy as np

from .solver import Grid, METHODS, l2, solve


def amplification(method, z):
    """One-step factor with z = dt * lambda."""
    if method == 'FTCS':
        return 1 + z
    if method == 'BTCS':
        return 1 / (1 - z)
    return (1 + z / 2) / (1 - z / 2)


def history(grid, method, initial, r, steps):
    dt = r * grid.h**2 / grid.kappa
    return solve(grid, method, initial, steps*dt, steps, record=True,
                 allow_unstable=(method == 'FTCS' and dt > grid.spectral_dt_limit()))[1]


def mode_trace(grid, method, modes, r, steps, *, states=None):
    mode = grid.mode(modes)
    if states is None:
        states = history(grid, method, mode, r, steps)
    a = states @ mode / (mode @ mode)
    z = r * grid.h**2 / grid.kappa * grid.eigenvalue(modes)
    G = amplification(method, z)
    n = np.arange(steps + 1)
    return dict(method=method, r=r, dt=r*grid.h**2/grid.kappa, modes=modes,
                signed=a.tolist(), exact=np.exp(n*z).tolist(),
                predicted=(G**n).tolist(), factor=float(G),
                norm_ratio=[l2(grid, u)/l2(grid, mode) for u in states],
                max_ratio=(abs(states).max(axis=1)/abs(mode).max()).tolist())


def extrema(grid, states):
    center = np.ravel_multi_index((grid.n//2 - 1,)*grid.dim, grid.shape)
    return dict(minimum=np.minimum(states.min(axis=1), 0).tolist(),
                maximum=np.maximum(states.max(axis=1), 0).tolist(),
                center=states[:, center].tolist(),
                energy=(.5*grid.h**grid.dim*np.sum(states**2, axis=1)).tolist())


def mode_refinement(dim):
    modes = [(1,), (4,), (8,)] if dim == 1 else [(1, 1), (3, 2), (4, 4)]
    rows = []
    T = 1/512
    r = .25/dim
    for mode in modes:
        for N in (32, 64, 128, 256) if dim == 1 else (16, 32, 64, 128):
            g = Grid(N, dim)
            v = g.mode(mode)
            exact = np.exp(-g.kappa*np.pi**2*sum(k*k for k in mode)*T)*v
            steps = round(T/(r*g.h**2))
            e = solve(g, 'FTCS', v, T, steps) - exact
            rows.append(dict(modes=mode, N=N, h=g.h, steps=steps, r=r,
                             l2=l2(g, e), linf=float(abs(e).max())))
    return rows


def run_studies(data):
    rod = Grid(100, 1)
    ratios = (.49, .51)
    modes = [(k,) for k in range(1, rod.n)]
    angles = np.arange(1, rod.n)*np.pi*rod.h
    predictions = {str(r): (1-4*r*np.sin(angles/2)**2).tolist() for r in ratios}
    (data/'rod_predictions.json').write_text(json.dumps({
        'N': rod.n, 'h': rod.h, 'steps': 60,
        'runs': [dict(r=r, dt=r*rod.h**2, periodic_G=1-4*r,
                      finite_modes=predictions[str(r)]) for r in ratios]
    }, indent=2), encoding='utf-8')

    pulse = ((np.arange(1, rod.n) >= 40) & (np.arange(1, rod.n) <= 60)).astype(float)
    fastest = rod.mode((99,))
    profiles = {'x': np.linspace(0, 1, rod.n+1), 'initial_pulse': rod.padded(pulse)}
    boundary = []
    spectrum = []
    for r in ratios:
        key = str(r)
        sine_states = history(rod, 'FTCS', rod.mode((1,)), r, 60)
        smooth = mode_trace(rod, 'FTCS', (1,), r, 60, states=sine_states)
        highest = mode_trace(rod, 'FTCS', (99,), r, 60)
        pulse_states = history(rod, 'FTCS', pulse, r, 60)
        profiles[f'sine_{key}'] = rod.padded(sine_states[-1])
        profiles[f'pulse_{key}'] = np.pad(pulse_states[[0, 20, 60]], ((0, 0), (1, 1)))
        boundary.append(dict(r=r, smooth=smooth, highest=highest,
                             pulse_high=(pulse_states @ fastest / (fastest @ fastest)).tolist()))
        for mode, expected in zip(modes, predictions[key]):
            trace = mode_trace(rod, 'FTCS', mode, r, 1)
            spectrum.append(dict(r=r, k=mode[0], predicted=expected,
                                 measured=trace['signed'][1]))
    np.savez_compressed(data/'rod_profiles.npz', **profiles)

    results = dict(boundary=boundary, spectrum=spectrum)
    for dim, g in ((1, rod), (2, Grid(32, 2))):
        high = (g.n-1,)*dim
        spike = np.zeros(g.shape)
        spike[(g.n//2-1,)*dim] = 1
        traces, spikes = [], []
        for r in ((.49, .51, 10.) if dim == 1 else (.24, .26, 10.)):
            for method in METHODS:
                steps = 2 if method == 'FTCS' and r == 10 else 12
                traces.append(mode_trace(g, method, high, r, steps))
                spikes.append(dict(method=method, r=r, **extrema(
                    g, history(g, method, spike, r, steps))))
        coords = g.coords
        block = np.logical_and.reduce([(x >= .4) & (x <= .6) for x in coords])
        # Common physical output times and stable step sizes for the pulse.
        pulse_cases = {}
        pulse_fields = {}
        for method in METHODS:
            _, states = solve(g, method, block, .0125, 500, record=True)
            pulse_cases[method] = extrema(g, states)
            pulse_fields[method] = states[::100]
        np.savez_compressed(data/f'pulse_comparison_{dim}d.npz',
                            time=np.linspace(0, .0125, 501)[::100],
                            **pulse_fields)
        limits = [mode_trace(g, 'FTCS', high, r, 12) for r in
                  np.array([.99, 1, 1.01])*g.spectral_dt_limit()*g.kappa/g.h**2]
        results[f'{dim}d'] = dict(N=g.n, mode=traces, spike=spikes, pulse=pulse_cases,
                                 near_limit=limits, mode_refinement=mode_refinement(dim))
    return results


def study_checks(studies):
    checks = {
        'worksheet_signed_spectrum': max(abs(x['measured']-x['predicted'])
                                          for x in studies['spectrum']) < 1e-11,
        'worksheet_growing_modes': [x['k'] for x in studies['spectrum']
                                    if abs(x['measured']) > 1] == list(range(92, 100)),
        'worksheet_pulse_exposes_growth': abs(studies['boundary'][1]['pulse_high'][-1])
                                         > 8*abs(studies['boundary'][1]['pulse_high'][0]),
    }
    for dim in (1, 2):
        d = studies[f'{dim}d']
        traces = d['mode'] + d['near_limit']
        checks[f'{dim}d_signed_history'] = all(
            np.allclose(t['signed'], t['predicted'], atol=1e-12, rtol=1e-10) for t in traces)
        checks[f'{dim}d_exact_threshold'] = abs(d['near_limit'][1]['signed'][-1]-1) < 1e-11
        bt = [s for s in d['spike'] if s['method'] == 'BTCS']
        checks[f'{dim}d_btcs_maximum_principle'] = all(
            min(s['minimum']) >= -1e-12 and max(s['maximum']) <= 1+1e-12 for s in bt)
        cn = next(s for s in d['spike'] if s['method'] == 'CN' and s['r'] == 10)
        checks[f'{dim}d_cn_spike_undershoot'] = cn['minimum'][1] < 0 and max(np.diff(cn['energy'])) < 0
    return checks
