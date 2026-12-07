"""Signed mode and diffusion diagnostics for the rod and plate."""
import json
import numpy as np
from scipy.fft import dst, idst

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


def rod_time_errors(rod, pulse):
    """FTCS time errors at one final time on the same Dirichlet grid."""
    T = .51 * rod.h**2 * 196 / rod.kappa
    counts = sorted({*range(196, 212, 2), 216, 228, 250, 280, 340, 400,
                     500, 800, 1200, 1600}, reverse=True)
    modes = [(k,) for k in range(1, rod.n)]
    decay = np.exp(T * np.array([rod.eigenvalue(mode) for mode in modes]))
    rows = []
    for name, initial in (('sine', rod.mode((1,))), ('pulse', pulse)):
        # Each discrete sine evolves exactly with its grid eigenvalue.
        reference = idst(decay * dst(initial, type=1, norm='ortho'),
                         type=1, norm='ortho')
        for steps in counts:
            dt = T / steps
            r = rod.kappa * dt / rod.h**2
            approximation = solve(rod, 'FTCS', initial, T, steps,
                                  allow_unstable=dt > rod.spectral_dt_limit())
            error = approximation - reference
            rows.append(dict(initial=name, N=rod.n, T=T, dt=dt, steps=steps, r=r,
                             l2=l2(rod, error), linf=float(np.max(np.abs(error)))))
    return rows


def rod_fixed_ratio_errors():
    """Time-marching errors on a grid sequence with one fixed r and T."""
    r = .51
    T = .0102
    rows = []
    for N in (100, 80, 60, 40, 20):
        grid = Grid(N, 1)
        steps = round(T / (r * grid.h**2))
        dt = T / steps
        nodes = np.arange(1, N)
        pulse = ((5*nodes >= 2*N) & (5*nodes <= 3*N)).astype(float)
        decay = np.exp(T * np.array([grid.eigenvalue((k,)) for k in nodes]))
        for name, initial in (('sine', grid.mode((1,))), ('pulse', pulse)):
            reference = idst(decay * dst(initial, type=1, norm='ortho'),
                             type=1, norm='ortho')
            for method in METHODS:
                approximation = solve(grid, method, initial, T, steps,
                                      allow_unstable=(method == 'FTCS'))
                error = approximation - reference
                rows.append(dict(initial=name, method=method, N=N, T=T, dt=dt,
                                 steps=steps, r=grid.kappa * dt / grid.h**2,
                                 l2=l2(grid, error), linf=float(np.max(np.abs(error)))))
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

    pulse_stress = [dict(r=row['r'], signed=row['pulse_high']) for row in boundary]
    large_step = history(rod, 'FTCS', pulse, 10., 2)
    pulse_stress.append(dict(r=10., signed=(large_step @ fastest / (fastest @ fastest)).tolist()))
    results = dict(boundary=boundary, spectrum=spectrum, pulse_stress=pulse_stress,
                   rod_time_errors=rod_time_errors(rod, pulse),
                   rod_fixed_ratio_errors=rod_fixed_ratio_errors())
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
    if 'rod_time_errors' in studies:
        anchors = {(row['initial'], row['steps']): row for row in studies['rod_time_errors']
                   if row['steps'] in (196, 204)}
        checks['rod_time_errors_distinguish_initial_data'] = all(
            1 < anchors['sine', 196][norm] / anchors['sine', 204][norm] < 1.1
            and anchors['pulse', 196][norm] / anchors['pulse', 204][norm] > 100
            for norm in ('l2', 'linf'))
    if 'rod_fixed_ratio_errors' in studies:
        rows = studies['rod_fixed_ratio_errors']
        checks['rod_fixed_ratio_and_time'] = (len(rows) == 30 and
            all(np.isclose(row['r'], .51) and np.isclose(row['steps']*row['dt'], .0102)
                for row in rows))
        ftcs = {(row['initial'], row['N']): row for row in rows if row['method'] == 'FTCS'}
        checks['rod_fixed_ratio_ftcs_sine_and_step_contrast'] = all(
            ftcs['sine', 100][norm] < ftcs['sine', 20][norm]
            and ftcs['pulse', 100][norm] > ftcs['pulse', 20][norm]
            for norm in ('l2', 'linf'))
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
