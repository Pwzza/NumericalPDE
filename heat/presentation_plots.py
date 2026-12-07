"""Figures for the FTCS presentation, generated from saved experiment data."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

from .solver import Grid, METHODS, smooth


COLORS = {'FTCS': '#D97732', 'BTCS': '#287D72', 'CN': '#285AA8'}
R_COLORS = {0.49: '#287D72', 0.51: '#B9453F'}
MARKERS = {'FTCS': 'o', 'BTCS': '^', 'CN': 's'}


def pair(width=9, height=3.1):
    return plt.subplots(1, 2, figsize=(width, height), layout='constrained')


def refinement_figure(ref, methods):
    fig, axes = pair(height=3.25)
    for ax, study, prefix, key, label in zip(
            axes, ('spatial', 'temporal'), ('space', 'time'), ('h', 'dt'), ('$h$', r'$\Delta t$')):
        for method in methods:
            rows = [r for r in ref[study] if r['method'] == method]
            for norm, style in (('l2', '-'), ('linf', '--')):
                p = ref['orders'][method][f'{prefix}_{norm}']
                ax.loglog([r[key] for r in rows], [r[norm] for r in rows],
                          color=COLORS[method], marker=MARKERS[method], markersize=4,
                          ls=style, label=f'{method}  {p:.2f}' if norm == 'l2' else None)
        ax.set(xlabel=label, ylabel='Final error', title=f'{prefix.capitalize()} refinement')
        if key == 'h':
            ax.set_xticks([1/64,1/32,1/16,1/8],['1/64','1/32','1/16','1/8'])
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.legend(title='Measured $L^2_h$ slope', fontsize=8)
    return fig


def make_presentation_plots(root, results, save):
    d = results['studies']
    fig, ax = plt.subplots(figsize=(7, 2.85), layout='constrained')
    x = np.linspace(0, 1, 201)
    for t in (0, .025, .05):
        ax.plot(x, np.exp(-np.pi**2*t)*np.sin(np.pi*x), label=f'$t={t:g}$')
    ax.set(xlabel='$x$', ylabel='Temperature', ylim=(0, 1.04))
    ax.legend()
    save(fig, root, 'lecture_rod_exact')

    fig, ax = plt.subplots(figsize=(7.3, 2.65), layout='constrained')
    detail, zoom = plt.subplots(figsize=(7.3, 2.65), layout='constrained')
    xi = np.linspace(0, np.pi, 512)
    for r, color in R_COLORS.items():
        curve = 1 - 4*r*np.sin(xi/2)**2
        for a in (ax, zoom):
            a.plot(xi, curve, color=color, label=f'$r={r}$')
            a.axhline(-1, color='.35', ls=':', lw=1)
        bound = xi >= 2*np.arcsin(np.sqrt(1/(2*r))) if r > .5 else xi < 0
        ax.fill_between(xi, curve, -1, where=bound, color=color, alpha=.2)
    ax.set(xlabel=r'Fourier angle $\xi$', ylabel=r'$G(\xi)$',
           xticks=[0,np.pi/2,np.pi], xticklabels=['0',r'$\pi/2$',r'$\pi$'])
    ax.legend()
    end = 99*np.pi/100
    zoom.axvline(end, color='.4', ls='--', lw=1)
    zoom.set(xlim=(2.78,np.pi+.009), ylim=(-1.048,-.94), xlabel='Angle near the grid limit',
             ylabel='Signed factor $G$',
             xticks=[2.8,3.,end], xticklabels=['2.8','3.0',r'$99\pi/100$'])
    zoom.legend(loc='upper left')
    save(fig, root, 'lecture_fourier')
    save(detail, root, 'lecture_finite_limit')

    with np.load(root/'data/rod_profiles.npz') as z:
        x = z['x']
        fig, (ax, norm) = pair()
        ax.plot(x, np.sin(np.pi*x), ':', color='.35', label='Initial sine')
        for run in d['boundary']:
            r = run['r']
            color = R_COLORS[r]
            ax.plot(x, z[f'sine_{r}'], color=color, ls='--' if r > .5 else '-', label=f'$r={r}$')
            norm.plot(run['smooth']['norm_ratio'], color=color, label=f'$r={r}$')
        ax.set(title='Profiles after 60 steps', xlabel='$x$', ylabel='Temperature')
        norm.set(title='Smooth mode only', xlabel='Step $n$', ylabel='Norm / initial norm')
        ax.legend(fontsize=9)
        norm.legend(fontsize=9)
        save(fig, root, 'lecture_smooth_control')

        fig, (ax, pulse) = pair(height=3.4)
        for run in d['boundary']:
            r = run['r']
            color = R_COLORS[r]
            ax.semilogy(run['highest']['norm_ratio'], color=color, label=f'$r={r}$, highest')
            ax.semilogy(run['smooth']['norm_ratio'], '--', color=color, label=f'$r={r}$, smooth')
            ax.plot(np.arange(0, 61, 12), np.abs(run['highest']['predicted'][::12]),
                    'o', mfc='none', color=color)
            pulse.plot(x, z[f'pulse_{r}'][-1], color=color, label=f'$r={r}$')
        ax.axhline(1, color='.6', lw=.8)
        ax.set(title='Pure sine modes', xlabel='Step $n$', ylabel='Norm / initial norm')
        pulse.step(x, z['initial_pulse'], where='mid', color='.4', ls=':', label='Initial pulse')
        pulse.set(title='Pulse after 60 steps', xlabel='$x$', ylabel='Temperature', xlim=(.29,.71))
        ax.legend(fontsize=8, ncol=2)
        pulse.legend(fontsize=8)
        save(fig, root, 'lecture_growth')

        fig, axes = plt.subplots(1, 3, figsize=(9, 2.35), layout='constrained')
        for ax, y, name in zip(axes, (np.sin(np.pi*x), np.sin(99*np.pi*x), z['initial_pulse']),
                               ('Fundamental sine', 'Highest sine', 'Rectangular pulse')):
            ax.plot(x, y, lw=1)
            ax.set(title=name, xlabel='$x$', ylim=(-1.08,1.08))
        axes[0].set_ylabel('Initial data')
        save(fig, root, 'lecture_initial_data')

    fig, axes = plt.subplots(1, 3, figsize=(9, 2.5), layout='constrained', sharey=True)
    for ax, k, name in zip(axes, (1, 11, 12), ('Lowest mode', 'Highest mode', '$k=N$ gives zeros')):
        x = np.arange(13)/12
        y = np.sin(k*np.pi*x) if k < 12 else np.zeros_like(x)
        ax.plot(x, y, 'o-', lw=1)
        ax.set(title=name, xlabel='$x$', xticks=[0,.5,1], ylim=(-1.15,1.15))
    axes[0].set_ylabel('Nodal value')
    save(fig, root, 'lecture_dirichlet_modes')

    fig, (coeff, spectrum) = pair(height=2.9)
    coeff.stem([1], [1], basefmt=' ')
    coeff.set(xlim=(0,100), ylim=(-.05,1.1), xlabel='Mode $k$', ylabel='Initial amplitude',
              title='Initial sine excites only $k=1$')
    for r,color in R_COLORS.items():
        records = [v for v in d['spectrum'] if v['r'] == r]
        spectrum.plot([v['k'] for v in records], [v['predicted'] for v in records],
                      color=color, label=f'$r={r}$')
        spectrum.plot([v['k'] for v in records][::5], [v['measured'] for v in records][::5],
                      '.', color=color)
    spectrum.axhline(-1, color='.4', ls=':')
    spectrum.axvspan(91.5, 99.5, alpha=.12, color=R_COLORS[.51])
    spectrum.set(title='Lines predict, dots measure', xlabel='Mode $k$', ylabel='Signed factor $G$')
    spectrum.legend(fontsize=8, loc='lower left')
    save(fig, root, 'lecture_spectrum')

    fig, (ax, growth) = pair(height=3.4)
    for k in (1, 4, 8):
        rows = [v for v in d['1d']['mode_refinement'] if v['modes'] == [k]]
        ax.loglog([v['h'] for v in rows], [v['l2'] for v in rows], 'o-', label=f'$k={k}$')
    h = np.array([1/256, 1/32])
    ax.loglog(h, .08*h**2, ':', color='.45', label=r'$O(h^2)$')
    ax.set(title='Grid refinement at $r=0.25$', xlabel='$h$',
           ylabel=r'Final $L^2_h$ error', xticks=[1/256,1/128,1/64,1/32],
           xticklabels=['1/256','1/128','1/64','1/32'])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.legend()
    for run in d['boundary']:
        r = run['r']
        ratios = run['highest']['norm_ratio']
        growth.semilogy(ratios, color=R_COLORS[r], label=f'$r={r}$')
    growth.axhline(1, color='.45', ls=':', lw=1)
    growth.set(title='Highest mode on the fixed grid', xlabel='Step $n$',
               ylabel=r'$\|U^n\|_{2,h}/\|U^0\|_{2,h}$')
    growth.legend()
    save(fig, root, 'lecture_mode_refinement')

    save(refinement_figure(results['refinement_1d'], METHODS), root, 'lecture_rod_convergence')
    save(refinement_figure(results['refinement_2d'], ('FTCS','CN')), root, 'lecture_plate_convergence')

    for signed, name in ((False, 'decay'), (True, 'oscillation')):
        fig, axes = pair(height=3.3)
        for ax, r in zip(axes, (.51 if signed else .49, 10.)):
            series = [v for v in d['1d']['mode'] if v['r'] == r]
            exact = np.array(series[0]['exact'])
            vals = exact if signed else np.where(exact > 1e-12, exact, np.nan)
            ax.plot(np.arange(len(exact)), vals, ':', color='.25', marker='.', label='Exact grid evolution')
            for v in series:
                method = v['method']
                values = np.array(v['signed'])
                values = values if signed else np.where(np.abs(values) > 1e-12, np.abs(values), np.nan)
                ax.plot(np.arange(len(values)), values, color=COLORS[method],
                        marker=MARKERS[method], ms=4, label=method)
            if signed:
                ax.axhline(0,color='.45',lw=.8)
                if r == 10:
                    ax.set_yscale('symlog', linthresh=1)
                ax.set_ylabel('Signed mode amplitude')
            else:
                ax.set_yscale('log')
                ax.set_ylabel('Magnitude of mode amplitude')
            ax.set(title=f'$r={r:g}$', xlabel='Step $n$')
            ax.legend(fontsize=8)
        save(fig, root, 'lecture_'+name)

    fig, axes = pair(height=3.25)
    for ax, key, label in zip(axes, ('minimum','maximum'), ('Minimum', 'Maximum')):
        for method, shift in zip(METHODS, (-.20, 0., .20)):
            rows = [v for v in d['1d']['spike'] if v['method'] == method]
            ax.scatter(np.arange(3)+shift, [v[key][1] for v in rows], s=45, marker=MARKERS[method],
                       color=COLORS[method], label=method, zorder=3)
        ax.axhline(0, color='.35', lw=.9)
        if key == 'maximum':
            ax.axhline(1, color='.35', lw=.9, ls=':')
            ax.set_yscale('symlog', linthresh=1)
            ax.set_ylim(-.08, 16)
        else:
            ax.set_yscale('symlog', linthresh=.025)
            ax.set_ylim(-27, .04)
        ax.set(xticks=range(3), xticklabels=['0.49','0.51','10'], xlabel='$r$',
               ylabel=f'{label} temperature', title=f'{label} after one step', xlim=(-.45,2.45))
        ax.legend(fontsize=8)
    save(fig, root, 'lecture_extrema')

    with np.load(root/'data/smooth_fields.npz') as z:
        g = Grid(int(z['N']), 2)
        fig, axes = plt.subplots(1, 3, figsize=(9, 2.9), layout='constrained')
        for ax, state, label in zip(axes, (smooth(g), z['FTCS'], z['CN']),
                                    ('Initial plate', 'FTCS at $T=0.05$', 'CN at $T=0.05$')):
            im = ax.imshow(g.padded(state).T, origin='lower', extent=(0,1,0,1),
                           cmap='inferno', vmin=0, vmax=1)
            ax.plot(.5,.5,'+',color='white',ms=7)
            ax.grid(False)
            ax.set(title=label, xlabel='$x$', ylabel='$y$')
        fig.colorbar(im, ax=axes, label='Temperature', shrink=.82)
        save(fig, root, 'lecture_plate')
