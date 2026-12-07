"""Figures are regenerated from saved evidence, never hand-entered results."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from .solver import Grid, METHODS
from .presentation_plots import COLORS, MARKERS, make_presentation_plots

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,
                     'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':180,
                     'pdf.fonttype':42,'axes.grid':True,'grid.alpha':.2})


def save(fig,root,name):
    fig.savefig(root/'figures'/f'{name}.pdf',bbox_inches='tight')
    fig.savefig(root/'figures'/f'{name}.png',bbox_inches='tight')
    plt.close(fig)


def make_plots(root):
    (root/'figures').mkdir(exist_ok=True)
    res=json.loads((root/'data/results.json').read_text())
    for dim in (1,2):
        ref=res[f'refinement_{dim}d']
        for study,xkey,xlabel in [('spatial','h','Grid spacing h'),('temporal','dt','Time step Δt')]:
            fig,axs=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
            for method in METHODS:
                if method not in ref['orders']:
                    continue
                rows=[r for r in ref[study] if r['method']==method]
                for ax,norm,title in zip(axs,('l2','linf'),('Discrete L² error','Maximum nodal error')):
                    key=('space_' if study=='spatial' else 'time_')+norm
                    order=ref['orders'][method][key]
                    ax.loglog([r[xkey] for r in rows],[r[norm] for r in rows],MARKERS[method]+'-',color=COLORS[method],label=f'{method}, p={order:.2f}')
                    ax.set(xlabel=xlabel,ylabel=title,title=title);ax.legend(fontsize=9)
                    if study=='spatial':
                        ax.set_xticks([1/64,1/32,1/16,1/8],['1/64','1/32','1/16','1/8'])
                        ax.xaxis.set_minor_formatter(NullFormatter())
            save(fig,root,f'{study}_{dim}d')
    # Compact accuracy evidence for the talk; full norm plots remain available.
    fig,axs=plt.subplots(1,2,figsize=(9,3.1),layout='constrained')
    for ax,study,xkey,xlabel in zip(axs,('spatial','temporal'),('h','dt'),
                                  ('Grid spacing h','Time step')):
        for method in ('FTCS','CN'):
            rows=[v for v in res['refinement_2d'][study] if v['method']==method]
            ax.loglog([v[xkey] for v in rows],[v['l2'] for v in rows],
                      'o-' if method=='FTCS' else 's--',color=COLORS[method],label=method)
        ax.set(xlabel=xlabel,ylabel='Discrete L2 error',title=f'2D {study} refinement')
        ax.legend(fontsize=9)
        if study=='spatial':
            ax.set_xticks([1/64,1/32,1/16,1/8],['1/64','1/32','1/16','1/8'])
            ax.xaxis.set_minor_formatter(NullFormatter())
    save(fig,root,'refinement_summary')
    fig,axs=plt.subplots(1,2,figsize=(9,3.6),layout='constrained')
    for dim,ax in zip((1,2),axs):
        for r in res['stability']:
            if r['dimension']!=dim or r['method']!='FTCS':continue
            label=f"r={r['r']}, {r['mode']} mode"
            color='#B9453F' if r['r']>(.5/dim) else '#287D72'
            ax.semilogy(range(61),r['norm_ratio'],color=color,ls='-' if r['mode']=='highest' else '--',label=label)
            ax.plot(range(0,61,10),r['prediction'][::10],'o',mfc='none',mec=color,ms=5)
        ax.set(xlabel='Time-step index',ylabel='L² norm / initial L² norm',title=f'{dim}D FTCS, N=32');ax.legend(fontsize=8)
    save(fig,root,'stability_modes')
    fig,ax=plt.subplots(figsize=(8.8,2.9),layout='constrained')
    z=np.linspace(0,8,400)
    ax.plot(z,1-z,label='FTCS: 1 - z',color=COLORS['FTCS'])
    ax.plot(z,(1-z/2)/(1+z/2),label='CN: (1 - z/2)/(1 + z/2)',color=COLORS['CN'])
    ax.plot(z,np.exp(-z),label='Exact mode decay: exp(-z)',color='black',ls=':')
    ax.axhline(0,color='gray',lw=.7);ax.axhline(-1,color='gray',lw=.7)
    ax.axvline(2,color='gray',lw=.7,ls=':')
    ax.set(xlabel=r'$z=|\lambda|\,\Delta t$',ylabel='Signed amplification g',
           ylim=(-1.2,1.05),xlim=(0,8))
    ax.legend(fontsize=9,loc='upper right')
    save(fig,root,'modal_amplification')
    fig,axs=plt.subplots(1,2,figsize=(9,3.6),layout='constrained')
    z=np.linspace(0,8,400)
    axs[0].plot(z,1-z,label='FTCS',color=COLORS['FTCS'])
    axs[0].plot(z,(1-z/2)/(1+z/2),label='CN',color=COLORS['CN'])
    axs[0].plot(z,np.exp(-z),label='Exact',color='black',ls=':')
    axs[0].axhline(0,color='gray',lw=.7);axs[0].axhline(-1,color='gray',lw=.7)
    axs[0].set(xlabel='z = |λₕ| Δt',ylabel='Signed amplification',ylim=(-1.5,1.05),title='One time step of an eigenmode');axs[0].legend()
    spike=res['dynamics']['cn_spike']
    axs[1].plot(range(13),spike['minimum'],'s-',color=COLORS['CN'],label='Minimum interior value')
    axs[1].axhline(0,color='gray',lw=.8)
    axs[1].set(xlabel='Time-step index',ylabel='Temperature',title='CN, nonnegative spike, r=10');axs[1].legend(fontsize=8)
    save(fig,root,'cn_oscillation')
    fig,axs=plt.subplots(1,2,figsize=(9,3.5),layout='constrained')
    axs[0].plot(range(13),spike['minimum'],'s-',color=COLORS['CN'])
    axs[0].axhline(0,color='gray',lw=.8)
    axs[0].annotate(f"First step: {spike['minimum'][1]:.3f}",
                    (1,spike['minimum'][1]),xytext=(3,-.72),
                    arrowprops={'arrowstyle':'->','color':'gray'})
    axs[0].set(xlabel='Time-step index',ylabel='Minimum temperature',
               title='Temperature bound fails',ylim=(-.94,.07))
    energy=np.asarray(spike['energy'])
    axs[1].plot(range(13),energy/energy[0],'o-',color='#287D72')
    axs[1].set(xlabel='Time-step index',ylabel=r'$E_h^n/E_h^0$',
               title='Energy still decreases',ylim=(0,1.05))
    save(fig,root,'cn_spike_diagnostics')
    z=np.load(root/'data/cn_spike.npz');g=Grid(int(z['N']),2)
    fig,axs=plt.subplots(1,3,figsize=(9,3.2),layout='constrained')
    for ax,i in zip(axs,(0,1,2)):
        im=ax.imshow(g.padded(z['states'][i]).T,origin='lower',extent=[0,1,0,1],vmin=-1,vmax=1,cmap='RdBu_r')
        ax.set(title=f'Step {i} (centre zoom)',xlabel='x',ylabel='y',xlim=(.35,.65),ylim=(.35,.65));ax.grid(False)
    fig.colorbar(im,ax=axs,label='Temperature',shrink=.8)
    save(fig,root,'cn_spike_maps')
    z=np.load(root/'data/pulse_CN.npz');g=Grid(int(z['N']),2)
    fig,axs=plt.subplots(1,4,figsize=(10,3),layout='constrained')
    for ax,i in zip(axs,(0,1,2,4)):
        im=ax.imshow(g.padded(z['states'][i]).T,origin='lower',extent=[0,1,0,1],vmin=0,vmax=1,cmap='inferno')
        ax.set(title=f"t={z['time'][i]:.3f}",xlabel='x',ylabel='y');ax.grid(False)
    fig.colorbar(im,ax=axs,label='Temperature',shrink=.8)
    save(fig,root,'pulse_evolution')
    fig,axs=plt.subplots(1,3,figsize=(10,3.3),layout='constrained')
    for method in METHODS:
        if method not in res['dynamics']:
            continue
        d=res['dynamics'][method]
        style = {'FTCS':'-', 'BTCS':'-.', 'CN':'--'}[method]
        axs[0].semilogy(d['time'],np.asarray(d['energy'])/d['energy'][0],color=COLORS[method],label=method,ls=style)
        axs[1].plot(d['time'],d['maximum'],color=COLORS[method],label=method,ls=style)
        axs[1].plot(d['time'],d['minimum'],color=COLORS[method],ls=style)
        axs[2].plot(d['time'],np.asarray(d['heat'])/d['heat'][0],color=COLORS[method],label=method,ls=style)
    axs[1].text(.011,.9,'Upper curves: maxima',fontsize=8)
    axs[1].text(.008,.045,'Minima = 0 (walls included)',fontsize=8)
    axs[1].set_ylim(-.04,1.07)
    for ax,title,ylabel in zip(axs,['Energy decay','Temperature bounds','Heat leaves the boundary'],
                             [r'$E_h(t)/E_h(0)$','Minimum / maximum',r'$H_h(t)/H_h(0)$']):
        ax.set(xlabel='Time',ylabel=ylabel,title=title);ax.legend(fontsize=8)
    save(fig,root,'fidelity_diagnostics')
    z=np.load(root/'data/smooth_fields.npz');g=Grid(int(z['N']),2)
    fig,axs=plt.subplots(1,3,figsize=(9,3.2),layout='constrained')
    for ax,key in zip(axs,('exact','FTCS','CN')):
        im=ax.imshow(g.padded(z[key]).T,origin='lower',extent=[0,1,0,1],vmin=0,vmax=.4,cmap='inferno')
        ax.set(title=key,xlabel='x',ylabel='y');ax.grid(False)
    fig.colorbar(im,ax=axs,label='Temperature',shrink=.8)
    save(fig,root,'smooth_fields')
    fig,axs=plt.subplots(1,2,figsize=(8,3.4),layout='constrained')
    lim=max(np.max(np.abs(z[k]-z['exact'])) for k in ('FTCS','CN'))
    for ax,key in zip(axs,('FTCS','CN')):
        im=ax.imshow(g.padded(z[key]-z['exact']).T,origin='lower',extent=[0,1,0,1],vmin=-lim,vmax=lim,cmap='RdBu_r')
        ax.set(title=key,xlabel='x',ylabel='y');ax.grid(False)
    fig.colorbar(im,ax=axs,label='Signed nodal error',shrink=.8,format='%.1e')
    save(fig,root,'smooth_errors')
    if res.get('cost'):
        make_cost_plots(root, res['cost'])
    if 'studies' in res:
        make_presentation_plots(root, res, save)
    # Geometry explains the 2D stencil and the fixed boundaries without artwork.
    fig,axs=plt.subplots(1,2,figsize=(8,3.3),layout='constrained')
    g=Grid(32,2)
    im=axs[0].imshow(g.padded(g.mode((1,1))).T,origin='lower',extent=[0,1,0,1],cmap='inferno',vmin=0,vmax=1)
    axs[0].set(title='Initial temperature: sin(πx) sin(πy)',xlabel='x',ylabel='y');axs[0].grid(False)
    pts=[(0,0),(1,0),(-1,0),(0,1),(0,-1)]
    for x,y in pts:
        axs[1].plot(x,y,'o',color='#285AA8',ms=11)
        axs[1].text(x,y+.18,'−4' if (x,y)==(0,0) else '+1',ha='center',fontsize=13)
    axs[1].plot([-1,1],[0,0],color='gray',lw=1,zorder=0);axs[1].plot([0,0],[-1,1],color='gray',lw=1,zorder=0)
    axs[1].set(xlim=(-1.6,1.6),ylim=(-1.5,1.6),title='Five-point Laplacian weights / h²',aspect='equal');axs[1].axis('off')
    save(fig,root,'model_stencil')
    return res

def make_cost_plots(root, cost):
    # Older records contain plate-only timings and no explicit stability flag.
    candidates = cost['candidates']
    for dim in sorted({r.get('dimension',2) for r in candidates}):
        rows = [r for r in candidates if r.get('dimension',2)==dim and r.get('stable',True)]
        fig, ax = plt.subplots(figsize=(8,3.6), layout='constrained')
        for method in METHODS:
            method_rows = [r for r in rows if r['method']==method]
            if method_rows:
                ax.loglog([r['median_seconds']*1000 for r in method_rows],
                          [r['l2'] for r in method_rows], MARKERS[method], alpha=.65,
                          color=COLORS[method], label=method)
        for target in (1e-3,1e-4):
            ax.axhline(target, color='.4', ls=':', lw=1)
        ax.set(xlabel='Median full solve (ms)', ylabel='Discrete L² error',
               title=f'{dim}D two-mode benchmark at T=0.05')
        ax.legend()
        save(fig, root, 'cost_accuracy' if dim==2 else 'cost_accuracy_1d')
        selected = [r for r in cost['selected']
                    if r.get('dimension',2)==dim and r.get('found',True)]
        fig, axes = plt.subplots(1,2,figsize=(9,3.4),layout='constrained',sharey=True)
        for ax, spike in zip(axes, (False, True)):
            entries = [r for r in selected if r.get('require_spike',False)==spike]
            for i,target in enumerate((1e-3,1e-4)):
                for j,method in enumerate(METHODS):
                    row = next((r for r in entries if r['target']==target and r['method']==method), None)
                    if row:
                        x = i+(j-1)*.24
                        med = row['median_seconds']*1000
                        q1 = row.get('q1_seconds',row['median_seconds'])*1000
                        q3 = row.get('q3_seconds',row['median_seconds'])*1000
                        ax.bar(x,med,yerr=[[med-q1],[q3-med]],width=.22,
                               color=COLORS[method],label=method if i==0 else None)
            ax.set(xticks=[0,1],xticklabels=['$10^{-3}$','$10^{-4}$'],
                   xlabel='Error target',title='Accuracy and spike bound' if spike else 'Accuracy')
        axes[0].set_ylabel('Median full solve (ms)')
        axes[0].legend()
        save(fig, root, 'matched_cost' if dim==2 else 'matched_cost_1d')
        if 'sweep' not in candidates[0]:
            continue
        fig, axes = plt.subplots(1,3,figsize=(10,3.3),layout='constrained')
        for method in METHODS:
            selected = sorted((r for r in rows if r['method']==method and r['N']==32 and r['sweep']),
                              key=lambda row: row['r'])
            for ax,key in zip(axes, ('median_seconds','l2','spike_minimum')):
                value = [r[key]*1000 if key=='median_seconds' else r[key] for r in selected]
                ax.semilogx([r['r'] for r in selected],value,MARKERS[method]+'-',
                            ms=4,color=COLORS[method],label=method)
        for ax,label in zip(axes,('Median solve (ms)','Final L² error','First-step minimum')):
            ax.axvline(1/(2*dim),color='.3',ls=':',label='Uniform FTCS limit')
            ax.axvline(1/(2*dim*np.cos(np.pi/64)**2),color='.5',ls='--')
            ax.set(xlabel='Actual r',ylabel=label)
        axes[0].set_yscale('log')
        axes[1].set_yscale('log')
        axes[0].legend(fontsize=8)
        save(fig, root, f'cost_stability_{dim}d')
