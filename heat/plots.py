"""Figures are regenerated from saved evidence, never hand-entered results."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
from .solver import Grid

COLORS={'FTCS':'#D97732','CN':'#285AA8'}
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
            for method in ('FTCS','CN'):
                rows=[r for r in ref[study] if r['method']==method]
                for ax,norm,title in zip(axs,('l2','linf'),('Discrete L² error','Maximum nodal error')):
                    key=('space_' if study=='spatial' else 'time_')+norm
                    order=ref['orders'][method][key]
                    ax.loglog([r[xkey] for r in rows],[r[norm] for r in rows],'o-' if method=='FTCS' else 's--',color=COLORS[method],label=f'{method}, p={order:.2f}')
                    ax.set(xlabel=xlabel,ylabel=title,title=title);ax.legend(fontsize=9)
                    if study=='spatial':
                        ax.set_xticks([1/64,1/32,1/16,1/8],['1/64','1/32','1/16','1/8'])
                        ax.xaxis.set_minor_formatter(NullFormatter())
            save(fig,root,f'{study}_{dim}d')
    fig,axs=plt.subplots(1,2,figsize=(9,3.6),layout='constrained')
    for dim,ax in zip((1,2),axs):
        for r in res['stability']:
            if r['dimension']!=dim or r['method']!='FTCS':continue
            label=f"r={r['r']}, {r['mode']} mode"
            color='#B9453F' if r['r']>(.5/dim) else '#287D72'
            ax.semilogy(range(61),r['norm_ratio'],color=color,ls='-' if r['mode']=='highest' else '--',label=label)
        ax.set(xlabel='Time-step index',ylabel='L² norm / initial L² norm',title=f'{dim}D FTCS, N=32');ax.legend(fontsize=8)
    save(fig,root,'stability_modes')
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
    for method in ('FTCS','CN'):
        d=res['dynamics'][method]
        axs[0].semilogy(d['time'],d['energy'],color=COLORS[method],label=method,ls='-' if method=='FTCS' else '--')
        axs[1].plot(d['time'],d['maximum'],color=COLORS[method],label=method,ls='-' if method=='FTCS' else '--')
        axs[2].plot(d['time'],d['heat'],color=COLORS[method],label=method,ls='-' if method=='FTCS' else '--')
    for ax,title,ylabel in zip(axs,['Energy decay','Maximum principle','Heat leaves the boundary'],['½ h² Σ U²','Maximum temperature','h² Σ U']):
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
    fig,ax=plt.subplots(figsize=(8,3.6),layout='constrained')
    for method in ('FTCS','CN'):
        rows=[r for r in res['cost']['candidates'] if r['method']==method]
        ax.loglog([r['median_seconds'] for r in rows],[r['l2'] for r in rows], 'o' if method=='FTCS' else 's',color=COLORS[method],alpha=.65,label=method)
    for tol in (1e-3,1e-4):
        ax.axhline(tol,color='gray',ls=':',lw=1)
    ax.set(xlabel='Median setup + full integration time (seconds)',ylabel='Discrete L² error',title='2D two-mode benchmark, T=0.05');ax.legend()
    save(fig,root,'cost_accuracy')
    fig,ax=plt.subplots(figsize=(8,3.5),layout='constrained')
    for i,target in enumerate((1e-3,1e-4)):
        for j,method in enumerate(('FTCS','CN')):
            r=next(r for r in res['cost']['selected'] if r['method']==method and r['target']==target)
            x=i+(j-.5)*.3
            ax.bar(x,r['median_seconds']*1000,width=.28,color=COLORS[method],label=method if i==0 else None)
            ax.annotate(f"N={r['N']}\n{r['steps']} steps",(x,r['median_seconds']*1000),xytext=(0,4),textcoords='offset points',ha='center',fontsize=9)
    ax.set_xticks([0,1],['L² error ≤ 10⁻³','L² error ≤ 10⁻⁴'])
    ax.set(ylabel='Median time (milliseconds)',title='Fastest passing candidate in the tested grid');ax.margins(y=.35);ax.legend()
    save(fig,root,'matched_cost')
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
