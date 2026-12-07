"""Experiments with explicit reference objects and falsifiable checks."""
import csv
import json
import platform
import os
from pathlib import Path
from .benchmark import benchmark
from .studies import amplification, run_studies, study_checks
import numpy as np
import scipy
from .solver import Grid, solve, smooth, polynomial, l2, METHODS


def dump(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def errors(g,u,exact):
    e=u-exact
    return {'l2':l2(g,e),'linf':float(np.max(np.abs(e)))}


def refinement(dim):
    T=.05; spatial=[]; temporal=[]
    for method in METHODS:
        for n in (8,16,32,64):
            g=Grid(n,dim)
            # FTCS temporal error is < 4% of the spatial error on every mesh.
            r=.005/dim
            steps=int(np.ceil(T/(r*g.h*g.h))) if method!='CN' else 1000
            u=solve(g,method,smooth(g),T,steps)
            exact=smooth(g,T)
            semidiscrete=np.exp(g.eigenvalue((1,)*dim)*T)*g.mode((1,)*dim)
            space=l2(g,semidiscrete-exact)
            temporal_error=l2(g,u-semidiscrete)
            row=dict(method=method,dimension=dim,N=n,h=g.h,dt=T/steps,steps=steps,
                     spatial_component=space,temporal_component=temporal_error,
                     contamination_ratio=temporal_error/space,**errors(g,u,exact))
            if n==64:
                half=solve(g,method,smooth(g),T,steps*2)
                row['dt_halving_change_relative_to_total_error']=l2(g,half-u)/row['l2']
            spatial.append(row)
        # Polynomial manufactured solution is differentiated exactly in space.
        # Thus the temporal test satisfies separation without an enormous grid.
        g=Grid(16,dim); phi,source=polynomial(g); Tt=.1
        step_counts=(128,256,512,1024) if method!='CN' else (4,8,16,32)
        for steps in step_counts:
            u=solve(g,method,phi,Tt,steps,source)
            temporal.append(dict(method=method,dimension=dim,N=g.n,dt=Tt/steps,steps=steps,
                                 **errors(g,u,np.exp(-Tt)*phi)))
    orders={}
    for method in METHODS:
        s=[r for r in spatial if r['method']==method]
        t=[r for r in temporal if r['method']==method]
        orders[method]={}
        for norm in ('l2','linf'):
            orders[method]['space_'+norm]=float(np.polyfit(np.log([r['h'] for r in s][-3:]),np.log([r[norm] for r in s][-3:]),1)[0])
            orders[method]['time_'+norm]=float(np.polyfit(np.log([r['dt'] for r in t][-3:]),np.log([r[norm] for r in t][-3:]),1)[0])
    return {'spatial':spatial,'temporal':temporal,'orders':orders}


def stability():
    result=[]
    for dim in (1,2):
        g=Grid(32,dim)
        for r in ((.49,.51) if dim==1 else (.24,.26)):
            dt=r*g.h*g.h
            for name,modes in [('lowest',(1,)*dim),('highest',(g.n-1,)*dim)]:
                v=g.mode(modes)
                for method in METHODS:
                    u,hist=solve(g,method,v,60*dt,60,record=True,allow_unstable=True)
                    z=dt*g.eigenvalue(modes)
                    amp=amplification(method,z)
                    measured=np.array([l2(g,w)/l2(g,v) for w in hist])
                    predicted=np.abs(amp)**np.arange(61)
                    result.append(dict(dimension=dim,method=method,mode=name,r=r,
                                       amplification=float(amp),norm_ratio=measured.tolist(),
                                       prediction=predicted.tolist(),
                                       prediction_max_error=float(np.max(np.abs(measured-predicted)))))
    return result


def dynamics(data_dir):
    g=Grid(48,2)
    x,y=g.coords
    initial=(((x-.5)**2+(y-.5)**2)<.12**2).astype(float).ravel()
    T=.03; steps=int(np.ceil(T/(.2*g.h*g.h)))
    series={}
    save_indices=np.unique(np.round(np.linspace(0,steps,5)).astype(int))
    for method in METHODS:
        u,hist=solve(g,method,initial,T,steps,record=True)
        series[method]=dict(time=np.linspace(0,T,steps+1).tolist(),
                            energy=(.5*g.h**2*np.sum(hist*hist,axis=1)).tolist(),
                            minimum=np.minimum(0,hist.min(axis=1)).tolist(),
                            maximum=np.maximum(0,hist.max(axis=1)).tolist(),
                            heat=(g.h**2*hist.sum(axis=1)).tolist())
        np.savez_compressed(data_dir/f'pulse_{method}.npz',N=g.n,time=np.linspace(0,T,steps+1)[save_indices],
                            states=hist[save_indices],indices=save_indices)
    # Large time step: a nonnegative one-node spike excites high frequencies.
    g=Grid(32,2); v=np.zeros(g.shape); v[15,15]=1; v=v.ravel()
    dt=10*g.h*g.h
    u,hist=solve(g,'CN',v,12*dt,12,record=True)
    np.savez_compressed(data_dir/'cn_spike.npz',N=g.n,states=hist,time=np.arange(13)*dt)
    series['cn_spike']=dict(r=10,dt=dt,minimum=hist.min(axis=1).tolist(),
                            energy=(.5*g.h**2*np.sum(hist*hist,axis=1)).tolist())
    # Smooth field and signed error for both methods on identical grid/time steps.
    g=Grid(48,2); T=.05; steps=int(np.ceil(T/(.2*g.h*g.h)))
    fields={'N':g.n,'T':T,'steps':steps,'exact':smooth(g,T)}
    for method in METHODS:
        fields[method]=solve(g,method,smooth(g),T,steps)
    np.savez_compressed(data_dir/'smooth_fields.npz',**fields)
    return series


def run_all(root, *, skip_cost=False):
    data=root/'data'; data.mkdir(parents=True,exist_ok=True)
    results={}
    for dim in (1,2):
        print(f'Running {dim}D separated refinements...',flush=True)
        results[f'refinement_{dim}d']=refinement(dim)
    print('Running stability and physical diagnostics...',flush=True)
    results['stability']=stability()
    results['dynamics']=dynamics(data)
    results['studies']=run_studies(data)
    if skip_cost:
        previous = data/'results.json'
        results['cost'] = json.loads(previous.read_text()).get('cost') if previous.exists() else None
    else:
        print('Measuring matched-accuracy costs...',flush=True)
        results['cost'] = benchmark()
    results['environment']={'python':platform.python_version(),'platform':platform.platform(),
                            'processor':platform.processor(),'numpy':np.__version__,'scipy':scipy.__version__,
                            'clock':'perf_counter','all_quantities':'dimensionless','N':'subintervals per axis'}
    results['environment']['thread_settings'] = {key: os.environ.get(key) for key in
        ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')}
    checks=study_checks(results['studies'])
    for dim in (1,2):
        ref=results[f'refinement_{dim}d']
        for method in METHODS:
            orders=ref['orders'][method]
            checks[f'{dim}d_{method}_space_order']=all(1.85<orders['space_'+norm]<2.15 for norm in ('l2','linf'))
            expected=1 if method!='CN' else 2
            checks[f'{dim}d_{method}_time_order']=all(abs(orders['time_'+norm]-expected)<.15 for norm in ('l2','linf'))
        checks[f'{dim}d_spatial_separation']=max(r['contamination_ratio'] for r in ref['spatial'])<.05
    checks['amplification_identity']=max(r['prediction_max_error'] for r in results['stability'])<1e-8
    for method in METHODS:
        d=results['dynamics'][method]
        checks[method+'_pulse_energy_decay']=max(np.diff(d['energy']))<1e-12
        checks[method+'_pulse_bounds']=min(d['minimum'])>=-1e-12 and max(d['maximum'])<=1+1e-12
    checks['cn_spike_negative']=min(results['dynamics']['cn_spike']['minimum'])<-.01
    checks['cn_spike_energy_decay']=max(np.diff(results['dynamics']['cn_spike']['energy']))<1e-12
    results['acceptance_checks']={k:bool(v) for k,v in checks.items()}
    if not all(checks.values()):
        raise AssertionError('Failed acceptance checks: '+str([k for k,v in checks.items() if not v]))
    dump(data/'results.json',results)
    for dim in (1,2):
        for study in ('spatial','temporal'):
            rows=results[f'refinement_{dim}d'][study]
            fields=list(dict.fromkeys(k for r in rows for k in r))
            with (data/f'{study}_{dim}d.csv').open('w',newline='',encoding='utf-8') as f:
                w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    studies = results['studies']
    for dim in (1,2):
        evidence = studies[f'{dim}d']
        write_csv(data/f'ftcs_mode_refinement_{dim}d.csv', evidence['mode_refinement'])
        write_csv(data/f'fidelity_{dim}d.csv', [
            dict(method=row['method'], r=row['r'], step=i,
                 **{k: row[k][i] for k in ('minimum','maximum','center','energy')})
            for row in evidence['spike'] for i in range(len(row['minimum']))])
    write_csv(data/'ftcs_spectrum.csv', studies['spectrum'])
    write_csv(data/'rod_time_errors.csv', studies['rod_time_errors'])
    write_csv(data/'rod_fixed_ratio_errors.csv', studies['rod_fixed_ratio_errors'])
    write_csv(data/'rod_modes.csv', [
        dict(r=row['r'], mode=mode, step=i, amplitude=a,
             predicted=row[mode]['predicted'][i], norm_ratio=row[mode]['norm_ratio'][i],
             max_ratio=row[mode]['max_ratio'][i])
        for row in studies['boundary'] for mode in ('smooth','highest')
        for i,a in enumerate(row[mode]['signed'])])
    if not skip_cost:
        write_cost_tables(data, results['cost'])
    print(f'All {len(checks)} experimental acceptance checks passed.',flush=True)
    return results


def write_csv(path, rows, omit=()):
    fields = list(dict.fromkeys(k for row in rows for k in row if k not in omit))
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def write_cost_tables(data, cost):
    candidates = cost['candidates']
    write_csv(data/'cost_accuracy.csv', candidates, omit=('timings_seconds',))
    write_csv(data/'matched_choices.csv', cost['selected'], omit=('timings_seconds',))
    write_csv(data/'timing_samples.csv', [
        dict(dimension=r['dimension'], method=r['method'], N=r['N'], steps=r['steps'],
            repetition=i, batch_count=r['batch_count'], seconds=seconds)
        for r in candidates for i,seconds in enumerate(r.get('timings_seconds',[]),1)])
