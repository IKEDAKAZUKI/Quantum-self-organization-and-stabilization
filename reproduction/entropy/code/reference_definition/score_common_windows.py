#!/usr/bin/env python3
"""Score matched-endpoint entropy lower bounds from exact physical histories.

Independent trajectory IDs are the sampling units. Model and window selection
uses validation IDs only. Outputs retain every candidate before selection.
"""
from pathlib import Path
import argparse, json, time
from functools import lru_cache
import numpy as np
import pandas as pd
from reference_probabilities import occupation_reference, phase_transition, exact_label_entropy

ROOT = Path(__file__).resolve().parent
FIELDS = ('S', 'SE', 'N', 'E')
LOG2 = np.log(2.)


def labels(state):
    s, h = state[1:]
    return np.where(h == 1, np.where(s == 0, 4, 3),
                    np.where(s == 0, 2, np.where(s > 0, 0, 1)))


def phase_scores(start_state, final_state, dt, lam, unconditional):
    p = phase_transition(dt, lam).copy()
    if unconditional:
        p[:] = (p @ np.array([.5,.5,0.,0.,0.]))[:,None]
    ps = np.array([p[0]+p[3]/2,p[1]+p[3]/2,p[2]+p[4]])
    pe = np.array([p[:3].sum(0),p[3:].sum(0)])
    pl = np.array([ps[:2].sum(0),ps[2]])
    ls = -np.log(np.maximum(ps,1e-300))
    lse = -np.log(np.maximum(p,1e-300))
    le = -np.log(np.maximum(pe,1e-300))
    ll = -np.log(np.maximum(pl,1e-300))
    cost_s = np.array([ls[0],ls[1],ls[2],.5*(ls[0]+ls[1]),ls[2]])
    cost_se = lse.copy()
    cost_se[3] += LOG2
    cost_n = np.array([ll[0],ll[0],ll[1],ll[0],ll[1]])
    cost_e = np.array([le[0],le[0],le[0],le[1],le[1]])
    counts = np.bincount(labels(start_state)*5+labels(final_state),minlength=25).reshape(5,5).T
    counts = counts / final_state.shape[-1]
    return {k:float(np.sum(cost*counts)) for k,cost in
            [('S',cost_s),('SE',cost_se),('N',cost_n),('E',cost_e)]}


@lru_cache(maxsize=256)
def reference_logp(alpha, base, dt):
    body, escape, tail = occupation_reference(alpha,base,dt,80)
    displacement = np.arange(-200,201)
    pbar = np.where(np.abs(displacement)<=80,
                    body[np.clip(displacement+80,0,160)] + escape + tail,
                    escape + tail)
    return -np.log(np.maximum(pbar,1e-300))


def frozen_rates(state, nx, ny):
    n,s,h = state
    u = (.01*(n.astype(float)-.5*(s==0))).reshape(ny,nx)
    h = h.reshape(ny,nx)
    activity = u*u
    activated = np.zeros_like(activity)
    for axis in (0,1):
        for shift in (-1,1):
            activity = activity + np.roll(u*u,shift,axis=axis)
            activated = activated + np.roll(h,shift,axis=axis)
    z4 = (activity/(5*.1))**4
    return np.maximum(.002,.002*z4/(1+z4)+.08*activated/4).ravel()


def score_trajectory(path, source, output):
    z = np.load(path)
    case = path.parent.name
    wpath = source/'windows'/case/path.name
    if not wpath.exists():
        return None
    with np.load(wpath) as packed:
        w = {k:packed[k] for k in packed.files}
    wp = json.loads((source/'window_plan.json').read_text())
    candidates = wp['field_reference_candidates']
    ident = int(z['trajectory_id'])
    family = str(z['family'])
    protocol = str(z['protocol'])
    role = 'train' if ident%8<2 else ('validation' if ident%8<4 else 'evaluation')
    times,states = z['times'],z['states']
    nx,ny = int(z['nx']),int(z['ny'])
    m = states.shape[-1]
    if m != nx*ny:
        raise ValueError('Geometry metadata required for nonstandard lattice')
    rows = []
    for wi in range(len(w['window_ids'])):
        start,end = map(float,(w['start_times'][wi],w['end_times'][wi]))
        dt = round(end-start,12)
        ti = int(np.argmin(np.abs(times-end)))
        if abs(times[ti]-end)>1e-10:
            raise ValueError('Mismatched endpoint')
        initial = w['start_states'][wi]
        final = states[ti]
        common = dict(family=family,protocol=protocol,trajectory_id=ident,role=role,
                      t=end,start_time=start,dt=dt,window_id=int(w['window_ids'][wi]),
                      activated_fraction=float(final[2].mean()),leakage=float((final[1]==0).mean()))
        if w['kind'][wi] == 0:
            lam = 0. if protocol=='no_environment' else .002
            phase = phase_scores(initial,final,dt,lam,start==0.)
            displacement = final[0].astype(int)-initial[0].astype(int)
            histogram = np.bincount(displacement+200,minlength=401)/m
            for ci,reference in enumerate(candidates):
                alpha,base = reference['alpha'],reference['base']
                ce_index = float(np.dot(histogram,reference_logp(alpha,base,dt)))
                k_field = float(w['kfield'][wi,ci]/m)
                k_env = float(w['kenv_const'][wi]/m)
                path_kl = k_field + k_env
                lower_s = ce_index+phase['S']-path_kl
                if protocol=='no_environment':
                    lower_s = ce_index+exact_label_entropy(end)-path_kl
                rows.append(common | dict(target='system',reference_id=ci,alpha=alpha,base=base,
                            cross_index=ce_index,cross_S=ce_index+phase['S'],cross_SE=ce_index+phase['SE'],
                            cross_N=ce_index+phase['N'],path_KL=path_kl,field_KL=k_field,environment_KL=k_env,
                            lower_S=lower_s,lower_SE=lower_s if protocol=='no_environment' else ce_index+phase['SE']-path_kl,
                            lower_N=ce_index+phase['N']-path_kl,lower_E=phase['E']-path_kl))
        elif protocol=='autonomous':
            inactive = initial[2] == 0
            if np.any((~inactive)&(final[2]==0)):
                raise ValueError('Register reversed')
            for ci,rate in enumerate([np.full(m,.002), frozen_rates(initial,nx,ny)]):
                x = rate * dt
                cross = np.where(inactive,
                                 np.where(final[2]==0,x,-np.log(-np.expm1(-x))),0).mean()
                kl = float(w['kenv_const' if ci==0 else 'kenv_frozen'][wi]/m)
                rows.append(common | dict(target='register',reference_id=ci,alpha=np.nan,base=np.nan,
                            cross_E=float(cross),path_KL=kl,environment_KL=kl,lower_E=float(cross-kl)))
    target = output/'per_trajectory'/case/(path.stem+'.csv.gz')
    target.parent.mkdir(exist_ok=True,parents=True)
    df = pd.DataFrame(rows)
    df.to_csv(target,index=False,compression='gzip')
    return len(df)


def summarize(output):
    files = sorted((output/'per_trajectory').rglob('*.csv.gz'))
    if not files:
        raise RuntimeError('No scored histories')
    allrows = pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
    validation = allrows.query("role=='validation' and trajectory_id>=8")
    selected = []
    raw_selected = []
    for (family,protocol,target,t),v in validation.groupby(['family','protocol','target','t'],sort=True):
        fields = ('S','SE','N') if target=='system' else ('E',)
        for field in fields:
            key = 'lower_'+field
            # Every candidate is fixed before evaluation. Choose using only
            # validation trajectories, including the conditional duration.
            means = v.groupby(['window_id','reference_id'])[key].mean()
            wi,ri = means.idxmax()
            choice = allrows[(allrows.family==family)&(allrows.protocol==protocol)&
                       (allrows.target==target)&(allrows.t==t)&(allrows.window_id==wi)&
                       (allrows.reference_id==ri)]
            e = choice.query("role=='evaluation' and trajectory_id>=8")
            if len(e)<2:
                continue
            estimate = float(e[key].mean())
            se = float(e[key].std(ddof=1)/np.sqrt(len(e)))
            first = e.iloc[0]
            selected.append(dict(family=family,protocol=protocol,target=field,t=t,
                lower_estimate=estimate,lower_clipped=max(0,estimate),mcse=se,
                evaluation_trajectories=len(e),validation_trajectories=len(v.trajectory_id.unique()),
                window_id=int(wi),reference_id=int(ri),dt=first.dt,alpha=first.alpha,base=first.base,
                validation_mean=float(means.max()),path_KL_mean=float(e.path_KL.mean())))
            r = e[['family','protocol','t','trajectory_id','role',key]].copy()
            r.columns = ['family','protocol','t','trajectory_id','role','score']
            r['target'] = field
            raw_selected.append(r)
    pd.DataFrame(selected).to_csv(output/'selected_lower_bounds.csv',index=False)
    pd.concat(raw_selected,ignore_index=True).to_csv(output/'selected_trajectory_scores.csv.gz',index=False,compression='gzip')
    allrows.groupby(['family','protocol','target','t','window_id','reference_id','role'],dropna=False).agg(
        trajectories=('trajectory_id','size'),mean_S=('lower_S','mean'),mean_SE=('lower_SE','mean'),
        mean_N=('lower_N','mean'),mean_E=('lower_E','mean'),mean_KL=('path_KL','mean')
        ).reset_index().to_csv(output/'candidate_comparison.csv.gz',index=False,compression='gzip')
    counts = allrows[['family','protocol','trajectory_id']].drop_duplicates().groupby(['family','protocol']).size()
    meta = dict(trajectory_counts={f'{f}_{p}':int(n) for (f,p),n in counts.items()},
        independent_units='complete physical trajectories',selection='IDs >=8, modulo8=2,3 only',
        evaluation='IDs >=8, modulo8=4,5,6,7 only',excluded_pilot_ids=list(range(8)),
        confidence='Monte Carlo SE, not simultaneous finite-sample confidence',
        normalization='all entropy and KL scores are per cell',
        zero_time='exact initial S=SE=ln2,N=E=0',
        conditional_reference='entropy lower bounds; cross scores here are not unconditional upper bounds',
        early_reference='start0 uses unbiased initial physical phase mixture',
        selected_rows=len(selected))
    (output/'lower_bound_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    return meta


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=ROOT.parent/'full_lattice')
    parser.add_argument('--output',type=Path,default=ROOT/'results')
    parser.add_argument('--limit',type=int)
    parser.add_argument('--case')
    parser.add_argument('--summarize',action='store_true')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    files=sorted((args.source/'trajectories').rglob('*.npz'))
    if args.case:
        files=[p for p in files if p.parent.name==args.case]
    if args.limit:
        files=files[:args.limit]
    count=0
    start=time.monotonic()
    for path in files:
        finished=args.source/'execution'/path.parent.name/(path.stem+'.json')
        if not finished.exists():
            continue
        target=args.output/'per_trajectory'/path.parent.name/(path.stem+'.csv.gz')
        if target.exists():
            continue
        scored=score_trajectory(path,args.source,args.output)
        if scored is not None:
            count+=1
        if count and count%16==0:
            print(f'Scored {count} new trajectories in {time.monotonic()-start:.1f}s',flush=True)
    print(f'Completed {count} new trajectory scores',flush=True)
    if args.summarize:
        print(json.dumps(summarize(args.output),indent=2),flush=True)


if __name__=='__main__':
    main()
