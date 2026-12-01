#!/usr/bin/env python3
"""Select conditional entropy bounds using validation histories only.

Also evaluates consequences of the factorized occupation/label reference.
Composite joint bounds retain separate parent-level components and covariance.
"""
from pathlib import Path
import argparse,json,math
import numpy as np
import pandas as pd
from scipy.special import xlogy

ROOT=Path(__file__).resolve().parent
LN2=float(np.log(2.))


def combination(items):
    """Mean and whole-parent SE of a linear combination of sample means."""
    mean=sum(c*float(a.mean()) for c,a in items)
    # Fixed membership groups make the variance estimate positive
    # semidefinite when, for example, one term has252 parents and another60.
    # Each group's contribution is n_g Var(sum_j c_j Y_ij/n_j).
    frame=pd.concat([a.rename(str(j)) for j,(_,a) in enumerate(items)],axis=1)
    membership=frame.notna().astype(int).dot(2**np.arange(len(items)))
    weights=np.array([c/len(a) for c,a in items])
    variance=0.
    for _,group in frame.groupby(membership):
        if len(group)<2:raise ArithmeticError('Insufficient parents in a covariance membership group')
        values=group.fillna(0).to_numpy()@weights
        variance+=len(group)*float(np.var(values,ddof=1))
    return mean,math.sqrt(variance)


def phase_table(source,case,count):
    rows=[]
    for ident in range(count):
        with np.load(source/'trajectories'/case/f'{ident:04d}.npz') as z:
            t=z['times'];a=z['states'];m=a.shape[-1]
            retained=np.mean((a[:,2]==1)&(a[:,1]!=0),axis=1)
            rows.extend(dict(trajectory_id=ident,t=float(x),converted_retained=float(p),M=m)
                        for x,p in zip(t,retained))
    return pd.DataFrame(rows)


def selected_series(frame,key):
    s=frame.set_index('trajectory_id')[key].astype(float).sort_index()
    if not s.index.is_unique or not np.isfinite(s).all():
        raise ValueError('Selected parent scores must be unique and finite')
    return s


def evaluate_case(source,scored,out,case,count):
    family,protocol=case.split('_',1)
    for ident in range(count):
        if not (source/'execution'/case/f'{ident:04d}.json').exists():
            raise ValueError('Physical cohort is incomplete')
        if not (scored/'per_trajectory'/case/f'{ident:04d}.csv.gz').exists():
            raise ValueError('Conditional score cohort is incomplete')
    if source.name=='full_lattice' and protocol=='autonomous':
        for ident in range(min(count,128)):
            if not (scored/'per_trajectory'/case/f'{ident:04d}_long.csv.gz').exists():
                raise ValueError('Long-register candidate cohort is incomplete')
    columns=['trajectory_id','t','window_id','reference_id','dt','target',
             'cross_index','path_KL','lower_S','lower_SE','lower_N','lower_E']
    files=[p for p in sorted((scored/'per_trajectory'/case).glob('*.csv.gz'))
           if int(p.name.split('_')[0].split('.')[0])<count]
    frames=[]
    for path in files:
        frames.append(pd.read_csv(path,usecols=lambda c:c in columns))
    data=pd.concat(frames,ignore_index=True)
    data=data[data.trajectory_id>=8].copy()
    sizes=data.groupby(['target','window_id','reference_id']).trajectory_id.agg(['size','nunique'])
    for (target,wi,ri),record in sizes.iterrows():
        expected=min(count,128)-8 if wi>=10000 else count-8
        if record['size']!=expected or record['nunique']!=expected:
            raise ValueError(f'Incomplete or repeated candidate{target,wi,ri}')
    phase=phase_table(source,case,count)
    phase=phase[phase.trajectory_id>=8]
    data=data.merge(phase,on=['trajectory_id','t'],how='left',validate='many_to_one')
    if data.converted_retained.isna().any():raise ValueError('Unmatched physical endpoint')
    ell=.0002/2.0002*(-np.expm1(-2.0002*data.t))
    h2=-xlogy(ell,ell)-xlogy(1-ell,1-ell)
    data['index_lower']=data.cross_index-data.path_KL
    data['phase_bits']=data.converted_retained*LN2
    data['phase_lower_S']=h2+data.phase_bits
    data['phase_lower_N']=h2
    data['factorized_S']=data.index_lower+data.phase_lower_S
    data['factorized_N']=data.index_lower+h2
    data['factorized_SE_piece']=data.index_lower+data.phase_bits
    data['validation']=(data.trajectory_id%8).isin([2,3])
    data['evaluation']=(data.trajectory_id%8)>=4
    rows=[];raw=[];choices=[]
    # The E lower bound is selected before forming the joint SE candidate.
    selected_e={}
    times=sorted(data.t.unique())
    for t in times:
        d=data[(data.t==t)&(data.target=='register')]
        v=d[d.validation]
        if protocol=='no_environment' or not len(v):
            selected_e[t]=dict(validation_mean=0.,items=[],form='zero',window_id=-1,reference_id=-1,dt=0.)
            continue
        means=v.groupby(['window_id','reference_id']).lower_E.mean()
        if means.max()<=0:
            selected_e[t]=dict(validation_mean=0.,items=[],form='zero',window_id=-1,reference_id=-1,dt=0.)
        else:
            wi,ri=means.idxmax();e=d[(d.window_id==wi)&(d.reference_id==ri)&d.evaluation]
            selected_e[t]=dict(validation_mean=float(means.max()),
                items=[('register',selected_series(e,'lower_E'))],form='conditional_register',
                window_id=int(wi),reference_id=int(ri),dt=float(e.dt.iloc[0]))
        for (wi,ri),value in means.items():
            choices.append(dict(family=family,protocol=protocol,t=t,target='E',
                form='conditional_register',window_id=int(wi),reference_id=int(ri),validation_mean=float(value)))

    def emit(t,target,chosen,items):
        if items:
            estimate,se=combination([(1.,s) for _,s in items])
            counts=[len(s) for _,s in items]
        else:estimate=se=0.;counts=[]
        row=dict(family=family,protocol=protocol,stage=count,t=t,target=target,
            lower_estimate=estimate,lower_clipped=max(0.,estimate),mcse=se,
            form=chosen['form'],validation_mean=chosen['validation_mean'],
            window_id=chosen.get('window_id',-1),reference_id=chosen.get('reference_id',-1),
            dt=chosen.get('dt',0.),component_sample_counts=';'.join(map(str,counts)),
            minimum_component_sample_count=min(counts) if counts else 0,
            maximum_component_sample_count=max(counts) if counts else 0)
        rows.append(row)
        for name,s in items:
            for ident,score in s.items():
                raw.append(dict(family=family,protocol=protocol,stage=count,t=t,target=target,
                    component=name,trajectory_id=int(ident),score=float(score),sample_count=len(s)))

    for t in times:
        d=data[(data.t==t)&(data.target=='system')]
        v=d[d.validation]
        means=v.groupby(['window_id','reference_id'])[['lower_S','lower_SE','lower_N',
            'factorized_S','factorized_N','factorized_SE_piece','phase_lower_S','phase_lower_N','phase_bits']].mean()
        for target in ['S','N','SE']:
            options=[]
            keys=['lower_'+target,'factorized_'+target,'phase_lower_'+target] if target!='SE' else ['lower_SE','factorized_SE_piece','phase_bits']
            for key in keys:
                for (wi,ri),value in means[key].items():
                    val=float(value)
                    if target=='SE' and key!='lower_SE':val+=selected_e[t]['validation_mean']
                    options.append(dict(form=key,window_id=int(wi),reference_id=int(ri),validation_mean=val))
            chosen=max(options,key=lambda x:x['validation_mean'])
            wi,ri=chosen['window_id'],chosen['reference_id']
            e=d[(d.window_id==wi)&(d.reference_id==ri)&d.evaluation]
            chosen['dt']=float(e.dt.iloc[0])
            series=selected_series(e,chosen['form'])
            items=[('conditional_system',series)]
            if target=='SE' and chosen['form']!='lower_SE':items+=selected_e[t]['items']
            emit(t,target,chosen,items)
            choices.extend(dict(family=family,protocol=protocol,t=t,target=target,**c) for c in options)
        emit(t,'E',selected_e[t],selected_e[t]['items'])
    # Exact preparation and exact E=0 without registers.
    for target,value in [('S',LN2),('SE',LN2),('N',0.),('E',0.)]:
        rows.append(dict(family=family,protocol=protocol,stage=count,t=0.,target=target,
            lower_estimate=value,lower_clipped=value,mcse=0.,form='exact_initial',
            validation_mean=value,window_id=-1,reference_id=-1,dt=0.,
            component_sample_counts='',minimum_component_sample_count=0,maximum_component_sample_count=0))
    out.mkdir(exist_ok=True,parents=True)
    prefix=f'{case}_N{count}'
    pd.DataFrame(rows).sort_values(['t','target']).to_csv(out/(prefix+'_lower_bounds.csv'),index=False)
    pd.DataFrame(raw).to_csv(out/(prefix+'_lower_components.csv.gz'),index=False,compression='gzip')
    pd.DataFrame(choices).to_csv(out/(prefix+'_lower_selection.csv.gz'),index=False,compression='gzip')
    phase.to_csv(out/(prefix+'_phase_fractions.csv.gz'),index=False,compression='gzip')
    metadata=dict(family=family,protocol=protocol,stage=count,
        pilot_exclusion=list(range(8)),selection='Identifier>=8 and identifier modulo8 in{2,3}',
        evaluation='Identifier>=8 and identifier modulo8 in{4,5,6,7}',
        component_covariance='Complete parents are grouped by the fixed set of components available for them. Each group contributes its size times the sample variance of the appropriately weighted score sum. This retains covariance and is nonnegative for unequal parent counts.',
        candidate_extension='Factorized-reference conditional occupation bound combined with exact leakage entropy, converted retained phase bits and the selected unconditional register lower bound.',
        uncertainty='Monte Carlo standard errors for entropy-bound estimates, not finite-sample confidence for the entropy.',
        units='Natural-log entropy per physical cell',rows=len(rows),raw_component_rows=len(raw))
    (out/(prefix+'_lower_provenance.json')).write_text(json.dumps(metadata,indent=2)+'\n')
    print(json.dumps(metadata),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=ROOT.parent/'full_lattice')
    p.add_argument('--scored',type=Path,default=ROOT/'results')
    p.add_argument('--output',type=Path,default=ROOT/'final')
    p.add_argument('--case',required=True)
    p.add_argument('--count',type=int,required=True)
    a=p.parse_args()
    evaluate_case(a.source,a.scored,a.output,a.case,a.count)


if __name__=='__main__':main()
