#!/usr/bin/env python3
"""Train-only optimization of the saved homogeneous path reference.

No new physical trajectories are generated. The validation comparison is
between the fixed baseline reference and one candidate optimized on training.
Evaluation is a separate command and reads the frozen selection first.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import argparse
import hashlib
import importlib
import json
from pathlib import Path
import shutil
import sys
import time

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent


def hash_file(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_modules(reference_root):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(reference_root))
    rec = importlib.import_module('recover_lower_reference')
    return rec, rec.tr, rec.lo


def input_data(reference_root, evaluation=False):
    path = ROOT / 'inputs' / ('evaluation.npz' if evaluation else 'development.npz')
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        matches = []
        for source in (reference_root / 'lower_recovery').glob('inputs_*.npz'):
            with np.load(source) as z:
                ids = np.unique(z['parent_ids'])
                is_eval = bool(np.all(ids % 8 >= 4))
            if is_eval == evaluation:
                matches.append(source)
        assert len(matches) == 1
        shutil.copyfile(matches[0], path)
    return dict(np.load(path))


def scores(data, indices, alpha, base, duration, rec, lo, role, candidate):
    logp = lo.reference_logp(float(alpha), float(base), float(duration))
    leakage = float(rec.tr.st.h2(rec.tr.st.local_phase(400.)[2]))
    rows = []
    for j in indices:
        A, D, C, error = rec.recover(data['kfield'][j], duration)
        kl, dual_gap, active = rec.kl_upper(A, D, C, duration, alpha, base)
        cross = float(data['displacement_histogram'][j] @ logp)
        occupation = cross - kl - float(data['kenv'][j])
        rows.append(dict(parent_id=int(data['parent_ids'][j]), role=role,
                         candidate=candidate, alpha=alpha, base=base,
                         duration=duration, window_id=int(data['window_id'][j]),
                         lower_S=occupation+leakage+float(data['phase_bits'][j]),
                         lower_N=occupation+leakage,
                         lower_SE=occupation+float(data['phase_SE'][j]),
                         cross_occupation=cross, field_KL_upper=kl,
                         environment_KL=float(data['kenv'][j]),
                         escape_integral=A, displacement_integral=D,
                         scale_identity_error=error, dual_gap=dual_gap,
                         active_moment_weights=active))
    return rows


def develop(reference_root):
    started = time.time()
    rec, tr, lo = load_modules(reference_root)
    training, validation, _, _ = tr.split()
    data = input_data(reference_root)
    design = dict(target='labyrinth autonomous lower entropy at t=400',
                  training_ids=training.tolist(), validation_ids=validation.tolist(),
                  baseline=dict(alpha=2.5, base=2.5, duration=0.1),
                  durations=[0.05, 0.1, 0.2],
                  coarse_alphas=[0., 1., 2.5, 5., 7.5, 10.],
                  coarse_bases=[1., 2., 2.5, 3., 4., 6.],
                  optimization_bounds=[[0., 10.], [0.25, 6.]],
                  continuous_method='bounded Powell on the best coarse training point at each duration',
                  candidate_rule='One candidate with largest aggregate training objective, then round alpha and base to three decimal places.',
                  validation_rule='Accept only when the full per-parent validation mean exceeds the fixed baseline reference.',
                  evaluation_accessed=False, new_physical_histories=0,
                  numerical_allowance_per_cell=rec.TOL,
                  optimization_objective='Cross entropy minus a moment-dual upper on the mean training path cost. Parent costs are evaluated separately for validation and evaluation.')
    (ROOT/'development_design.json').write_text(json.dumps(design, indent=2)+'\n')
    calls=[]
    opt_results=[]
    for duration in design['durations']:
        take=np.flatnonzero(np.isin(data['parent_ids'],training) & np.isclose(data['duration'],duration,rtol=0,atol=1e-12))
        assert len(take)==126
        scalars=[rec.recover(data['kfield'][j],duration) for j in take]
        A=float(np.mean([x[0] for x in scalars]))
        D=float(np.mean([x[1] for x in scalars]))
        C=np.mean(np.array([x[2] for x in scalars]),axis=0)
        histogram=data['displacement_histogram'][take].mean(0)
        constant=float(np.mean(data['phase_bits'][take]-data['kenv'][take]))+float(tr.st.h2(tr.st.local_phase(400.)[2]))
        def objective(x, stage='continuous'):
            alpha=float(np.clip(x[0],0.,10.));base=float(np.clip(x[1],.25,6.))
            kl,gap,active=rec.kl_upper(A,D,C,duration,alpha,base)
            cross=float(histogram@lo.reference_logp(alpha,base,duration))
            score=cross-kl+constant
            calls.append(dict(stage=stage,alpha=alpha,base=base,duration=duration,
                              aggregate_training_lower_S=score,
                              cross_occupation=cross,field_KL_upper=kl,dual_gap=gap))
            return -score
        grid=[]
        for alpha in design['coarse_alphas']:
            for base in design['coarse_bases']:
                value=objective([alpha,base],'coarse')
                grid.append((value,alpha,base))
        best=min(grid)
        result=minimize(objective,[best[1],best[2]],method='Powell',
                        bounds=design['optimization_bounds'],
                        options=dict(xtol=2e-5,ftol=1e-10,maxiter=40))
        record=dict(duration=duration,alpha=float(np.clip(result.x[0],0.,10.)),base=float(np.clip(result.x[1],.25,6.)),
                    training_lower_S=float(-result.fun),success=bool(result.success),
                    message=str(result.message),evaluations=int(result.nfev))
        opt_results.append(record)
        print('Training optimization',record,flush=True)
    best=max(opt_results,key=lambda x:x['training_lower_S'])
    alpha=round(best['alpha'],3);base=round(best['base'],3);duration=best['duration']
    assert base>0
    pd.DataFrame(calls).to_csv(ROOT/'training_objective_calls.csv',index=False)
    (ROOT/'training_optimization.json').write_text(json.dumps(opt_results,indent=2)+'\n')
    candidates=[('baseline_reference',2.5,2.5,.1),('training_optimized',alpha,base,duration)]
    raw=[]
    for candidate,a,b,dt in candidates:
        for role,ids in [('training',training),('validation',validation)]:
            take=np.flatnonzero(np.isin(data['parent_ids'],ids)&np.isclose(data['duration'],dt,rtol=0,atol=1e-12))
            raw.extend(scores(data,take,a,b,dt,rec,lo,role,candidate))
    frame=pd.DataFrame(raw)
    frame.to_csv(ROOT/'development_parent_scores.csv.gz',index=False,compression='gzip')
    summary=[]
    for (role,candidate),g in frame.groupby(['role','candidate']):
        summary.append(dict(role=role,candidate=candidate,parents=len(g),
                            alpha=float(g.alpha.iloc[0]),base=float(g.base.iloc[0]),
                            duration=float(g.duration.iloc[0]),
                            lower_S=float(g.lower_S.mean()),mcse=float(g.lower_S.std(ddof=1)/np.sqrt(len(g)))))
    table=pd.DataFrame(summary);table.to_csv(ROOT/'development_summary.csv',index=False)
    v=frame[frame.role.eq('validation')].pivot(index='parent_id',columns='candidate',values='lower_S')
    gain=v.training_optimized-v.baseline_reference
    accepted=bool(gain.mean()>0)
    frozen=dict(alpha=alpha if accepted else 2.5,base=base if accepted else 2.5,
                duration=duration if accepted else .1,accepted=accepted,
                training_only_candidate=dict(alpha=alpha,base=base,duration=duration),
                validation_gain=float(gain.mean()),validation_gain_mcse=float(gain.std(ddof=1)/np.sqrt(len(gain))),
                development_design_sha256=hash_file(ROOT/'development_design.json'),
                development_scores_sha256=hash_file(ROOT/'development_parent_scores.csv.gz'),
                evaluation_accessed=False,
                evaluation_scope='Held-out parent trajectories, reused in sequential reference development.',
                new_physical_histories=0,runtime_seconds=time.time()-started)
    (ROOT/'frozen_selection.json').write_text(json.dumps(frozen,indent=2)+'\n')
    print(json.dumps(frozen,indent=2),flush=True)


def evaluate(reference_root):
    frozen=json.loads((ROOT/'frozen_selection.json').read_text())
    assert frozen['accepted'], 'No validation-supported refinement was selected.'
    rec,tr,lo=load_modules(reference_root)
    frozen_hash=hash_file(ROOT/'frozen_selection.json')
    data=input_data(reference_root,True)
    alpha,base,duration=(frozen[k] for k in ['alpha','base','duration'])
    take=np.flatnonzero(np.isclose(data['duration'],duration,rtol=0,atol=1e-12))
    assert len(take)==252
    frame=pd.DataFrame(scores(data,take,alpha,base,duration,rec,lo,'evaluation','training_optimized'))
    previous=pd.read_csv(reference_root/'lower_recovery/evaluation_parent_scores.csv').pivot(index='parent_id',columns='target',values='score')
    for target in ['S','N','SE']:
        frame['baseline_lower_'+target]=previous.loc[frame.parent_id,target].to_numpy()
        frame['paired_gain_'+target]=frame['lower_'+target]-frame['baseline_lower_'+target]
    frame.to_csv(ROOT/'evaluation_parent_scores.csv',index=False)
    out=[]
    for target in ['S','N','SE']:
        x=frame['lower_'+target];g=frame['paired_gain_'+target]
        out.append(dict(target=target,parents=len(frame),lower=float(x.mean()),
                        lower_mcse=float(x.std(ddof=1)/np.sqrt(len(x))),
                        baseline_lower=float(frame['baseline_lower_'+target].mean()),
                        paired_gain=float(g.mean()),paired_gain_mcse=float(g.std(ddof=1)/np.sqrt(len(g)))))
    pd.DataFrame(out).to_csv(ROOT/'evaluation_summary.csv',index=False)
    up=pd.read_csv(reference_root/'upper_final/original192_scores.csv').set_index('parent_id').upper_S
    lower=frame.set_index('parent_id').lower_S
    common=lower.index.intersection(up.index)
    from finalize_bounds import combination
    _, primary_mcse = combination([(1.,lower),(-1.,up)])
    separate=pd.read_csv(reference_root/'upper_final/previous_confirmation512_scores.csv').upper_S
    result=dict(selected=frozen,results=out,frozen_selection_sha256=frozen_hash,
                primary_comparison=dict(lower=float(lower.mean()),upper=float(up.mean()),gap=float(lower.mean()-up.mean()),mcse=float(primary_mcse),lower_parents=len(lower),upper_parents=len(up),shared_parents=len(common)),
                reused_512_comparison=dict(lower=float(lower.mean()),upper=float(separate.mean()),gap=float(lower.mean()-separate.mean()),mcse=float(np.sqrt(lower.var(ddof=1)/len(lower)+separate.var(ddof=1)/len(separate))),lower_parents=len(lower),upper_parents=len(separate)),
                numerical_scope='Original double-precision path integrals, repaired moment-dual upper bounds and 1e-8 per-cell numerical allowance. Not interval arithmetic.',
                maximum_scale_identity_error=float(frame.scale_identity_error.max()),maximum_dual_gap=float(frame.dual_gap.max()),new_physical_histories=0)
    assert frozen_hash==hash_file(ROOT/'frozen_selection.json')
    (ROOT/'evaluation_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-root',type=Path,required=True,
                        help='Directory containing recover_lower_reference.py, lower_recovery and upper_final inputs')
    parser.add_argument('--mode',choices=['develop','evaluate'],required=True)
    args=parser.parse_args()
    if args.mode=='develop':develop(args.reference_root.resolve())
    else:evaluate(args.reference_root.resolve())
