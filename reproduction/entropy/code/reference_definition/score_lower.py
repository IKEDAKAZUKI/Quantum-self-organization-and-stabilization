#!/usr/bin/env python3
"""Full-configuration lower bounds from endpoint-matched conditional references."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import argparse,hashlib,json,sys
sys.dont_write_bytecode=True
import numpy as np
import pandas as pd
from scipy.linalg import expm
from scipy.special import xlogy,ive
SOURCE=Path(__file__).resolve().parent
ROOT=SOURCE
from reference_probabilities import occupation_reference,occupation_cross_entropy
FAMILIES=('stripe','spot','labyrinth');TIMES=np.array([400.,500.,600.,800.,1200.]);M=2688;GUARD=1e-8

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def hleak(t):
 ell=.0002/2.0002*(-np.expm1(-2.0002*t))
 return float(-xlogy(ell,ell)-xlogy(1-ell,1-ell))

def initial_scores(score_paths,checkpoint_root,ids):
 rows=[];hashes=[]
 for family in FAMILIES:
  if family=='labyrinth':
   p=score_paths[family];data=pd.read_csv(p).set_index('parent_id');ns=data.lower_N;ss=data.lower_S
  else:
   p=score_paths[family]
   data=pd.read_csv(p);data=data[(data.t==400)&data.target.isin(['N','S'])]
   assert (data.component=='conditional_system').all()
   data=data.pivot(index='trajectory_id',columns='target',values='score');ns=data.N;ss=data.S
  assert set(ns.index)==set(ids) and set(ss.index)==set(ids)
  hashes.append(dict(family=family,source=p.name,source_sha256=sha(p)))
  for ident in ids:
   source=checkpoint_root/f'{family}/{ident:04d}.npz'
   with np.load(source) as z:state=z['checkpoint_states'][0]
   retained=float(np.mean((state[2]==1)&(state[1]!=0)))
   assert abs((ss.loc[ident]-ns.loc[ident])-retained*np.log(2))<1e-12
   rows.append(dict(family=family,parent_id=int(ident),t=400.,window_start=399.9,window_end=400.,duration=.1,alpha=0. if family=='labyrinth' else 5.,base=3.563 if family=='labyrinth' else 2.,lower_N=float(ns.loc[ident]),lower_S=float(ss.loc[ident]),occupation_lower=float(ns.loc[ident]-hleak(400)),cross_occupation=float(data.loc[ident,'cross_occupation']) if family=='labyrinth' else np.nan,field_KL_per_cell=float(data.loc[ident,'field_KL_upper']) if family=='labyrinth' else np.nan,environment_KL_per_cell=0.,converted_retained=retained,exact_leakage_entropy=hleak(400),new_numerical_guard=0.,source='retained_original_t400'))
 return rows,hashes

def reference_audit():
 rows=[]
 for alpha,base in [(5.,2.),(0.,3.563)]:
  for dt in sorted(set(float(x-(x-.1)) for x in [100.,200.,400.,800.])):
   body,escape,tail=occupation_reference(alpha,base,dt,80)
   r=24;d=np.arange(-r,r+1);up=base+alpha*np.maximum(-d,0);down=base+alpha*np.maximum(d,0)
   q=np.diag(-(up+down));q[np.arange(1,len(d)),np.arange(len(d)-1)]=up[:-1];q[np.arange(len(d)-1),np.arange(1,len(d))]=down[1:]
   direct=expm(q*dt)[:,r]
   error=float(np.max(np.abs(body[80-r:80+r+1]-direct)))
   skellam_error=float(np.max(np.abs(body[80-r:80+r+1]-ive(np.abs(d),2*base*dt)))) if alpha==0 else np.nan
   assert error<1e-12 and (alpha!=0 or skellam_error<1e-12)
   assert abs(body.sum()-1)<1e-12
   rows.append(dict(alpha=alpha,base=base,duration=dt,body_mass=float(body.sum()),escape_upper=escape,poisson_series_tail=tail,killed_matrix_exponential_max_error=error,skellam_max_error=skellam_error,numerical_guard_per_cell=GUARD))
 pd.DataFrame(rows).to_csv(ROOT/'validation/conditional_reference_probability_audit.csv',index=False)

def main():
 global ROOT
 ap=argparse.ArgumentParser(description=__doc__)
 ap.add_argument('--work-dir',type=Path,required=True,help='Directory containing frozen_plan.json, raw histories and execution metadata')
 ap.add_argument('--initial-stripe-scores',type=Path,required=True,help='Initial stripe lower-component CSV, optionally gzip compressed')
 ap.add_argument('--initial-spot-scores',type=Path,required=True,help='Initial spot lower-component CSV, optionally gzip compressed')
 ap.add_argument('--initial-labyrinth-scores',type=Path,required=True,help='Initial labyrinth evaluation-parent-score CSV')
 ap.add_argument('--checkpoint-root',type=Path,required=True,help='Directory containing morphology/parent_id.npz checkpoint histories')
 a=ap.parse_args();ROOT=a.work_dir.resolve();checkpoint_root=a.checkpoint_root.resolve()
 score_paths={family:getattr(a,'initial_'+family+'_scores').resolve() for family in FAMILIES}
 for folder in ('results','validation'):(ROOT/folder).mkdir(parents=True,exist_ok=True)
 plan=json.loads((ROOT/'frozen_plan.json').read_text());ids=plan['lower_evaluation_ids'];rows,hashes=initial_scores(score_paths,checkpoint_root,ids)
 raw_hashes=[]
 for family in FAMILIES:
  for ident in ids:
   path=ROOT/f'raw/{family}/{ident:04d}.npz'
   with np.load(path) as z:
    assert np.array_equal(z['checkpoint_times'],TIMES)
    for k,t in enumerate(TIMES[1:]):
     start=z['window_start_states'][k]
     if 'checkpoint_states' in z.files:end=z['checkpoint_states'][k+1]
     else:
      endpoint_path=checkpoint_root/f'{family}/{ident:04d}.npz'
      metadata=json.loads((ROOT/f'execution/{family}/{ident:04d}.json').read_text())
      assert sha(endpoint_path)==metadata['source_checkpoint_sha256']
      with np.load(endpoint_path) as original:end=original['checkpoint_states'][k+1]
     dt=float(z['window_end_relative'][k]-z['window_start_relative'][k]);alpha=float(z['alpha'][k]);base=float(z['base'][k])
     ce=occupation_cross_entropy(start,end,alpha,base,dt,80)
     kfield=float(z['kfield'][k]/M);kenv=float(z['kenv'][k]/M)
     occupation=ce-kfield-kenv-GUARD
     retained=float(np.mean((end[2]==1)&(end[1]!=0)));hn=hleak(t)+occupation;hs=hn+retained*np.log(2)
     rows.append(dict(family=family,parent_id=int(ident),t=t,window_start=float(z['window_start'][k]),window_end=float(z['window_end'][k]),duration=dt,alpha=alpha,base=base,lower_N=hn,lower_S=hs,occupation_lower=occupation,cross_occupation=ce,field_KL_per_cell=kfield,environment_KL_per_cell=kenv,converted_retained=retained,exact_leakage_entropy=hleak(t),new_numerical_guard=GUARD,source='original_continuation_observer_replay'))
   raw_hashes.append(dict(family=family,parent_id=int(ident),source=str(path.relative_to(ROOT)),source_sha256=sha(path)))
 out=pd.DataFrame(rows).sort_values(['family','parent_id','t']);assert len(out)==3*252*5
 out.to_csv(ROOT/'results/lower_parent_scores.csv',index=False)
 summary=[]
 for (family,t),x in out.groupby(['family','t']):
  for target in ['N','S']:
   v=x['lower_'+target];summary.append(dict(family=family,t=t,target=target,lower=float(v.mean()),mcse=float(v.std(ddof=1)/np.sqrt(len(v))),parents=len(v)))
 pd.DataFrame(summary).to_csv(ROOT/'results/lower_summary.csv',index=False)
 pd.DataFrame(hashes).to_csv(ROOT/'validation/t400_lower_source_hashes.csv',index=False)
 pd.DataFrame(raw_hashes).to_csv(ROOT/'validation/lower_replay_source_hashes.csv',index=False)
 reference_audit()
 meta=dict(times=TIMES.tolist(),parents_per_family=252,target='Unconditional whole-lattice occupation and system entropy. No selection on morphology, conversion, persistence or endpoint outcomes.',formula_N='h2(ell(t)) + E[cross_occupation - path_KL]/M',formula_S='lower_N + E[number of converted nonleaked sites]*ln(2)/M',conditioning='Reference conditioned on each original physical state at t−0.1. Complete paths are integrated to the exact saved endpoint t.',averaging='Average parent scores before any nonnegativity truncation. No clipping needed for reported means.',baseline='Initial t=400 parent scores supplied separately for each morphology.',new_lower_numerical_guard_per_cell=GUARD,probability_method='Killed birth-death uniformization with positive escape and Poisson-tail upper additions to endpoint probabilities. Checked against independent matrix exponential and exact Skellam probabilities when alpha=0.',source_reference_probability_sha256=sha(SOURCE/'reference_probabilities.py'))
 (ROOT/'results/lower_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
 print(pd.DataFrame(summary).to_string(index=False))
if __name__=='__main__':main()
