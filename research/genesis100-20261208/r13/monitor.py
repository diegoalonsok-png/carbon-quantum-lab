"""MODEL ONLY: job-start optical pilot; no within-job drift guarantee."""
import torch as t, math, json
from pathlib import Path
from late import circuit,readout,run
from scipy.stats import poisson
from scipy.special import expit
N=20000; nodes=50; seed=20261209+123; dt=25; tau=100
# independent known-bright reference pulses, one monitor per node; reject entire job if any fails
# threshold selected before tests, two-sided exact Poisson tails, nominal 10 counts/pulse
m=32; mu=10*m; lo=int(poisson.ppf(1e-6/(2*nodes),mu)); hi=int(poisson.isf(1e-6/(2*nodes),mu))
K=circuit(dt,1000)@readout(tau)
# paired truth/observations for baseline and monitor; separate generator for pilots
# retain per-job failures rather than aggregating unpaired outcomes

def trial(scale, fault=0., onset=0):
 g=t.Generator().manual_seed(seed); pg=t.Generator().manual_seed(seed+987); truth=t.randint(0,4,(N,nodes),generator=g); bad=t.rand(truth.shape,generator=g)<fault; state=truth^bad.long(); ll=t.zeros((*truth.shape,4),dtype=t.float64); active=t.ones_like(truth,dtype=t.bool); count=t.zeros_like(truth); threshold=math.log(3*nodes/1e-5); logK=K.log().T
 pilot=t.poisson(t.full(truth.shape,mu*(scale if onset==0 else 1.),dtype=t.float64),generator=pg); reject=((pilot<=lo)|(pilot>=hi)).any(1)
 cdf0=K[state].cumsum(-1); cdf1=(circuit(dt,1000)@readout(tau,scale))[state].cumsum(-1)
 for i in range(50):
  u=t.rand(truth.shape,generator=g,dtype=t.float64); obs=(u[...,None]>(cdf1 if i>=onset else cdf0)).sum(-1).clamp_max(3); ll+=active[...,None]*logK[obs];count+=active; top=ll.topk(2,dim=-1).values; active &= top[...,0]-top[...,1]<threshold
  if not active.any():break
 wrong=((ll.argmax(-1)!=truth)&~active).any(1); incon=active.any(1); good=~(wrong|incon); passed=~reject
 return dict(scale=scale,fault=fault,drift_onset_shot=onset,baseline_wrong=int(wrong.sum()),baseline_inconclusive=int(incon.sum()),monitor_rejected=int(reject.sum()),monitor_wrong_accepted=int((wrong&passed).sum()),monitor_inconclusive=int((incon&passed).sum()),monitor_correct_accepted=int((good&passed).sum()),mean_job_us=float(count.max(1).values.double().mean()*245),pilot_probe_us=m*tau)
if __name__=='__main__':
 out=dict(torch=t.__version__,seed=seed,jobs=N,nodes=nodes,pilot_pulses=m,nominal_counts=mu,reject_at_or_below=lo,reject_at_or_above=hi,nominal_single_monitor_false_alarm=float(poisson.cdf(lo,mu)+poisson.sf(hi-1,mu)),scenarios=[trial(s,f,o) for s,f,o in [(1.,0.,0),(.5,0.,0),(.8,0.,0),(1.,.001,0),(.5,0.,3)]],limitations='Synthetic independent bright-reference counts; no charge-state or reset carryover model; pilot not continuous, no detection of post-pilot drift; probe overhead excludes preparation/reset; rejected jobs not successes; no hardware claim.')
 Path(__file__).with_name('monitor_results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))