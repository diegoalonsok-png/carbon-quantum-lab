"""MODEL ONLY. Effective four-outcome EN register; all device inputs hypothetical."""
import torch as t, math, json, csv
from pathlib import Path
t.set_num_threads(2); D=t.float64; SEED=20261209; OUT=Path(__file__).parent
# 2-qubit effective density matrix, gates H-CNOT-CNOT-H, then basis encoding.
I=t.eye(2,dtype=D); X=t.tensor([[0.,1.],[1.,0.]],dtype=D); Z=t.diag(t.tensor([1.,-1.],dtype=D)); H=t.tensor([[1.,1.],[1.,-1.]],dtype=D)/math.sqrt(2); C=t.eye(4,dtype=D); C[[2,3]]=C[[3,2]].clone(); E=t.eye(4,dtype=D)
def circuit(dt,T2):
 r=t.zeros((4,4),dtype=D);r[0,0]=1;r=.998*r+.002*E/4
 # hypothetical short-pulse control penalty, not a measured speed limit
 dep=.003+.007*(20/dt)**2
 for u in [t.kron(H,I),C,C,t.kron(H,I)]:
  r=u@r@u.T;r=(1-dep)*r+dep*E/4
  for z in [t.kron(Z,I),t.kron(I,Z)]:
   q=-math.expm1(-dt/4/T2)/2;r=(1-q)*r+q*z@r@z
 return t.stack([(u@r@u.T).diag() for u in [t.kron(X if a&2 else I,X if a&1 else I) for a in range(4)]])
def readout(tau,scale=1):
 # tau is time per bit; two sequential mappings, each with overhead.
 k=t.arange(500,dtype=D); a,b=[t.exp(k*math.log(mu)-mu-t.lgamma(k+1)) for mu in [tau*.1*scale,tau*.02*scale]]
 assert abs(float(a.sum())-1)<1e-9 and abs(float(b.sum())-1)<1e-9
 d=a>=b; M=t.stack([t.stack([a[d].sum(),a[~d].sum()]),t.stack([b[d].sum(),b[~d].sum()])]); q=-math.expm1(-tau*1e-5)
 R=t.empty((4,4),dtype=D)
 for x in range(4):
  for y in range(4): R[x,y]=M[x//2,y//2]*((1-q)*M[x%2,y%2]+q*M[1-x%2,y%2])
 return R

def run(K,actual,nodes,jobs,seed,fault=0.,cap=50):
 g=t.Generator().manual_seed(seed); truth=t.randint(0,4,(jobs,nodes),generator=g); bad=t.rand(truth.shape,generator=g)<fault; state=truth^bad.long(); cdf=actual[state].cumsum(-1); ll=t.zeros((*truth.shape,4),dtype=D); active=t.ones_like(truth,dtype=t.bool); count=t.zeros_like(truth); threshold=math.log(3*nodes/1e-5); logK=K.log().T
 for _ in range(cap):
  u=t.rand(truth.shape,generator=g,dtype=D); obs=(u[...,None]>cdf).sum(-1).clamp_max(3);ll+=active[...,None]*logK[obs];count+=active; top=ll.topk(2,dim=-1).values; active &= top[...,0]-top[...,1]<threshold
  if not active.any():break
 err=(ll.argmax(-1)!=truth)&~active; fail=err.any(1); incon=active.any(1)
 return dict(jobs=jobs,nodes=nodes,accepted=int((~active).sum()),errors=int(err.sum()),jobs_wrong=int(fail.sum()),jobs_inconclusive=int(incon.sum()),mean_shots=float(count.double().mean()),mean_job_shots=float(count.max(1).values.double().mean()),max_shots=int(count.max()),zero_failure_upper95=(-math.expm1(math.log(.05)/jobs) if not (fail|incon).any() else None))

def main():
 rows=[]; T2=1000; window=-T2*math.log(.97)
 for dt in [10,15,20,25,30,40,60]:
  for tau in [5,10,20,40,60,100,150,250,400]:
   cycle=5+dt+2*(tau+5)+5 # init, gates, two reads+mapping overhead, reset
   if dt+5>window: # first mapping overhead included; nuclear survival during read separately modelled
    rows.append(dict(gate_us=dt,read_per_bit_us=tau,cycle_us=cycle,status='QSW_REJECT'));continue
   K=circuit(dt,T2)@readout(tau); assert t.allclose(K.sum(1),t.ones(4,dtype=D)) and (K>0).all()
   r=run(K,K,50,100,SEED); rows.append(dict(gate_us=dt,read_per_bit_us=tau,cycle_us=cycle,status='screen',worst_single_shot=float(K.diag().min()),**r,local_mean_us=cycle*r['mean_shots'],job_mean_us=cycle*r['mean_job_shots']))
 valid=[r for r in rows if r['status']=='screen' and not r['jobs_wrong'] and not r['jobs_inconclusive']]; best=min(valid,key=lambda r:r['job_mean_us']); dt=best['gate_us'];tau=best['read_per_bit_us']; K=circuit(dt,T2)@readout(tau)
 tests={}
 for name,n,j,f,s,T in [('one',1,20000,0,1,1000),('fifty',50,20000,0,1,1000),('persistent',50,20000,.001,1,1000),('optical_drift',50,20000,0,.5,1000),('coherence_drift',50,20000,0,1,100)]:
  tests[name]=run(K,circuit(dt,T)@readout(tau,s),n,j,SEED+123,f)
  tests[name]['qsw_admission']=dt+5<=-T*math.log(.97)
  tests[name]['mean_job_us']=best['cycle_us']*tests[name]['mean_job_shots']
 result=dict(torch=t.__version__,seed=SEED,assumptions=dict(T2_us=T2,coherence_amplitude_floor=.97,bright_photons_per_us=.1,dark_photons_per_us=.02,spectator_hazard_per_us=1e-5,reset_mix=.002,gate_error='0.003+0.007*(20/gate_us)^2',initialization_us=5,mapping_per_bit_us=5,reset_us=5,cap=50),window_us=window,screen=rows,best=best,confusion=K.tolist(),tests=tests,events=['OFF','POWER_ON','SELF_TEST','CALIBRATION_MODEL','LOAD','QSW_ADMISSION','INITIALIZE','GATES','MAP_AND_READ_TWICE','CLASSIFY','STORE_CLASSICAL','RESET','LLR_CHECK','REPEAT_OR_STOP','DRAIN','DISABLE','OFF'])
 (OUT/'results.json').write_text(json.dumps(result,indent=2)); print(json.dumps({k:v for k,v in result.items() if k!='screen'},indent=2))
if __name__=='__main__':main()
