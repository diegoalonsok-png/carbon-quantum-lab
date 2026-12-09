import torch as t, math, json, time
from pathlib import Path
t.manual_seed(20261208); t.set_num_threads(2)
D=t.complex128; I=t.eye(2,dtype=D); X=t.tensor([[0,1],[1,0]],dtype=D); Z=t.diag(t.tensor([1,-1],dtype=D)); H=t.tensor([[1,1],[1,-1]],dtype=D)/math.sqrt(2); C=t.eye(4,dtype=D); C[[2,3]]=C[[3,2]].clone(); eye=t.eye(4,dtype=D)
def evolve(r,u): return u@r@u.mH
def noise(r,dt=20e-6,T2=1e-3,dep=.02):
 for z in [t.kron(Z,I),t.kron(I,Z)]:
  q=(1-math.exp(-dt/T2))/2; r=(1-q)*r+q*z@r@z
 return (1-dep)*r+dep*eye/4
r=t.zeros((4,4),dtype=D); r[0,0]=1
bell=evolve(evolve(r,t.kron(H,I)),C); assert t.allclose(bell.diag().real,t.tensor([.5,0,0,.5],dtype=t.float64)); assert abs(t.trace(bell).real.item()-1)<1e-12
# Optical surrogate: two sequential mapped binary observations, NOT a simultaneous physical readout.
def optical(mu0,mu1):
 k=t.arange(200,dtype=t.float64); a=t.exp(k*math.log(mu0)-mu0-t.lgamma(k+1)); b=t.exp(k*math.log(mu1)-mu1-t.lgamma(k+1)); return float(t.maximum(a,b).sum()/2)
def tail(n,p): return sum(math.comb(n,k)*(1-p)**k*p**(n-k) for k in range(n//2+1,n+1))
def fixed(p,alpha): return next((n for n in range(1,502,2) if tail(n,p)<=alpha),None)
def trial(p,bias,alpha, jobs=20000,nodes=50):
 # Binary deterministic task, random truth, persistent wrong-node injection. Anytime bound under known symmetric independent likelihood.
 truth=t.randint(0,2,(jobs,nodes)); bad=t.rand(jobs,nodes)<bias; ll=t.zeros((jobs,nodes)); active=t.ones_like(truth,dtype=t.bool); count=t.zeros_like(truth); threshold=math.log(1/alpha); step=math.log(p/(1-p))
 for _ in range(50):
  correct=(t.rand(jobs,nodes)<p)^bad; obs=t.where(correct,truth,1-truth); ll+=active*(2*obs-1)*step; count+=active; active &= ll.abs()<threshold
  if not active.any(): break
 err=((ll>0).long()!=truth)&~active
 return dict(p=p,persistent_flip=bias,local_errors=int(err.sum()),local_accepted=int((~active).sum()),jobs_with_error=int(err.any(1).sum()),jobs_inconclusive=int(active.any(1).sum()),mean_shots=float(count.float().mean()),max_shots=int(count.max()),jobs=jobs)
out={'torch':t.__version__,'seed':20261208,'bell_probabilities':bell.diag().real.tolist(),'noisy_bell_probabilities':noise(bell).diag().real.tolist(),'optical_surrogate':[{'bright_mean':a,'dark_mean':b,'accuracy':optical(a,b)} for a,b in [(.08,.05),(1,.6),(10,2),(30,5)]], 'fixed_repetitions':[{'p':p,'local':fixed(p,1e-5),'all_50_union_bound':fixed(p,1e-5/50)} for p in [.95,.97]],'trials':[trial(.95,b,1e-5/50) for b in [0,.001,.01]],'throughput':[]}
for nodes in [1,5,10,25,50,100,500]:
 for us in [10,100,1000]:
  shots=nodes*1e6/us; rate=shots*64; banks=math.ceil(nodes/10); out['throughput'].append(dict(nodes=nodes,cycle_us=us,shots_s=shots,bytes_s=rate,bytes_day=rate*86400,buffer_stall_s=banks*64*2**20/rate,bus_overload=rate>6e9))
# Actual CPU microbenchmark: batched 2-qubit matrix operations, not hardware speed.
x=bell.expand(100000,4,4).clone(); start=time.perf_counter(); y=evolve(x,C); elapsed=time.perf_counter()-start; out['cpu_microbenchmark']={'batch':len(y),'seconds':elapsed,'matrix_updates_per_s':len(y)/elapsed,'threads':2}
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)); print(json.dumps({k:v for k,v in out.items() if k!='throughput'},indent=2))
