import torch, math, json, time
from pathlib import Path
torch.set_num_threads(2)
torch.manual_seed(20261208)
# two-qubit circuit: H, CNOT, CNOT, H, X masks; deterministic benchmark; Bell separate
H=torch.tensor([[1,1],[1,-1]],dtype=torch.float64)/math.sqrt(2); I=torch.eye(2,dtype=torch.float64)
X=torch.tensor([[0,1],[1,0]],dtype=torch.float64); C=torch.tensor([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],dtype=torch.float64)
U=torch.kron(H,I); zero=torch.tensor([1.,0,0,0],dtype=torch.float64); bell=C@U@zero
# phase damping after entanglement; local depolarizing after round trip, classical assignment matrix
rho=bell[:,None]@bell[None,:]; T2=1000.; exposure=20.; coherence=math.exp(-exposure/T2)
rho=rho*torch.tensor([[1,1,1,coherence],[1,1,1,1],[1,1,1,1],[coherence,1,1,1]],dtype=torch.float64)
base=U@C@rho@C.T@U.T
probs=[]
for k in range(4):
 V=torch.kron(X if k&2 else I,X if k&1 else I); r=V@base@V.T; r=.98*r+.02*torch.eye(4)/4
 a=torch.full((4,4),.01,dtype=torch.float64); a.fill_diagonal_(.97); probs.append(r.diag()@a)
P=torch.stack(probs)
# fixed sample conservative bound: correct category > half; union bound for 50 nodes
p=float(P.diag().min()); target=1e-5
def tail(n,p): return sum(math.comb(n,k)*(1-p)**k*p**(n-k) for k in range(n//2+1,n+1))
def needed(alpha): return next(n for n in range(1,301,2) if tail(n,p)<=alpha)
# adaptive: calibrated 4-hypothesis likelihood, uniform prior; stop posterior, not universal frequentist guarantee
# simulate repeated independent resets; persistent systematic error scenarios
results={}
for nodes in (1,50):
 for systematic in (0.,.001,.01):
  jobs=2000; truth=torch.randint(4,(jobs,nodes)); wrong=(truth+1)%4; faulty=torch.rand(jobs,nodes)<systematic; actual=torch.where(faulty,wrong,truth)
  scores=torch.zeros(jobs,nodes,4,dtype=torch.float64); active=torch.ones(jobs,nodes,dtype=torch.bool); steps=torch.zeros(jobs,nodes,dtype=torch.int32); out=torch.zeros_like(truth)
  threshold=1-target/nodes
  for i in range(1,101):
   if not active.any():break
   obs=torch.multinomial(P[actual].reshape(-1,4),1).reshape(jobs,nodes)
   scores+=P.log().T[obs]*active.unsqueeze(-1); post=scores.softmax(-1); conf,pred=post.max(-1); done=active&(conf>=threshold); out[done]=pred[done]; steps[done]=i; active&=~done
  error=(out!=truth)&~active
  results[f'{nodes}_nodes_bias_{systematic}']={'jobs':jobs,'node_results':int((~active).sum()),'wrong_nodes':int(error.sum()),'wrong_jobs':int(error.any(1).sum()),'unfinished_nodes':int(active.sum()),'mean_cycles':float(steps[~active].float().mean()),'max_cycles':int(steps.max())}
# buffer deterministic fluid model 5 banks, 64 MiB each; 64-byte packets, equal load, 6 GB/s aggregate
buffers=[]
for hz in (10000,100000,1000000,2000000):
 for stall in (.1,1.):
  incoming=10*hz*64; service=6e9/5; cap=64*2**20; peak=incoming*stall; loss=max(0,peak-cap); buffers.append({'hz_per_node':hz,'stall_s':stall,'MB_s_total':incoming*5/1e6,'peak_MiB_per_bank':peak/2**20,'overflow_bytes_total':loss*5,'sustainable_after_stall':incoming<service})
report={'torch':torch.__version__,'assumptions':{'T2_us':T2,'exposure_us':exposure,'depolarizing_probability':.02,'readout_correct':.97,'target_error':target},'bell_probabilities':bell.square().tolist(),'measurement_matrix':P.tolist(),'single_shot_min_accuracy':p,'fixed_cycles_single':needed(target),'fixed_cycles_50_joint':needed(target/50),'adaptive':results,'buffer':buffers}
Path(__file__).with_name('genesis_stress_results.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))