import torch as t, math, json
from pathlib import Path
t.set_num_threads(2)
t.manual_seed(20261209)
D=t.complex128; I=t.eye(2,dtype=D); X=t.tensor([[0,1],[1,0]],dtype=D); H=t.tensor([[1,1],[1,-1]],dtype=D)/math.sqrt(2); Z=t.diag(t.tensor([1,-1],dtype=D)); C=t.eye(4,dtype=D); C[[2,3]]=C[[3,2]].clone(); E=t.eye(4,dtype=D)
# Effective EN model; not a calibrated spin-1 Hamiltonian or physical readout.
def circuit_probs(depol=.01, reset=.002, dt=20e-6,T2=1e-3):
 r=t.zeros((4,4),dtype=D);r[0,0]=1; r=(1-reset)*r+reset*E/4
 for u in [t.kron(H,I),C,C,t.kron(H,I)]:
  r=u@r@u.mH; r=(1-depol)*r+depol*E/4
  for z in [t.kron(Z,I),t.kron(I,Z)]:
   q=(1-math.exp(-dt/4/T2))/2;r=(1-q)*r+q*z@r@z
 out=[]
 for a in range(4):
  u=t.kron(X if a&2 else I,X if a&1 else I); s=u@r@u.mH;out.append(s.diag().real)
 return t.stack(out)
def readout(bright=10.,dark=2.,q=.001):
 # Sequential mapped spin readout surrogate; spectator flip before second observation.
 k=t.arange(100,dtype=t.float64); pm=lambda mu:t.exp(k*math.log(mu)-mu-t.lgamma(k+1)); a,b=pm(bright),pm(dark); decision=a>=b
 M=t.stack([t.stack([a[decision].sum(),a[~decision].sum()]),t.stack([b[decision].sum(),b[~decision].sum()])]); R=t.zeros((4,4),dtype=t.float64)
 for x in range(4):
  for y in range(4):
   R[x,y]=M[x//2,y//2]*((1-q)*M[x%2,y%2]+q*M[1-x%2,y%2])
 return R
P=circuit_probs();R=readout();K=P@R
assert t.allclose(K.sum(1),t.ones(4,dtype=t.float64));assert (K>=0).all()
def run(nodes,jobs,fault=0.,stall_ms=0.,tiny_buffer=False):
 # All job data are classical after sampling. Reset is represented by a fresh density matrix per shot.
 truth=t.randint(0,4,(jobs,nodes)); bad=t.rand(jobs,nodes)<fault; actual=truth^(bad.long()); counts=t.zeros((jobs,nodes,4),dtype=t.int32); ll=t.zeros((jobs,nodes,4),dtype=t.float64); active=t.ones((jobs,nodes),dtype=t.bool); shots=t.zeros_like(truth); alpha=1e-5/nodes; threshold=math.log(3/alpha); logK=K.log(); events=['OFF','POWER_ON','SELF_TEST','CALIBRATION','LOAD_JOB','ARM'];
 # Held-out calibration on each ideal-model node; deliberately does not see injected job-time faults.
 cal=t.multinomial(K,2000,replacement=True); empirical=t.stack([t.bincount(v,minlength=4)/2000 for v in cal]); assert (empirical.diag()>.8).all()
 for i in range(50):
  if not active.any():break
  obs=t.multinomial(K[actual].reshape(-1,4),1).reshape(jobs,nodes); counts.scatter_add_(2,obs[...,None],active[...,None].int()); ll+=active[...,None]*logK.T[obs];shots+=active
  best=ll.topk(2,dim=-1).values;active &= (best[...,0]-best[...,1])<threshold
  if i==0:events+=['INITIALIZE','GATES','OPTICAL_MAP_AND_READ','CLASSIFY','BUFFER_WRITE','RESET','GACA_CHECK']
 accepted=~active; guess=ll.argmax(-1); err=accepted&(guess!=truth)
 # Queue stress separate deterministic stream, per bank, finite credit before starting a shot.
 banks=math.ceil(nodes/10); capacity=256 if tiny_buffer else 64*2**20; cycle_us=1000; packets=64; duration_ms=1000; peak=0; blocked=0; generated=0; delivered=0; queues=[0]*banks
 for ms in range(duration_ms):
  for b in range(banks):
   n=min(10,nodes-b*10); offer=n*packets; take=min(offer,((capacity-queues[b])//packets)*packets); queues[b]+=take;generated+=take;blocked+=(offer-take)//packets;peak=max(peak,queues[b]); drain=0 if ms<stall_ms else min(queues[b],int(6e9/banks/1000));queues[b]-=drain;delivered+=drain
 delivered+=sum(queues);queues=[0]*banks;assert delivered==generated
 events+=['STOP_ADMISSION','DRAIN_DMA','COMMIT_CLASSICAL_RESULTS','DISABLE_LASER_RF_MW','OFF'];
 return dict(nodes=nodes,jobs=jobs,local_accepted=int(accepted.sum()),local_errors=int(err.sum()),jobs_with_error=int(err.any(1).sum()),jobs_inconclusive=int(active.any(1).sum()),mean_shots=float(shots.double().mean()),max_shots=int(shots.max()),fault_probability=fault,queue=dict(stall_ms=stall_ms,capacity_per_bank_bytes=capacity,peak_per_bank_bytes=peak,blocked_shots=blocked,bytes_generated=generated,bytes_delivered=delivered,lost_bytes=generated-delivered),sequence=events)
# Bell verification with full density matrix, not merely populations.
v=C@t.kron(H,I)@t.tensor([1,0,0,0],dtype=D); bell=v[:,None]@v.conj()[None,:]; pt=bell.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4);assert float(t.linalg.eigvalsh(pt).min())<-.49
out=dict(torch=t.__version__,seed=20261209,assumptions=dict(bright_photons=10,dark_photons=2,spectator_flip=.001,reset_mixture=.002,depolarization_per_gate=.01,T2_us=1000,gate_sequence_exposure_us=20,queue_cycle_us=1000,shot_cap=50),quantum_transition=P.tolist(),readout_matrix=R.tolist(),combined_matrix=K.tolist(),bell_partial_transpose_min=float(t.linalg.eigvalsh(pt).min()),runs=[run(1,20000),run(50,20000),run(50,20000,.001),run(50,1000,0,100,True)])
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))