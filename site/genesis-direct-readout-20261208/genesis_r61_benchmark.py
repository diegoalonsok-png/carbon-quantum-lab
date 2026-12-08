"""R61: same two-qubit V50 workload, exact classical baseline, synthetic noisy sampling.
Not hardware, no quantum advantage. All R60 physical parameters assumed.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import time, json, platform, statistics
from genesis_r60 import channel, read_curve, optical
HAD=np.array([[1,1],[1,-1]])/np.sqrt(2); HH=np.kron(HAD,HAD)
X=np.array([[0.,1.],[1.,0.]]); Z=np.diag([1.,-1.]); I=np.eye(2)
H=-np.kron(Z,Z)-.7*(np.kron(X,I)+np.kron(I,X))
zz=np.array([1,-1,-1,1]); xx=np.array([2,0,0,-2]); rng=np.random.default_rng(20261208)
T=.0181; N=1000; modules=50
f=dict(read_curve(optical(2,.025,.99,.999),1e-6))[15]
M=np.full((4,4),(1-f)/3);np.fill_diagonal(M,f)

def input_state(t):
    return np.kron(np.array([1.,1.])/np.sqrt(2),np.array([np.cos(t/2),np.sin(t/2)]))
def probs(t,noisy):
    v=input_state(t)
    if noisy: r=channel(np.outer(v,v),25e-6,.003,.1,1e-4)
    else:
        v=v[[0,1,3,2]];r=np.outer(v,v)
    z=np.diag(r)@M if noisy else np.diag(r); x=np.diag(HH@r@HH)@M if noisy else np.diag(HH@r@HH)
    z=np.clip(z,0,1); x=np.clip(x,0,1); return z/z.sum(),x/x.sum()
def sample(t,n,noisy):
    z,x=probs(t,noisy);return -rng.multinomial(n,z)@zz/n-.7*rng.multinomial(n,x)@xx/n
def exact(t): return -np.cos(t)-1.4*np.sin(t)
def search(noisy):
    lo,hi=0,np.pi/2;hist=[]
    for _ in range(3):
        angles=np.linspace(lo,hi,modules); e=[sample(t,N,noisy) for t in angles]; k=int(np.argmin(e));t=float(angles[k]);span=(hi-lo)/4;lo,hi=max(0,t-span),min(np.pi/2,t+span)
        hist.append(dict(theta=t,sampled=e[k],ideal_candidate_E=exact(t)))
    z,x=probs(t,noisy); expectation=-z@zz-.7*x@xx; val=sample(t,100000,noisy)
    # Normal CI conditional on chosen candidate, independent validation samples
    se=np.sqrt((z@(zz**2)-(z@zz)**2+.49*(x@(xx**2)-(x@xx)**2))/100000)
    return dict(rounds=hist,validation=val,model_expectation=expectation,validation_SE=se,ideal_gap=exact(t)-np.linalg.eigvalsh(H)[0])
def bench(fn,reps):
    fn();times=[]
    for _ in range(5):
        start=time.perf_counter()
        for i in range(reps):fn()
        times.append((time.perf_counter()-start)/reps)
    return statistics.median(times)
def main():
    ideal=search(False);noisy=search(True); angles=np.linspace(0,np.pi/2,50)
    # 50 2-qubit ideal expectation values, general 4x4 matrix calculation, batch.
    def exact_batch():
        v=np.column_stack([np.cos(angles/2),np.sin(angles/2),np.sin(angles/2),np.cos(angles/2)])/np.sqrt(2)
        return np.einsum('bi,ij,bj->b',v,H,v)
    assert np.allclose(exact_batch(),exact(angles))
    assert abs(np.linalg.eigvalsh(H)[0]+np.hypot(1,1.4))<1e-12
    z=np.stack([probs(t,False)[0] for t in angles]);x=np.stack([probs(t,False)[1] for t in angles]); local=np.random.default_rng(2)
    def batch_sampling():return local.multinomial(N,z),local.multinomial(N,x)
    a,b=batch_sampling();assert np.all(a.sum(1)==N) and np.all(b.sum(1)==N)
    exact_s=bench(exact_batch,3000); sample_s=bench(batch_sampling,3000)
    out=dict(status='MODEL ONLY',numpy=np.__version__,platform=platform.platform(),cpu=next((line.split(':',1)[1].strip() for line in open('/proc/cpuinfo') if line.startswith('model name')),'unknown'),ideal=ideal,noisy=noisy,ground=float(np.linalg.eigvalsh(H)[0]),read_F=f,shots_search=300000,shots_validation=200000,partial_cycle_ms=T*1000,projected_search_s=300000/50*T,projected_total_s=500000/50*T,projected_shots_s=50/T,CPU_exact_50_candidates_s=exact_s,CPU_100000_aggregated_samples_s=sample_s,CPU_exact_candidates_s=50/exact_s,CPU_aggregated_samples_s=100000/sample_s,notes='CPU median of five repeated batches, single-thread NumPy; multinomial histograms not per-shot records; hardware not measured; basis rotations/calibration omitted. Validation distributed over 50 assumes identical calibrated modules.')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
