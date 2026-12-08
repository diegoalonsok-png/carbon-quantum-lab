"""GENESIS R52: 50 independent two-qubit circuits and exact reliability bounds.
MODEL ONLY. No physical hardware, no calibrated shot errors, no quantum advantage.
Run: python genesis_r52.py
"""
import csv, json
from pathlib import Path
import numpy as np
from scipy.stats import binom, betabinom
ROOT=Path(__file__).resolve().parent
M=50; ALPHA=.001; P=.831510494220156; T_MS=.535827
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
HH=np.kron(H,H); I=np.eye(2); X=np.array([[0,1],[1,0]])
E=np.eye(4,dtype=complex)
CNOT=E[:,[0,1,3,2]]; REV=E[:,[0,3,2,1]]
# Synthetic 50-term problem: evaluate distinct indexed transformations, then integrate.
# Three circuit families, different task inputs and weights. Reference is classical.
tasks=[]
for i in range(M):
    a=(3*i+1)%4; b=(i//4+2*i)%4; w=i+1
    if i%3==0:
        # reversible affine map: CNOT 0->1 then XOR mask b
        u=np.kron(X if b&2 else I,X if b&1 else I)@CNOT
        v=u@E[:,a]; ref=(a^(a>>1))^b; family='affine_CNOT'
    elif i%3==1:
        # two-bit phase oracle followed by interference, with input a and mask b
        phase=np.diag([(-1)**((j&b).bit_count()) for j in range(4)])
        v=HH@phase@HH@E[:,a]; ref=a^b; family='phase_oracle'
    else:
        # Grover with one marked label: oracle defined by the input predicate
        ref=(a+b)%4; s=HH@E[:,0]; O=np.eye(4); O[ref,ref]=-1
        v=(2*np.outer(s,s.conj())-np.eye(4))@O@s; family='Grover4'
    probs=np.abs(v)**2; out=int(np.argmax(probs))
    assert out==ref and abs(probs[ref]-1)<1e-12
    tasks.append(dict(task=i+1,family=family,a=a,b=b,weight=w,reference=ref,output=out,ideal_probability=float(probs[ref])))
truth=np.array([t['reference'] for t in tasks]); out=np.array([t['output'] for t in tasks]); weights=np.arange(1,M+1)
# Exact ordered base-4 word: all 50 answers must be correct; weighted reduction is also reported.
pack=lambda v: sum(int(x)*4**i for i,x in enumerate(v))
assert pack(out)==pack(truth)

def q(p,n,rho=0):
    if rho==0: return float(binom.sf(n//2,n,p))
    # Within-task exchangeable shots: latent beta-distributed p, intraclass correlation rho.
    k=1/rho-1
    return float(betabinom.sf(n//2,n,p*k,(1-p)*k))
def plan(p):
    if p<=.5:return None
    n=1
    while q(p,n)<1-ALPHA/M:n+=2
    return n
rows=[]
for p in [.42871987453158833,.60,.7047496841978739,.75,P,.90,.95]:
    n=plan(p)
    if n is None:
        rows.append(dict(p=p,n=None,status='no strict-majority guarantee'));continue
    f=q(p,n); rows.append(dict(p=p,n=n,shots=M*n,task_success=f,global_independent=f**M,union_lower=1-M*(1-f),parallel_ms=n*T_MS,serial_ms=M*n*T_MS))
n=plan(P); stress=[]
for rho in [0,.001,.005,.01,.02,.05,.1]:
    f=q(P,n,rho)
    stress.append(dict(rho=rho,n=n,task_success=f,global_independent_tasks=f**M,union_lower=max(0,1-M*(1-f))))
# Heterogeneous calibrated-proxy tasks, equal allocation of error budget.
ps=np.linspace(.70,.90,M); ns=np.array([plan(p) for p in ps]); qs=np.array([q(p,int(n)) for p,n in zip(ps,ns)])
# fixed batch protocol, no repeated peeking; failures (including no strict majority) are not accepted.
rng=np.random.default_rng(520812); trials=200000; successes=0; shared=0
for k in range(0,trials,5000):
    counts=rng.binomial(n,P,size=(min(5000,trials-k),M)); ok=(counts>n//2).all(1)
    successes+=int(ok.sum()); shared+=int((ok & (rng.random(len(ok))>=.002)).sum())
# Conservative bound for the simulated work success frequency (two-sided 95% exact interval).
from scipy.stats import beta
ci=[float(beta.ppf(.025,successes,trials-successes+1)),float(beta.ppf(.975,successes+1,trials-successes))]
res=dict(model='MODEL ONLY / TRL2',modules=M,qubits=2*M,ideal_correct_tasks=int((truth==out).sum()),weighted_sum=int(weights@out),reference_sum=int(weights@truth),packed_hex=hex(pack(out)),uniform=rows,correlated=stress,heterogeneous=dict(p_range=[.70,.90],min_n=int(ns.min()),max_n=int(ns.max()),shots=int(ns.sum()),parallel_ms=float(ns.max()*T_MS),serial_ms=float(ns.sum()*T_MS),global_independent=float(qs.prod()),union_lower=float(1-(1-qs).sum())),monte_carlo=dict(n=n,successes=successes,trials=trials,frequency=successes/trials,ci95=ci,common_fault_002_success=shared/trials,common_fault_002_exact=(1-.002)*q(P,n)**M))
(ROOT/'r52_results.json').write_text(json.dumps(res,indent=2)+'\n')
with (ROOT/'r52_tasks.csv').open('w',newline='') as f:
    wr=csv.DictWriter(f,fieldnames=tasks[0].keys());wr.writeheader();wr.writerows(tasks)
print(json.dumps(res,indent=2))
