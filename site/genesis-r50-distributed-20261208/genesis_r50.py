"""GENESIS R50: independent two-qubit tasks + classical reducer. MODEL ONLY / TRL2.
No physical parallel hardware or task-specific readout calibration. R46 p is a proxy.
"""
import numpy as np
from scipy.stats import binom
from pathlib import Path
import json
H=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
HH=np.kron(H,H); Z=np.diag([1,-1]); I=np.eye(2)
CNOT=np.eye(4)[[0,1,3,2]]
e=np.eye(4,dtype=complex)
# A: CNOT on |10>; B: two-bit phase oracle, interference; C: Grover search over four labels.
mark=1; O=np.eye(4); O[mark,mark]=-1
s=HH@e[:,0]; D=2*np.outer(s,s.conj())-np.eye(4)
states=[CNOT@e[:,2], HH@np.kron(Z,I)@HH@e[:,0], D@O@s]
probs=np.abs(states)**2
truth=np.argmax(probs,axis=1)
assert np.allclose(probs[np.arange(3),truth],1)
# Classical integral expression, not a coherent quantum reduction.
def reduce(a,b,c): return (a+1)*(b+2)+c*c
p_cases={'R46_favorable_proxy':0.831510494220156,'R46_intermediate_proxy':0.7047496841978739,'R44_direct_proxy':0.42871987453158833}
rows=[];rng=np.random.default_rng(500812); trials=200000
for name,p in p_cases.items():
    if p<=.5:
        rows.append(dict(case=name,p=p,status='no strict-majority guarantee'));continue
    for scope in ['single_task','global_three']:
        budget=.001/(3 if scope=='global_three' else 1)
        n=1
        while binom.sf(n//2,n,p)<1-budget:n+=2
        q=float(binom.sf(n//2,n,p))
        # Binomial draws model the correctness indicator of each whole 2-bit result.
        # Non-majority is counted as failure, even if plurality could be correct.
        counts=rng.binomial(n,p,size=(trials,3)); ok=(counts>n//2).all(axis=1)
        # Common-mode job failure: all modules systematically return wrong results.
        shared=ok & (rng.random(trials)>=.002)
        rows.append(dict(case=name,scope=scope,p=p,n_per_task=n,total_shots=3*n,task_success=q,global_independent=q**3,global_union_lower=max(0,1-3*(1-q)),mc_success=float(ok.mean()),mc_count=int(ok.sum()),mc_trials=trials,global_common_fault_002=(1-.002)*q**3,mc_common_fault=float(shared.mean()),serial_us=3*n*535.827,parallel_three_us=n*535.827))
# Same marginals, different global states: local measurements cannot identify intermodule phase.
# GHZ+ and GHZ- on 4 qubits (two 2-qubit modules) have identical local reductions.
g=np.zeros(16,complex);g[0]=g[-1]=1/np.sqrt(2);gm=g.copy();gm[-1]*=-1
marginal=lambda v:v.reshape(4,4)@v.reshape(4,4).conj().T
assert np.allclose(marginal(g),marginal(gm))
result=dict(model='MODEL ONLY / TRL2',tasks=['CNOT |10>','phase oracle 10','Grover marked 01'],probabilities=probs.tolist(),truth=truth.tolist(),integrated=int(reduce(*truth)),rows=rows,negative=dict(local_reduction_equal=True,global_overlap=float(abs(np.vdot(g,gm))),note='Cannot split arbitrary coherent circuit across classical links.'))
Path(__file__).with_name('r50_results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
