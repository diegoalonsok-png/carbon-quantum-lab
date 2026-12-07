"""P100: independent two-qubit tomography fragments and classical contraction.
MODEL ONLY, no hardware. Chain circuits have low tensor-network width.
"""
import numpy as np, json, sys
from pathlib import Path
from math import comb
P=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
CNOT=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]],complex)
zero=np.diag([1.,0.]); plus=(P[0]+P[1])/2

def fragment(angle,obs,g,r):
    ry=np.cos(angle/2)*P[0]-1j*np.sin(angle/2)*P[2]
    u=np.kron(P[0],ry)@CNOT
    # Six input states, four output measurement settings (24 local settings).
    means=np.empty((3,2,4)); visibility=np.array([(1-2*r)**(int(obs!=0)+int(b!=0)) for b in range(4)])
    for a in range(1,4):
        for j,sign in enumerate((1,-1)):
            rho=u@np.kron((P[0]+sign*P[a])/2,zero)@u.conj().T
            rho=(1-g)*rho+g*np.eye(4)/4
            means[a-1,j]=[np.trace(np.kron(P[obs],p)@rho).real for p in P]
    return means,visibility

def matrix(m):
    # M[b,a] = Tr[(P_out tensor sigma_b) E(sigma_a tensor zero)] / 2.
    out=np.zeros(m.shape[:-3]+(4,4))
    out[..., :,0]=m[...,2,:,:].mean(axis=-2)
    for a in range(1,4):out[..., :,a]=(m[...,a-1,0,:]-m[...,a-1,1,:])/2
    return out

def contract(ms, last):
    v=np.broadcast_to([1.,1.,0.,0.],ms.shape[:-3]+(4,)).copy()
    for m in np.moveaxis(ms,-3,0):v=np.einsum('...ij,...j->...i',m,v)
    return v[...,last]

def full(n,angles,obs,g):
    # Independent full density matrix check for small n (no readout noise).
    rho=np.kron(plus,np.diag([1.]+[0.]*(2**(n-1)-1)))
    for i,angle in enumerate(angles):
        ry=np.cos(angle/2)*P[0]-1j*np.sin(angle/2)*P[2]
        u=np.kron(np.eye(2**i),np.kron(np.kron(P[0],ry)@CNOT,np.eye(2**(n-i-2))))
        rho=u@rho@u.conj().T
        if g:
            # Replace the local pair by I/4 and retain the reduced rest state.
            a=rho.reshape([2]*2*n); red=np.trace(np.trace(a,axis1=i+1,axis2=n+i+1),axis1=i,axis2=n+i-1)
            rest=[j for j in range(n) if j not in (i,i+1)]
            tmp=np.kron(red.reshape(2**(n-2),-1),np.eye(4)/4).reshape([2]*2*n)
            perm=rest+[i,i+1]; inv=np.argsort(perm)
            rho=(1-g)*rho+g*tmp.transpose(list(inv)+list(inv+n)).reshape(2**n,-1)
    o=np.array([[1.]])
    for p in obs:o=np.kron(o,P[p])
    return np.trace(o@rho).real

def run():
    rng=np.random.default_rng(20261207); checks=0
    for n in (3,4,6):
        for _ in range(6):
            angles=rng.uniform(-1,1,n-1); obs=rng.integers(0,4,n)
            for g in (0,.01):
                ms=np.array([matrix(fragment(a,o,g,0)[0]) for a,o in zip(angles,obs)])
                assert abs(contract(ms,obs[-1])-full(n,angles,obs,g))<1e-10
                checks+=1
    rows=[]
    for n in (4,10,25,50,100):
        for g,r in ((0,0),(.001,.02),(.01,.02)):
            m,vis=fragment(0,1,g,r)
            exact=float(contract(np.repeat(matrix(m)[None],n-1,axis=0),1))
            assert abs(exact-(1-g)**(n-1))<1e-10
            for shots in (2000,10000):
                # independent shot noise for every fragment and setting; no sequential quantum state.
                shape=(200,n-1,3,2,4)
                sample=2*rng.binomial(shots,np.clip((1+m*vis)/2,0,1),size=shape)/shots-1
                raw=contract(matrix(sample),1); corrected=contract(matrix(sample/vis),1)
                rows.append(dict(n=n,fragments=n-1,gate_depol=g,readout_flip=r,shots_per_setting=shots,total_shots=24*(n-1)*shots,exact_noisy=exact,raw_mean=float(raw.mean()),corrected_mean=float(corrected.mean()),corrected_sd=float(corrected.std(ddof=1)),corrected_rmse_ideal=float(np.sqrt(np.mean((corrected-1)**2))),q025_q975=np.quantile(corrected,[.025,.975]).tolist()))
    out=dict(status='MODEL ONLY TRL2',seed=20261207,numpy=np.__version__,python=sys.version.split()[0],full_density_checks=checks,replicates=200,limitations='Chain of CNOTs for GHZ observable X^n, local tomography contraction; generic rotated circuits crosschecked for small n. Readout flips calibrated exactly, ideal preparations, independent local depolarization. No physical reset, timing or NV pulse model. No quantum advantage or global state; chain classically tractable. Unconstrained estimators can exceed physical range.',rows=rows,independent_CNOT_cut_sampling_factors={str(k):9**k for k in (1,5,10,20,49)})
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
    print('Full density checks:',checks,'scenarios:',len(rows),'replicates:',200)
    for x in rows:
        if x['shots_per_setting']==10000 and x['n'] in (4,25,100):print(x)
if __name__=='__main__':run()
