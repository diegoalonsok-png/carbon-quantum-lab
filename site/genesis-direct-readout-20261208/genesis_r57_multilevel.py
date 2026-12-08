"""12-level eigenbasis microwave selectivity check, MODEL ONLY.
Uses same hypothetical tensor and B as genesis_layout_engine. Electronic intermanifold
RWA; not a full laboratory-frame simulation or a compiled nuclear CNOT.
Frequencies MHz, time us. No decoherence during this pulse calculation.
"""
import json
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment
D=2870.; B=.010; ge=28024.; gn=-4.316; gc=10.705
AN=np.diag([3.65,3.65,3.03]); AC=np.diag([.12,.12,.20])
sx=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2)
sy=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2)
sz=np.diag([1,0,-1]); S=[sx,sy,sz]
I=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])]
k=lambda a,b,c:np.kron(np.kron(a,b),c)
e2=np.eye(2); e3=np.eye(3)
H=D*k(sz@sz,e2,e2)+ge*B*k(sz,e2,e2)-gn*B*k(e3,I[2],e2)-gc*B*k(e3,e2,I[2])
for i in range(3):
    for j in range(3):
        H=H+AN[i,j]*k(S[i],I[j],e2)+AC[i,j]*k(S[i],e2,I[j])

E,V=np.linalg.eigh(H)
# Assign eigenstates to bare basis labels by maximum total overlap.
rows,cols=linear_sum_assignment(-abs(V)**2)
V=V[:,cols]; E=E[cols]
assert np.allclose(V.conj().T@H@V,np.diag(E),atol=1e-8)
# bare labels m_s = +1,0,-1; each with 4 nuclear configurations.
# target 0->-1 with both nuclear labels first in ordering
G=np.arange(4,8); X=np.r_[0:4,8:12]; a,b=4,8
f=E[b]-E[a]; O=V.conj().T@k(sx,e2,e2)@V
M=np.zeros((12,12),complex); M[np.ix_(G,X)]=O[np.ix_(G,X)];M[np.ix_(X,G)]=O[np.ix_(X,G)]
M/=abs(M[a,b]); assert np.allclose(M,M.conj().T)

def pulse(T,det,scale,steps=400):
    diag=E-E[a];diag[X]-=f+det
    t=(np.arange(steps)+.5)/steps; env=np.exp(-.5*((t-.5)/.15)**2); env*=.5/(T*env.mean())
    U=np.eye(12,dtype=complex)
    for r in env:
        U=expm(-2j*np.pi*T/steps*(np.diag(diag)+r*scale*M/2))@U
    assert np.linalg.norm(U.conj().T@U-np.eye(12))<1e-8
    P=abs(U)**2
    spectators=[i for i in G if i!=a]
    return dict(target=float(P[b,a]),target_other=float(P[:,a].sum()-P[a,a]-P[b,a]),spectator_excitation=float(P[np.ix_(X,spectators)].sum(axis=0).max()),spectator_nuclear_change=float(max(sum(P[j,i] for j in G if i!=j) for i in spectators)))

if __name__=='__main__':
    rr=[]
    for T in [25,50,100]:
        for d in [-.0001,0,.0001]:
            for s in [.999,1,1.001]:
                rr.append(dict(T_us=T,detuning_kHz=d*1000,amplitude_scale=s,**pulse(T,d,s)))
    summary=[]
    for T in [25,50,100]:
        r=[x for x in rr if x['T_us']==T]
        summary.append(dict(T_us=T,min_target=min(x['target'] for x in r),max_other=max(x['target_other'] for x in r),max_spectator_excitation=max(x['spectator_excitation'] for x in r),max_spectator_nuclear_change=max(x['spectator_nuclear_change'] for x in r)))
    coarse=pulse(25,0,1,400); fine=pulse(25,0,1,800)
    convergence=max(abs(coarse[key]-fine[key]) for key in coarse)
    assert convergence<1e-6
    print(json.dumps(dict(status='MODEL_ONLY',frequency_MHz=float(f),minimum_bare_assignment=float(min(abs(V[i,i])**2 for i in range(12))),summary=summary,convergence_difference=convergence,rows=rr),indent=2))
