"""HBN-P7: two electron / two nuclear memory channel, PyTorch.
Conditional logical SWAP and reset; no calibrated hardware or optical model.
Qubit order e1,e2,n1,n2. Times in microseconds.
"""
import torch as T, math, json, itertools
from pathlib import Path
T.set_num_threads(1)
D=T.complex128
I=T.eye(2,dtype=D); X=T.tensor([[0,1],[1,0]],dtype=D); Y=T.tensor([[0,-1j],[1j,0]],dtype=D); Z=T.diag(T.tensor([1,-1],dtype=D)); P=[I,X,Y,Z]
I4=T.eye(4,dtype=D); zero=T.tensor([1,0,0,0],dtype=D); R0=T.outer(zero,zero.conj())
K=lambda a,b:T.kron(a.contiguous(),b.contiguous())
def op(a,q):
    u=T.ones((1,1),dtype=D)
    for i in range(4):u=K(u,a if i==q else I)
    return u
O=[[op(a,q) for a in P] for q in range(4)]
W=T.zeros((16,16),dtype=D)
for e,n in itertools.product(range(4),repeat=2):W[4*n+e,4*e+n]=1
def mix(r,q,p):return sum(float(w)*u@r@u.mH for w,u in zip(p,O[q]))
def depol(r,q,p):return mix(r,q,[1-p,p/3,p/3,p/3])
def reset_e(r):
    nuc=T.einsum('abad->bd',r.reshape(4,4,4,4))
    return K(R0,nuc)
def reduced_e(r):return T.einsum('abcb->ac',r.reshape(4,4,4,4))
def channel(a,hold=10,nreset=1,reset_us=5,pswap=.005,preset=.0001,t1=1000,t2=162):
    assert 0<t2<=2*t1 and 0<=preset<=.5 and 0<=pswap<=1 and nreset>=0
    r=W@K(a,R0)@W.mH
    for q in (2,3):r=depol(r,q,pswap)
    r=reset_e(r)
    dt=hold+nreset*reset_us
    l=math.exp(-dt/t2); b=math.exp(-dt/t1)
    for q in (2,3):
        r=mix(r,q,[(1+b+2*l)/4,(1-b)/4,(1-b)/4,(1+b-2*l)/4])
        p=(1-(1-2*preset)**nreset)/2
        r=mix(r,q,[1-p,0,0,p])
    r=W@r@W.mH
    for q in (0,1):r=depol(r,q,pswap)
    return reduced_e(r)
def rho(v):return T.outer(v,v.conj())
vecs=[T.tensor(v,dtype=D) for v in ([1,0],[0,1],[1,1],[1,-1],[1,1j],[1,-1j])];vecs=[v/T.linalg.vector_norm(v) for v in vecs]
basis={f'{i:02b}':I4[:,i] for i in range(4)}
probes={**basis,'+i,0':K(vecs[4],vecs[0]),'++,':K(vecs[2],vecs[2]),'Bell+':T.tensor([1,0,0,1],dtype=D)/math.sqrt(2),'Bell+i':T.tensor([1,0,0,1j],dtype=D)/math.sqrt(2),'Graph':T.tensor([1,1,1,-1],dtype=D)/2}
probes['Bell-']=T.tensor([1,0,0,-1],dtype=D)/math.sqrt(2)
probes['Psi+']=T.tensor([0,1,1,0],dtype=D)/math.sqrt(2)
probes['Psi-']=T.tensor([0,1,-1,0],dtype=D)/math.sqrt(2)
def report(**kw):
    F={}
    for name,v in probes.items():
        out=channel(rho(v),**kw); assert abs(T.trace(out).item()-1)<1e-10 and T.linalg.eigvalsh(out).min()>=-1e-10
        F[name]=float(T.vdot(v,out@v).real)
    choi=T.zeros((16,16),dtype=D)
    for i,j in itertools.product(range(4),repeat=2):
        E=T.outer(I4[:,i],I4[:,j].conj());choi+=K(E,channel(E,**kw))/4
    phi=I4.flatten()/2
    fe=float(T.vdot(phi,choi@phi).real); fav=(4*fe+1)/5
    assert abs(T.trace(choi).item()-1)<1e-10 and T.linalg.eigvalsh(choi).min()>=-1e-10
    return {'state_fidelity':F,'process_entanglement_fidelity':fe,'average_channel_fidelity':fav}
if __name__=='__main__':
    ideal=report(hold=0,reset_us=0,pswap=0,preset=0)
    assert all(abs(x-1)<1e-10 for x in ideal['state_fidelity'].values()) and abs(ideal['average_channel_fidelity']-1)<1e-10
    bell=probes['Bell+']; mixture=(rho(I4[:,0])+rho(I4[:,3]))/2
    assert T.allclose(rho(bell).diag(),mixture.diag())
    assert abs(T.vdot(bell,mixture@bell).real-.5)<1e-10
    scenarios={str(h):report(hold=h) for h in (0,1,10,50,100)}
    resets={str(n):report(hold=0,nreset=n) for n in (1,10,100,1000)}
    v=probes['Bell+i']; assert T.allclose(channel(rho(v),hold=0,reset_us=0,pswap=0,preset=0),rho(v))
    result=dict(torch=T.__version__,assumptions={'T1_n_us':1000,'T2_n_us':162,'swap_Pauli_p_per_memory_per_transfer':.005,'reset_phase_flip_p_per_nucleus':.0001,'reset_us':5},ideal=ideal,holds=scenarios,resets=resets)
    Path(__file__).with_name('hbn_p7_memory_results.json').write_text(json.dumps(result,indent=2))
    for h,s in scenarios.items():print('hold',h,'Favg',s['average_channel_fidelity'],'F00',s['state_fidelity']['00'],'F+i',s['state_fidelity']['+i,0'],'Fbell',s['state_fidelity']['Bell+'])
    for n,s in resets.items():print('reset',n,s['average_channel_fidelity'],s['state_fidelity']['Bell+'])
    print('all checks passed',T.__version__)
