"""Model-only single-register cycle in a compensated frame; no hardware calibration.
Python 3, NumPy, SciPy, PyTorch. Rates and local rotations are assumed.
"""
import json, math
import numpy as np
import torch as t
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment

t.set_num_threads(1); t.set_default_dtype(t.float64)
C=t.complex128; I=t.eye(2,dtype=C); I3=t.eye(3,dtype=C)
X=t.tensor([[0,1],[1,0]],dtype=C); Y=t.tensor([[0,-1j],[1j,0]],dtype=C); Z=t.diag(t.tensor([1,-1],dtype=C)); P=[X,Y,Z]
S=[t.tensor([[0,1,0],[1,0,1],[0,1,0]],dtype=C)/math.sqrt(2),t.tensor([[0,-1j,0],[1j,0,-1j],[0,1j,0]],dtype=C)/math.sqrt(2),t.diag(t.tensor([1,0,-1],dtype=C))]
k=lambda a,b,c:t.kron(t.kron(a.contiguous(),b.contiguous()),c.contiguous())
H=2870*k(S[2]@S[2],I,I)+28024*.01*k(S[2],I,I)+4.316*.01*k(I3,Z/2,I)-10.705*.01*k(I3,I,Z/2)
for j,(an,ac) in enumerate(zip([3.65,3.65,3.03],[.12,.12,.20])): H+=an*k(S[j],P[j]/2,I)+ac*k(S[j],I,P[j]/2)
E,V=t.linalg.eigh(H); _,ix=linear_sum_assignment(-V.abs().square().numpy()); E=E[ix]; V=V[:,ix]
G=t.arange(4,8); Q=t.tensor([0,1,2,3,8,9,10,11]); a,b=7,11
freq=float(E[b]-E[a]); O=V.mH@k(S[0],I,I)@V; M=t.zeros((12,12),dtype=C); M[G[:,None],Q]=O[G[:,None],Q]; M[Q[:,None],G]=O[Q[:,None],G]; M/=M[a,b].abs()
labels=t.tensor([[i//4,(i%4)//2,i%2] for i in range(12)]); diff=(labels[:,None,:]!=labels[None,:,:]).double()
CZ=t.diag(t.tensor([1,1,1,-1],dtype=C)); HH=(X+Z)/math.sqrt(2); K=t.kron(I,HH); H2=t.kron(HH,HH)

def channel(steps=800,det=-.016,Te=3000.,Tn=100000.):
    # Bare inputs in electron m_s=0, dressed inputs in assigned ground manifold.
    ops=t.zeros((16,12,12),dtype=C)
    for i in range(4):
        for j in range(4): ops[4*i+j,4+i,4+j]=1
    r=t.cat([ops,V.mH@ops@V]); U=t.eye(12,dtype=C); T=27.; dt=T/steps
    x=(t.arange(steps)+.5)/steps; env=t.exp(-.5*((x-.5)/.15)**2); env/=T*env.mean()
    d=E-E[a]; d[Q]-=freq+det; h0=t.diag(d.to(C)); damp=t.exp(-dt*(diff[:,:,0]/Te+(diff[:,:,1]+diff[:,:,2])/Tn)/2)
    for amp in env:
        u=t.matrix_exp(-2j*math.pi*dt*(h0+amp*M/2)); U=u@U; r=u@(r*damp)@u.mH*damp
    # Reference-frame compensation is ideal and acts in dressed space, not compiled.
    free=t.diag(t.exp(2j*math.pi*d*T)); U=free@U; r=free@r@free.mH
    result={}; channels={}
    for label,rr,uu in [('dressed',r[:16],U),('bare',V@r[16:]@V.mH,V@U@V.mH)]:
        v=t.angle(uu[G,G]); D=t.diag(t.exp(-1j*t.stack([v[0],v[1],v[2],v[1]+v[2]-v[0]])))
        rr=rr.reshape(4,4,3,4,3,4); ch=D@sum(rr[:,:,e,:,e,:] for e in range(3))@D.mH
        J=ch.permute(0,2,1,3).reshape(16,16)/4; eig=float(t.linalg.eigvalsh((J+J.mH)/2).min()); tp=float((t.einsum('iaja->ij',J.reshape(4,4,4,4))-t.eye(4,dtype=C)/4).abs().max())
        fe=float(sum((CZ.mH@ch[i,j]@CZ)[i,j] for i in range(4) for j in range(4)).real/16)
        assert eig>-1e-8 and tp<1e-8
        result[label]=dict(F_avg=(4*fe+1)/5,F_ent=fe,choi_min_eigenvalue=eig,choi_TP_residual=tp); channels[label]=ch
    return result,channels['bare']

def optical(t_ms,ion,rec):
    # Effective charge CTMC: dark=NV0, bright=NV-. Detected rates per ms.
    Q=np.array([[-rec,rec],[ion,-ion]]); rate=np.diag([.05,4.]); no=expm((Q-rate)*t_ms)@np.ones(2)
    # Count >=1, mapping and SCC assignment error combined by XOR.
    flip=.001+.01-2*.001*.01; e=np.array([[1-flip,flip],[flip,1-flip]])@(1-no)
    assert np.all((e>=0)&(e<=1));return e

def instrument(e,q,n):
    # [initial, reported bit, final nuclear bit]. Flip after every count incl. final.
    R=np.zeros((2,2,2))
    for orig in range(2):
        a=np.zeros((2,n+1));a[orig,0]=1
        for _ in range(n):
            b=a*(1-e[:,None]);b[:,1:]+=a[:,:-1]*e[:,None];a=(1-q)*b+q*b[::-1]
        R[orig,0]=a[:,:n//2+1].sum(1);R[orig,1]=a[:,n//2+1:].sum(1)
    assert np.allclose(R.sum((1,2)),1);return R

def pair_instrument(e,q,n):
    R=instrument(e,q,n); s=(1+(1-2*q/10)**n)/2; S=np.array([[s,1-s],[1-s,s]])
    B=np.einsum('ij,jkl->ikl',S,R); A=np.einsum('abc,def->adbecf',R,B).reshape(4,4,4)
    assert np.allclose(A.sum((1,2)),1);return A

def run_cycle(ch,ion,rec,q,reset_error,feedback=True,cycles=50):
    # Bell preparation and basis analysis ideal local rotations. Projective measurement assumed.
    e=optical(.75,ion,rec); A=pair_instrument(e,q,15); R=A.sum(2)
    reset=np.zeros((4,4,4)) # report, final post-read state, next state
    for m in range(4):
        for j in range(4):
            target=(j^m) if feedback else j
            for nxt in range(4):
                w=(target^nxt).bit_count(); reset[m,j,nxt]=reset_error**w*(1-reset_error)**(2-w)
    F=np.einsum('imj,mjk->ik',A,reset); assert np.allclose(F.sum(1),1)
    # Output state for each diagonal computational input.
    out=[]
    for i in range(4):
        v=H2[:,i]; rho=v[:,None]@v.conj()[None,:];out.append(K@t.einsum('ij,ijab->ab',rho,ch)@K.mH)
    out=t.stack(out); bell=t.tensor([1,0,0,1],dtype=C)/math.sqrt(2)
    idealF=np.array([float((bell.conj()@x@bell).real) for x in out]); B=[]
    for op in P:
        _,u=t.linalg.eigh(op); rot=u[:,[1,0]].mH; rot=t.kron(rot.contiguous(),rot.contiguous()); B.append((rot@out@rot.mH).diagonal(dim1=-2,dim2=-1).real.numpy().clip(0))
    B=np.array(B); B/=B.sum(2,keepdims=True); parity=np.array([1,-1,-1,1]); p=np.array([1.,0,0,0]); rows=[]
    for i in range(cycles):
        basis=i%3; probs=p@B[basis]; observed=probs@R; rows.append(dict(cycle=i+1,basis='XYZ'[basis],input_00=float(p[0]),bell_true_model=float(p@idealF),parity_observed=float(observed@parity)))
        p=probs@F; assert abs(p.sum()-1)<1e-10
    # Common input ensemble at end: use identical p for all bases (separate randomized preparations).
    correl=[float(p@b@R@parity) for b in B]; fobs=(1+correl[0]-correl[1]+correl[2])/4
    return dict(ion_per_ms=ion,recomb_per_ms=rec,q=q,reset_error=reset_error,feedback=feedback,emission=e.tolist(),readout_worst=float(np.diag(R).min()),all50_readout_only=float(np.diag(R).min()**50),post_cycle_00=float(p[0]),bell_true_model=float(p@idealF),bell_naive_observed=fobs,observed_correlators=correl,cycles=rows)

def main():
    gate,ch=channel();fine,_=channel(1600); assert abs(gate['bare']['F_avg']-fine['bare']['F_avg'])<1e-6
    cases=[run_cycle(ch,0,0,1e-6,0),run_cycle(ch,.01,.01,1.5e-6,.001),run_cycle(ch,.1,.1,1e-5,.01),run_cycle(ch,.01,.01,1.5e-6,.001,False)]
    return dict(status='MODEL ONLY / TRL 2',scope='compensated-frame bare-spin trace; phenomenological dephasing; ideal local rotations and projective mapping; two-charge-state CTMC, not a microscopic optical Lindblad model; conditional feedback; no measured rates',versions=dict(torch=t.__version__,numpy=np.__version__),gate=gate,fine=fine,cases=cases)
if __name__=='__main__':print(json.dumps(main(),indent=2))
