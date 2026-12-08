"""GENESIS R62: dressed 12-level CZ candidate and end-to-end synthetic sampling.
MODEL ONLY. MHz, microseconds. Python + PyTorch + NumPy + SciPy.
No fabricated device, measured tensors, laser dynamics or RF pulse compilation.
"""
import json, math, struct, zlib, pathlib, time
import numpy as np
import torch as t
from scipy.optimize import linear_sum_assignment
from scipy.stats import poisson

t.set_num_threads(1); t.set_default_dtype(t.float64)
C=t.complex128; I2=t.eye(2,dtype=C); I3=t.eye(3,dtype=C)
X=t.tensor([[0,1],[1,0]],dtype=C); Y=t.tensor([[0,-1j],[1j,0]],dtype=C); Z=t.diag(t.tensor([1,-1],dtype=C))
S=[t.tensor([[0,1,0],[1,0,1],[0,1,0]],dtype=C)/math.sqrt(2),t.tensor([[0,-1j,0],[1j,0,-1j],[0,1j,0]],dtype=C)/math.sqrt(2),t.diag(t.tensor([1,0,-1],dtype=C))]; N=[X/2,Y/2,Z/2]
k=lambda a,b,c:t.kron(t.kron(a.contiguous(),b.contiguous()),c.contiguous())
H=2870*k(S[2]@S[2],I2,I2)+28024*.01*k(S[2],I2,I2)+4.316*.01*k(I3,N[2],I2)-10.705*.01*k(I3,I2,N[2])
for j,(an,ac) in enumerate(zip([3.65,3.65,3.03],[.12,.12,.20])): H+=an*k(S[j],N[j],I2)+ac*k(S[j],I2,N[j])
E,V=t.linalg.eigh(H); _,ix=linear_sum_assignment(-V.abs().square().numpy()); E=E[ix]; V=V[:,ix]; assert t.max(t.abs(V.mH@H@V-t.diag(E.to(C))))<1e-8
G=t.arange(4,8); Q=t.tensor([0,1,2,3,8,9,10,11]); a,b=7,11; freq=float(E[b]-E[a]); O=V.mH@k(S[0],I2,I2)@V
M=t.zeros((12,12),dtype=C); M[G[:,None],Q]=O[G[:,None],Q]; M[Q[:,None],G]=O[Q[:,None],G]; M/=M[a,b].abs(); CZ=t.diag(t.tensor([1,1,1,-1],dtype=C)); eye=t.eye(12,dtype=C)
# Input Choi matrix operators |i><j| embedded in the four dressed ground states.
ops=t.zeros((4,4,12,12),dtype=C)
for i in range(4):
 for j in range(4): ops[i,j,4+i,4+j]=1
ops=ops.reshape(16,12,12)
labels=t.tensor([[i//4,(i%4)//2,i%2] for i in range(12)])
diff=(labels[:,None,:]!=labels[None,:,:]).to(t.float64)

def propagate(T,det=0.,scale=1.,Te=math.inf,Tn=math.inf,steps=400,area=1.):
    """Area=1 cycles gives 2pi return on resonance, .5 gives pi inversion.
    Electronic inter-manifold RWA, dressed-basis phenomenological dephasing.
    Exact static drift removed in the nominal free-evolution frame, not hardware compensation.
    """
    dt=T/steps; x=(t.arange(steps)+.5)/steps; env=t.exp(-.5*((x-.5)/.15)**2); env*=area/(T*env.mean())
    d=E-E[a]; d[Q]-=freq+det; h0=t.diag(d.to(C)); r=ops.clone(); U=eye.clone()
    damp=t.exp(-dt*(diff[:,:,0]/Te+(diff[:,:,1]+diff[:,:,2])/Tn)/2)
    for amp in env:
        u=t.matrix_exp(-2j*math.pi*dt*(h0+amp*scale*M/2)); U=u@U
        r=u@(r*damp)@u.mH*damp
    # Frame removes static drift from all output levels. For ground manifold d is unchanged by drive detuning.
    free=t.diag(t.exp(2j*math.pi*d*T)); r=free@r@free.mH; U=free@U
    assert t.max(t.abs(U.mH@U-eye))<1e-7
    return r,U

def correction(U):
    # Fit nominal single-qubit Z phases from spectator diagonal phases; no arbitrary CZ phase compensation.
    v=U[G,G]; p=t.angle(v); z=t.stack([p[0],p[1],p[2],p[1]+p[2]-p[0]])
    D=t.diag(t.exp(-1j*z)); return D

def metrics(r,U,D):
    # Output full nuclear trace over electron dressed manifolds, retain ground return separately.
    r=r.reshape(4,4,3,4,3,4); logical=sum(r[:,:,e,:,e,:] for e in range(3)); corrected=D@logical@D.mH
    f=0j
    for i in range(4):
        for j in range(4): f+=(CZ.mH@corrected[i,j]@CZ)[i,j]/16
    fe=float(f.real); ret=float(sum(t.trace(r[i,i,1,:,1,:]).real for i in range(4))/4)
    p=t.angle(U[G,G]); phase=float(t.angle(t.exp(1j*(p[0]-p[1]-p[2]+p[3]-math.pi))))
    # Choi positivity and trace preservation after electron trace.
    J=corrected.permute(0,2,1,3).reshape(16,16)/4
    assert float(t.linalg.eigvalsh((J+J.mH)/2).min())>-1e-7
    assert abs(float(t.trace(J).real)-1)<1e-7
    return dict(F_avg=(4*fe+1)/5, F_ent=fe, electron_return=ret, conditional_phase_error_rad=phase),corrected

def readout(ms,q,n):
    # Empirical parameters NOT measured: fixed count rates and conversion per interrogation.
    b,d=4*ms,.05*ms; counts=np.arange(120); p=.5+.25*np.abs(poisson.pmf(counts,b)-poisson.pmf(counts,d)).sum()*(2*.99-1)*(2*.999-1)
    a,c=np.array([1.]),np.array([0.])
    for _ in range(n):
        A=np.r_[a*p,0]+np.r_[0,a*(1-p)]; B=np.r_[c*(1-p),0]+np.r_[0,c*p]
        a,c=(1-q)*A+q*B,q*A+(1-q)*B
    f=float((A+B)[:n//2+1].sum()); s=(1+(1-2*q/10)**n)/2; f2=s*f+(1-s)*(1-f)
    R=np.kron([[f,1-f],[1-f,f]],[[f2,1-f2],[1-f2,f2]])
    assert np.allclose(R.sum(1),1) and R.min()>=0
    return R,float(p)

def workload(ch,R):
    # Ideal local RF rotations and preparation assumed. 50 distinct circuits, 1000 shots each in X and Z.
    # CZ plus H on second qubit synthesizes CNOT; physical RF rotations remain uncompiled.
    had=t.tensor([[1,1],[1,-1]],dtype=C)/math.sqrt(2); K=t.kron(I2,had); HH=t.kron(had,had)
    rng=np.random.default_rng(20261208); rows=[]; records=[]; H2=-t.kron(Z,Z)-.7*(t.kron(X,I2)+t.kron(I2,X)); CX=t.eye(4,dtype=C)[[0,1,3,2]]
    fmt=struct.Struct('!BBHIIQBBHfI28s'); assert fmt.size==60
    for node,theta in enumerate(np.linspace(0,math.pi/2,50)):
        v=t.tensor([math.cos(theta/2),math.sin(theta/2)],dtype=C); ini=t.kron(had[:,0].contiguous(),v); v=K@ini; rho=v[:,None]@v.conj()[None,:]; out=t.einsum('ij,ijab->ab',rho,ch); out=K@out@K.mH
        ideal=CX@ini; idealE=float((ideal.conj()@H2@ideal).real); exact=[]; hs=[]
        for basis,rot in enumerate([t.eye(4,dtype=C),HH]):
            probs=(t.diag(rot@out@rot.mH).real.numpy()@R).clip(0); probs/=probs.sum(); exact.append(probs)
            samples=rng.choice(4,1000,p=probs)
            for shot,s in enumerate(samples):
                raw=fmt.pack(1,node,1,62,shot,shot*18100000,int(s),basis,15,.9999,1,b'\0'*28); records.append(raw+struct.pack('!I',zlib.crc32(raw)))
        rows.append(dict(node=node+1,theta=float(theta),ideal_E=idealE,prob_Z=exact[0].tolist(),prob_X=exact[1].tolist(),model_E=float(-exact[0]@np.array([1,-1,-1,1])-.7*exact[1]@np.array([2,0,0,-2]))))
    rng.shuffle(records); hist=np.zeros((50,2,4),int); seen=set()
    for p in records:
        assert zlib.crc32(p[:60])==struct.unpack('!I',p[60:])[0]
        _,node,_,job,shot,_,s,basis,*_=fmt.unpack(p[:60]); key=node,basis,shot; assert job==62 and key not in seen;seen.add(key);hist[node,basis,s]+=1
    assert len(seen)==100000 and np.all(hist.sum(2)==1000)
    for i,row in enumerate(rows):
        row['sample_E']=float(-hist[i,0]@np.array([1,-1,-1,1])/1000-.7*hist[i,1]@np.array([2,0,0,-2])/1000);row['counts']=hist[i].tolist()
    return rows

def run():
    start=time.perf_counter(); rows=[]; channels={}
    for T in [10.,25.,50.,100.]:
        r,U=propagate(T); D=correction(U); raw,_=metrics(r,U,t.eye(4,dtype=C)); m,_=metrics(r,U,D); rows.append(dict(T_us=T,Te_us=None,Tn_us=None,det_kHz=0,scale=1,raw_F=raw['F_avg'],**m))
        for Te in [1000.,3000.,10000.]:
            r,u=propagate(T,Te=Te,Tn=100000.); m,ch=metrics(r,u,D); rows.append(dict(T_us=T,Te_us=Te,Tn_us=100000.,det_kHz=0,scale=1,**m));channels[(T,Te)]=ch
    baseline=max((x for x in rows if x['Te_us']==3000.),key=lambda x:x['F_avg']); opt=[]
    for T0 in [20.,25.,30.,35.,40.,50.,60.,75.,100.]:
        for det0 in np.linspace(-.025,0,51):
            r,u=propagate(T0,float(det0),Te=3000.,Tn=100000.,steps=160); m,_=metrics(r,u,correction(u)); opt.append(dict(T_us=T0,det_MHz=float(det0),**m))
    best0=max(opt,key=lambda x:x['F_avg']); T=best0['T_us']; det0=best0['det_MHz']; r,U=propagate(T,det0); D=correction(U); r,U=propagate(T,det0,Te=3000.,Tn=100000.); m,ch=metrics(r,U,D); best=dict(T_us=T,det_MHz=det0,**m); channels[(T,3000.)]=ch
    stress=[]
    for det in [-.001,-.0001,0,.0001,.001]:
        for scale in [.999,1.,1.001]:
            r,u=propagate(T,det0+det,scale,3000.,100000.); m,_=metrics(r,u,D);stress.append(dict(det_kHz=det*1000,scale=scale,**m))
    r,u=propagate(T,det0,Te=3000.,Tn=100000.,steps=800); fine,_=metrics(r,u,D); conv=abs(fine['F_avg']-best['F_avg']); assert conv<1e-5
    # check exact ideal gate channel calculation independent of pulse
    ideal=t.zeros((4,4,12,12),dtype=C)
    for i in range(4):
      for j in range(4): ideal[i,j,4+i,4+j]=CZ[i,i]*CZ[j,j]
    test,_=metrics(ideal.reshape(16,12,12),eye,t.eye(4,dtype=C));assert abs(test['F_avg']-1)<1e-12
    R,p=readout(.5,1e-6,15); rows50=workload(channels[(T,3000.)],R); ix=int(np.argmin([v['sample_E'] for v in rows50]));
    # Independent validation of selected candidate, 100,000 samples per basis.
    pick=rows50[ix]; rng=np.random.default_rng(20261209); vZ=np.array([-1,1,1,-1]); vX=np.array([-1.4,0,0,1.4]); PZ=np.array(pick['prob_Z']); PX=np.array(pick['prob_X']); nval=100000; val=float(rng.multinomial(nval,PZ)@vZ/nval+rng.multinomial(nval,PX)@vX/nval); se=float(np.sqrt((PZ@(vZ**2)-(PZ@vZ)**2+PX@(vX**2)-(PX@vX)**2)/nval));
    # Gate only (no physical RF prep/reset overhead), readout fixed; replace 100us subtotal with actual modeled CZ duration.
    cycle=2*15*(.5+.1)+T/1000
    result=dict(status='MODEL ONLY',torch=t.__version__,resonance_MHz=freq,nearest_transition_MHz=float(min(abs((E[j]-E[i])-freq) for i,j in zip(G,t.arange(8,12)) if i!=a)),pulse_rows=rows,baseline_Te3ms=baseline,best_Te3ms=best,optimization=opt,stress=stress,convergence=conv,readout_matrix=R.tolist(),readout_single=p,readout_joint=float(R[0,0]),all50_readout=float(R[0,0]**50),cycle_subtotal_ms=cycle,projected_shots_s=50/(cycle/1000),samples=100000,selected=rows50[ix],validation=dict(shots=2*nval,energy=val,model_SE=se),ground=-math.sqrt(2.96),mean_abs_sample_model=float(np.mean([abs(v['sample_E']-v['model_E']) for v in rows50])),nodes=rows50,wall_s=time.perf_counter()-start)
    print(json.dumps(result,indent=2));return result
if __name__=='__main__':run()
