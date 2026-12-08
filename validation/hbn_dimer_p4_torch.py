"""HBN-P4: 4-qubit conditional cycle. Torch complex128 CPU. Not hardware validation.
Order e1,e2,n1,n2. Exact electron Lindblad during echo; phenomenological local
SWAP/reset/idle/readout channels. All numerical scenarios uncalibrated except
nuclear T2 reference from literature (not measured under reset)."""
import torch as t, math, json
from pathlib import Path
t.set_num_threads(1)
D=t.complex128
I=t.eye(2,dtype=D); X=t.tensor([[0,1],[1,0]],dtype=D); Y=t.tensor([[0,-1j],[1j,0]],dtype=D); Z=t.diag(t.tensor([1,-1],dtype=D)); H=(X+Z)/math.sqrt(2); SD=t.diag(t.tensor([1,-1j],dtype=D)); SM=t.tensor([[0,1],[0,0]],dtype=D)
K=t.kron; I4=t.eye(4,dtype=D); I16=t.eye(16,dtype=D)
ket0=t.zeros(16,dtype=D); ket0[0]=1
bell=t.tensor([1,0,0,1],dtype=D)/math.sqrt(2); plusi=t.tensor([1,1j],dtype=D)/math.sqrt(2)
def op(a,q):
    out=t.ones((1,1),dtype=D)
    for k in range(4): out=K(out,a if k==q else I)
    return out
OPS={(k,i):op(a,k) for k in range(4) for i,a in enumerate((X,Y,Z))}
def unit(r,u): return u@r@u.mH
def pauli(r,q,p): return (1-p)*r+p/3*sum(unit(r,OPS[q,k]) for k in range(3))
def phase(r,q,p): return (1-p)*r+p*unit(r,OPS[q,2])
def reset(r,q):
    a=op(t.diag(t.tensor([1,0],dtype=D)),q); b=op(SM,q)
    return unit(r,a)+unit(r,b)
def swap(q,p):
    u=t.zeros((16,16),dtype=D)
    for k in range(16):
        bits=list(f'{k:04b}'); bits[q],bits[p]=bits[p],bits[q]; u[int(''.join(bits),2),k]=1
    return u
SW=[swap(0,2),swap(1,3)]
def reduced(r,qs):
    rest=[q for q in range(4) if q not in qs]; n=2**len(qs); m=2**len(rest)
    v=r.reshape([2]*8).permute(qs+rest+[q+4 for q in qs]+[q+4 for q in rest]).reshape(n,m,n,m)
    return t.einsum('abcb->ac',v)
def fidelity(r,ket): return float((ket.conj()@r@ket).real)
def idle(r,q,dt,t1,t2):
    assert t2<=2*t1
    a=math.exp(-dt/t2); b=math.exp(-dt/t1)
    probs=[(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4]
    return probs[0]*r+sum(probs[k+1]*unit(r,OPS[q,k]) for k in range(3))
def liouv(h,t1,t2):
    l=-1j*(K(I4,h)-K(h.T.contiguous(),I4)); gp=1/t2-1/(2*t1)
    assert gp>=0
    for a,rate in [(SM,1/(2*t1)),(SM.mH,1/(2*t1)),(Z,gp/2)]:
        for b in (K(a.contiguous(),I),K(I,a.contiguous())):
            c=b.mH@b
            l+=rate*(K(b.conj().contiguous(),b)-.5*K(I4,c)-.5*K(c.T.contiguous(),I4))
    return l
def prop(r,h,dt,t1,t2):
    s=t.matrix_exp(liouv(h,t1,t2)*dt)
    # Apply channel to electron subsystem, preserving e-n correlations.
    blocks=r.reshape(4,4,4,4).permute(1,3,2,0).reshape(16,16)
    blocks=blocks@s.T
    return blocks.reshape(4,4,4,4).permute(3,0,2,1).reshape(16,16)
def gate(r,dist,t1,t2,rabi,offset,ideal=False):
    j=51.92/dist**3; duration=1/(2*j)
    h=2*math.pi*(j*K(Z,Z)/4+offset*(K(Z,I)-K(I,Z))/2)
    if ideal: return unit(r,K(t.matrix_exp(-1j*2*math.pi*j*K(Z,Z)/4*duration),I4)),duration
    tp=1/(2*rabi); free=duration-2*tp
    if free<0: raise ValueError('pulses exceed gate duration')
    hp=h+math.pi*rabi*(K(X,I)+K(I,X))
    for hh,dt in [(h,free/4),(hp,tp),(h,free/2),(hp,tp),(h,free/4)]: r=prop(r,hh,dt,t1,t2)
    return r,duration
def transfer(r,p):
    for k,u in enumerate(SW):
        r=unit(r,u); r=pauli(r,k,p); r=pauli(r,k+2,p)
    return r
def cycle(dist=3,t1=100,t2=38,rabi=20,offset=.5,pinit=.01,psingle=.001,pswap=.005,preset=.0001,nreset=1,reset_us=5,hold_us=10,nt1=1000,nt2=162,read_error=.1,ideal=False):
    r=t.outer(ket0,ket0.conj())
    if ideal: pinit=psingle=pswap=preset=offset=read_error=reset_us=hold_us=0
    for q in range(4): r=(1-pinit)*r+pinit*unit(r,OPS[q,0])
    for q in (0,1): r=pauli(unit(r,op(H,q)),q,psingle)
    r,dt=gate(r,dist,t1,t2,rabi,offset,ideal)
    for q in (0,1): r=pauli(unit(r,op(SD,q)),q,psingle)
    r=pauli(unit(r,op(H,1)),1,psingle)
    prep=fidelity(reduced(r,[0,1]),bell)
    r=transfer(r,pswap); stored=fidelity(reduced(r,[2,3]),bell)
    for q in (0,1): r=reset(r,q)
    for q in (2,3):
        r=idle(r,q,nreset*reset_us+hold_us,nt1,nt2)
        r=phase(r,q,(1-(1-2*preset)**nreset)/2)
    mem=fidelity(reduced(r,[2,3]),bell)
    r=transfer(r,pswap); re=reduced(r,[0,1]); recovered=fidelity(re,bell)
    zz=float(t.trace(re@K(Z,Z)).real); xx=float(t.trace(re@K(X,X)).real); yy=float(t.trace(re@K(Y,Y)).real)
    assert abs(float(t.trace(r).real)-1)<1e-9 and float(t.linalg.eigvalsh(r).min())>-1e-9
    return dict(gate_us=dt,prep=prep,stored=stored,after_reset_idle=mem,recovered=recovered,XX=xx,YY=yy,ZZ=zz,observed_XX=xx*(1-2*read_error)**2,observed_YY=yy*(1-2*read_error)**2,observed_ZZ=zz*(1-2*read_error)**2,readout_witness=(1+(xx-yy+zz)*(1-2*read_error)**2)/4)
def phase_test():
    # Independently verify that a complex amplitude survives ideal SWAP/reset/SWAP.
    v=K(K(plusi,I[:,0]),K(I[:,0],I[:,0])); r=t.outer(v,v.conj()); r=transfer(r,0); r=reset(reset(r,0),1); r=transfer(r,0)
    return fidelity(reduced(r,[0]),plusi)
if __name__=='__main__':
    ideal=cycle(ideal=True); assert abs(ideal['recovered']-1)<1e-10
    assert abs(phase_test()-1)<1e-10
    # Electron subsystem channel also agrees with direct 4x4 evolution on a product state in the unitary limit.
    r=t.outer(ket0,ket0.conj()); a=prop(r,2*math.pi*K(X,I)/2,.5,1e12,1e12); assert fidelity(reduced(a,[0]),I[:,1])>1-1e-10
    base=cycle(); assert base['stored']<=base['prep']+1e-9 and base['recovered']<=base['stored']+1e-9
    cases={f'{r}nm_T2_{T}us':cycle(dist=r,t2=T) for r in (3,5,10) for T in (1,10,38)}
    resets={str(n):{'reset':cycle(nreset=n),'matched_idle':cycle(nreset=n,preset=0)} for n in (1,10,100,1000)}
    out=dict(torch=t.__version__,model='conditional, uncalibrated',ideal=ideal,phase_test=phase_test(),base=base,cases=cases,resets=resets)
    Path(__file__).with_name('hbn_dimer_p4_results.json').write_text(json.dumps(out,indent=2))
    print('four explicit checks + density matrix checks passed'); print('base',base); print('distances',[(k,round(v['recovered']*100,3)) for k,v in cases.items()]); print('reset',[(k,round(v['reset']['recovered']*100,3),round(v['matched_idle']['recovered']*100,3)) for k,v in resets.items()]); print('ideal',ideal['recovered'],'phase',phase_test())
