"""HBN-P8: four-qubit conditional hybrid dimer cycle. Not hardware validation.
Units MHz, microseconds; PyTorch complex128 CPU. Effective S=1/2 qubits.
"""
import math, itertools, csv, json
from functools import lru_cache
from pathlib import Path
import torch as T
T.set_num_threads(1)
D=T.complex128; I=T.eye(2,dtype=D); X=T.tensor([[0,1],[1,0]],dtype=D); Y=T.tensor([[0,-1j],[1j,0]],dtype=D); Z=T.diag(T.tensor([1,-1],dtype=D)); Sm=T.tensor([[0,1],[0,0]],dtype=D); H=(X+Z)/math.sqrt(2); Sd=T.diag(T.tensor([1,-1j],dtype=D)); S=Sd.mH
K=lambda a,b:T.kron(a.contiguous(),b.contiguous()); I4=T.eye(4,dtype=D); I16=T.eye(16,dtype=D)
P=(I,X,Y,Z); BELL=T.tensor([1,0,0,1],dtype=D)/math.sqrt(2); E=T.eye(4,dtype=D)
def op(a,q):
    u=T.ones((1,1),dtype=D)
    for k in range(4):u=K(u,a if k==q else I)
    return u
O=[[op(a,q) for a in P] for q in range(4)]
def unit(r,u):return u@r@u.mH
def rho(v):return T.outer(v,v.conj())
def mix(r,q,p):return sum(float(w)*unit(r,u) for w,u in zip(p,O[q]))
def idle(r,q,dt,t1,t2):
    assert 0<t2<=2*t1 and dt>=0
    a=math.exp(-dt/t2); b=math.exp(-dt/t1)
    return mix(r,q,[(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4])
def reduce(r,which):
    r=r.reshape(4,4,4,4)
    return T.einsum('abcb->ac',r) if which=='e' else T.einsum('abad->bd',r)
def fid(r,v):return float(T.vdot(v,r@v).real)
def check(r):
    assert abs(T.trace(r).item()-1)<1e-9
    assert T.linalg.eigvalsh(r).min()>-1e-9
    assert T.max(T.abs(r-r.mH))<1e-9

def jval(r,beta):return 51.92/r**3*(1-3*math.cos(math.radians(beta))**2)
def L(h):return -1j*(K(I4,h)-K(h.T,I4))
@lru_cache(None)
def diss(t1,t2):
    assert 0<t2<=2*t1
    out=T.zeros((16,16),dtype=D)
    for a,g in [(Sm,1/(2*t1)),(Sm.mH,1/(2*t1)),(Z,(1/t2-1/(2*t1))/2)]:
        for b in (K(a,I),K(I,a)):
            c=b.mH@b;out+=g*(K(b.conj(),b)-.5*K(I4,c)-.5*K(c.T,I4))
    return out
def electron(r,superop):
    blocks=r.reshape(4,4,4,4).permute(1,3,2,0).reshape(16,16)@superop.T
    return blocks.reshape(4,4,4,4).permute(3,0,2,1).reshape(16,16)
def elstage(r,superop,dt,nt1,nt2):
    r=electron(r,superop)
    for q in (2,3):r=idle(r,q,dt,nt1,nt2)
    return r
@lru_cache(None)
def selective(j,delta,R,t1,t2,q,angle,axis,steps):
    # Common rotating frame; target frequency resonant, spectator detuned.
    a=Y if axis=='Y' else X
    z=K(I,Z) if q==0 else K(Z,I)
    target=K(a,I) if q==0 else K(I,a)
    delta=delta if q==0 else -delta
    h=2*math.pi*(delta*z/2+j*(K(Z,Z)-(K(X,X)+K(Y,Y))/2)/4)
    dt=angle/(2*math.pi*R); u=T.eye(16,dtype=D)
    w=T.exp(-.5*((T.arange(steps,dtype=T.float64)+.5)/steps-.5)**2/.2**2);w/=w.mean()
    drive=math.pi*R*(K(a,I)+K(I,a))
    for x in w:u=T.matrix_exp((L(h+x*drive)+diss(t1,t2))*(dt/steps))@u
    ideal=T.matrix_exp(-1j*angle*target/2); idealS=K(ideal.conj(),ideal)
    def frame(phi):
        v=T.matrix_exp(1j*(math.pi*delta*dt+phi/2)*z);return K(v.conj(),v)@u
    def f(phi):return float(T.trace(idealS.mH@frame(phi)).real)
    f0,fp,fm=f(0),f(math.pi/2),f(-math.pi/2);phase=math.atan2((fp-fm)/2,f0-(fp+fm)/2)
    return frame(phase),dt,(f(phase)+4)/20
@lru_cache(None)
def cz_echo(j,R,t1,t2,off):
    # Effective independently resonant two-tone frame: flip-flop and cross-tone terms omitted here.
    duration=1/(2*abs(j)); tp=1/(2*R);free=duration-2*tp
    if free<0:raise ValueError('echo pulses exceed gate duration')
    h=2*math.pi*(j*K(Z,Z)/4+off*(K(Z,I)-K(I,Z))/2); hp=h+math.pi*R*(K(X,I)+K(I,X)); a=T.eye(16,dtype=D)
    for hh,dt in ((h,free/4),(hp,tp),(h,free/2),(hp,tp),(h,free/4)):a=T.matrix_exp((L(hh)+diss(t1,t2))*dt)@a
    return a,duration
@lru_cache(None)
def swap_step(A,j,residual,steps):
    # Engineered resonant exchange, NOT bare hyperfine tensor. Both local SWAPs parallel.
    h=sum(O[e][k]@O[e+2][k] for e in (0,1) for k in (1,2,3))*A/4+residual*j*O[0][3]@O[1][3]/4
    dt=1/(2*A);u=T.matrix_exp(-1j*2*math.pi*h*dt/steps)
    return u,dt

def transfer(r,A,j,residual,t1,t2,nt1,nt2,steps,p):
    u,dt=swap_step(A,j,residual,steps)
    for _ in range(steps):
        for q in range(4):r=idle(r,q,dt/(2*steps),*( (t1,t2) if q<2 else (nt1,nt2)))
        r=unit(r,u)
        for q in range(4):r=idle(r,q,dt/(2*steps),*((t1,t2) if q<2 else (nt1,nt2)))
    for q in range(4):r=mix(r,q,[1-p,p/3,p/3,p/3])
    return r,dt

def cycle(rnm=5,beta=90,delta=160,R=16,echoR=20,off=.5,t1=100,t2=38,nt1=1000,nt2=162,A=1,residual=.1,hold=10,reset_us=5,preset=.0001,pswap=.005,pinit=.01,read=.1,nreset=1,steps=16,pulsesteps=32,kind='bell',return_density=False):
    j=jval(rnm,beta); r=rho(I16[:,0]); time=0; sel=[]
    for q in range(4):r=mix(r,q,[1-pinit,pinit,0,0])
    def pulse(r,q,angle,axis):
        a,dt,f=selective(j,delta,R,t1,t2,q,angle,axis,pulsesteps);sel.append(f)
        return elstage(r,a,dt,nt1,nt2),dt
    def had(r,q):return pulse(unit(r,O[q][3]),q,math.pi/2,'Y')
    if kind=='bell':
        for q in (0,1):r,dt=had(r,q);time+=dt
        a,dt=cz_echo(j,echoR,t1,t2,off);r=elstage(r,a,dt,nt1,nt2);time+=dt
        for q in (0,1):r=unit(r,op(Sd if j>0 else S,q))
        r,dt=had(r,1);time+=dt;target=BELL
    else:
        for q,x in enumerate(kind):
            if x=='1':r,dt=pulse(r,q,math.pi,'X');time+=dt
        target=E[:,int(kind,2)]
    check(r);prep=fid(reduce(r,'e'),target)
    r,dt=transfer(r,A,j,residual,t1,t2,nt1,nt2,steps,pswap);time+=dt;stored=fid(reduce(r,'n'),target)
    for _ in range(nreset):
        r=K(rho(E[:,0]),reduce(r,'n'))
        for q in (2,3):r=idle(r,q,reset_us,nt1,nt2);r=mix(r,q,[1-preset,0,0,preset])
        time+=reset_us
    for q in range(4):r=idle(r,q,hold,*((t1,t2) if q<2 else (nt1,nt2)))
    time+=hold;mem=fid(reduce(r,'n'),target)
    r,dt=transfer(r,A,j,residual,t1,t2,nt1,nt2,steps,pswap);time+=dt;check(r);e=reduce(r,'e');rec=fid(e,target)
    if return_density: return e
    xx,yy,zz=[float(T.trace(e@K(p,p)).real) for p in (X,Y,Z)]
    witness=(1+(xx-yy+zz)*(1-2*read)**2)/4 if kind=='bell' else None
    probs=e.diag().real; m=T.tensor([[1-read,read],[read,1-read]],dtype=T.float64);observed=K(m,m)@probs
    return dict(prep=prep,stored=stored,after_reset_hold=mem,recovered=rec,raw_Bell_overlap_estimate=witness,observed_Z_probabilities=observed.tolist(),elapsed_us=time,selective_gate_min=min(sel,default=1),XX=xx,YY=yy,ZZ=zz)

def main():
    baseline=cycle(); faster=dict(rnm=3,delta=160,R=16,echoR=100,A=5,residual=.01,reset_us=1,hold=1,pswap=.001,pinit=.001,read=.01)
    optimistic=cycle(**faster)
    idealish=cycle(**(faster|dict(t1=1e8,t2=1e8,nt1=1e8,nt2=1e8,preset=0,pswap=0,pinit=0,read=0,off=0,residual=0,delta=10000,R=128,echoR=1000)))
    # Exact logical SWAP on a complex entangled input, with no residual/noise.
    v=K(T.tensor([1,0,0,1j],dtype=D)/math.sqrt(2),E[:,0]);u,_=swap_step(1,1,0,1);a=unit(rho(v),u);assert fid(reduce(a,'n'),v.reshape(4,4)[:,0])>1-1e-12
    a=K(rho(E[:,0]),reduce(a,'n'));a=unit(a,u);assert fid(reduce(a,'e'),v.reshape(4,4)[:,0])>1-1e-12
    assert abs(jval(5,54.735610317245346))<1e-12
    assert idealish['recovered']>.999
    refined=cycle(**(faster|dict(steps=32,pulsesteps=64)));assert abs(refined['recovered']-optimistic['recovered'])<.001
    rows=[]
    for r,te,tn,A,hold in itertools.product((3,5),(1,10,38),(16.6,162),(1,5),(0,10)):
        kw=faster|dict(rnm=r,t2=te,nt2=tn,A=A,hold=hold);rows.append(dict(r_nm=r,T2e_us=te,T2n_us=tn,A_eff_MHz=A,hold_us=hold,**cycle(**kw)))
    basis={b:cycle(**(faster|dict(kind=b))) for b in ('00','01','10','11')}
    reset={str(n):cycle(**(faster|dict(nreset=n,hold=0))) for n in (1,10,100)}
    out=dict(torch=T.__version__,baseline=baseline,baseline_parameters={'rnm':5,'delta':160,'R':16,'echoR':20,'off':.5,'t1':100,'t2':38,'nt1':1000,'nt2':162,'A':1,'residual':.1,'hold':10,'reset_us':5,'preset':.0001,'pswap':.005,'pinit':.01,'read':.1},optimistic_parameters=faster,optimistic=optimistic,refined=refined,near_ideal=idealish,basis=basis,resets=reset,sweep=rows)
    p=Path(__file__).parent;(p/'hbn_p8_results.json').write_text(json.dumps(out,indent=2));
    with (p/'hbn_p8_sweep.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('5 explicit checks + density matrix checks passed; torch',T.__version__)
    for name,z in [('baseline',baseline),('optimistic',optimistic),('refined',refined),('near_ideal',idealish),('best',max(rows,key=lambda x:x['recovered']))]:print(name,json.dumps(z))
    print('sweep',len(rows),'above .9',sum(x['recovered']>=.9 for x in rows),'above .99',sum(x['recovered']>=.99 for x in rows))
    print('basis',[(b,x['recovered']) for b,x in basis.items()]); print('reset',[(n,x['recovered']) for n,x in reset.items()])
if __name__=='__main__':main()
