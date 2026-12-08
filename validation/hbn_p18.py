"""P18 timed two-qubit circuits using P8 finite selective MW and effective echo CZ,
P11 local memory transfer and P17 hypothetical external memory. Conditional TRL2.
No measured hyperfine interface, optical dynamics, QEC circuit, or Willow simulation.
Units MHz, us. Full two-qubit channel; memory local explicitly uses four spins.
"""
import math, itertools, csv, json, time
from pathlib import Path
from functools import lru_cache
import torch as T
from hbn_p8 import K,I,X,Y,Z,H,Sd,I4,I16,P,E,rho,reduce,selective,cz_echo,jval,check
from hbn_p11_repeat import roundtrip
T.set_num_threads(1); D=T.complex128
v=lambda a:a.T.contiguous().reshape(-1)
m=lambda a:a.reshape(4,4).T.contiguous()
su=lambda u:K(u.conj(),u)
CZ=T.diag(T.tensor([1,1,1,-1],dtype=D)); ID=T.eye(16,dtype=D)
ops=[[K(a,I) if q==0 else K(I,a) for a in P] for q in (0,1)]
def pauli(q,w): return sum(float(p)*su(u) for p,u in zip(w,ops[q]))
def thermal(q,dt,t1,t2):
    assert 0<t2<=2*t1 and dt>=0
    a,b=math.exp(-dt/t2),math.exp(-dt/t1)
    return pauli(q,[(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4])
def dep(q,F):
    p=1.5*(1-F);return pauli(q,[1-p,p/3,p/3,p/3])
def channel_check(S):
    J=T.zeros((16,16),dtype=D)
    for i,j in itertools.product(range(4),repeat=2):
        e=T.outer(E[:,i],E[:,j].conj());J+=K(e,m(S@v(e)))/4
    assert T.linalg.eigvalsh((J+J.mH)/2).min()>-1e-9
    assert T.max(T.abs(J-J.mH))<1e-9 and T.max(T.abs(v(I4).conj()@S-v(I4).conj()))<1e-9
    return float((T.trace(S).real+4)/20)
# Gates as elementary tuples; virtual Z/S and finite MW/CZ.
def R(q,axis,a): return ('R',q,axis,a)
def V(q,angle): return ('V',q,'Z',angle)
def had(q): return [V(q,math.pi),R(q,'Y',math.pi/2)]
def cnot(c,t): return had(t)+[('CZ',)]+had(t)
def grover():
    # Mark |11>, diffusion equivalent to -H^2 X^2 CZ X^2 H^2.
    return had(0)+had(1)+[('CZ',)]+had(0)+had(1)+[R(0,'X',math.pi),R(1,'X',math.pi),('CZ',),R(0,'X',math.pi),R(1,'X',math.pi)]+had(0)+had(1)
def dj(balanced):return [R(1,'X',math.pi)]+had(0)+had(1)+(cnot(0,1) if balanced else [])+had(0)
def mirror(n):
    blocks=[]
    for k in range(n//2):
        blocks.append([R(0,'X' if k%2==0 else 'Y',math.pi/2),R(1,'Y' if k%3==0 else 'X',math.pi/2),('CZ',)])
    inverse=lambda g: g if g[0]=='CZ' else g[:3]+(-g[3],)
    return sum(blocks,[])+[inverse(g) for b in reversed(blocks) for g in reversed(b)]
def ideal_gate(g):
    if g[0]=='CZ':return CZ
    _,q,axis,a=g;u=T.matrix_exp(-.5j*a*{'X':X,'Y':Y,'Z':Z}[axis]);return K(u,I) if q==0 else K(I,u)
@lru_cache(None)
def physical_gate(g,t2,pg,steps):
    j=jval(3,90);t1=100.; Rabi=16.; echo=50.
    if g[0]=='CZ':
        s,dt=cz_echo(j,echo,t1,t2,.5);s=su(K(Sd,Sd))@s
        # No additional CZ depolarization; echo model already includes errors.
    elif g[0]=='V':s,dt=su(ideal_gate(g)),0.
    else:
        _,q,axis,a=g;s,dt,_=selective(j,160,Rabi,t1,t2,q,abs(a),axis,steps)
        if a<0:
            z=su(ops[q][3]);s=z@s@z
        # Independent residual control Pauli fault, separate from modeled relaxation.
        s=pauli(q,[1-pg,pg/3,pg/3,pg/3])@s
    return s,dt
@lru_cache(None)
def pause(kind,wall,t2,steps):
    if kind=='idle':return thermal(1,wall,100,t2)@thermal(0,wall,100,t2)
    if kind=='local':
        # Fresh |00> nuclear register for each access; explicit four-spin transfer.
        assert wall>=1.2
        S,dt=roundtrip(t2=t2,nt1=1000.,nt2=162.,reset_us=1.,hold=wall-1.2,steps=steps)
        assert abs(dt-wall)<1e-9
        out=T.zeros_like(ID);n0=rho(E[:,0]);
        for i,j in itertools.product(range(4),repeat=2):
            a=T.outer(E[:,i],E[:,j].conj()); rr=(S@v(K(a,n0))).reshape(16,16).T.contiguous();out[:,j*4+i]=v(reduce(rr,'e'))
        channel_check(out);return out
    f=float(kind.split('_')[1]); assert wall>=2
    s=ID.clone()
    for q in (0,1):s=dep(q,f)@thermal(q,wall-2,1e6,1e6)@dep(q,f)@s
    channel_check(s);return s

def execute(name,gates,targets,t2,pg,kind,wall,naccess=1,steps=32,read=.01,pinit=.001):
    # Memory window scheduled at interior gate boundaries; equal elapsed idle control.
    boundaries={round((i+1)*len(gates)/(naccess+1)) for i in range(naccess)} if wall else set()
    assert len(boundaries)==(naccess if wall else 0)
    S=ID.clone();U=I4.clone();duration=0.;counts={'MW':0,'CZ':0,'virtual':0}
    for i,g in enumerate(gates):
        if i in boundaries:S=pause(kind,wall/naccess,t2,steps)@S;duration+=wall/naccess
        s,dt=physical_gate(g,t2,pg,steps);S=s@S;U=ideal_gate(g)@U;duration+=dt;counts['MW' if g[0]=='R' else ('CZ' if g[0]=='CZ' else 'virtual')]+=1
    init=pauli(1,[1-pinit,pinit,0,0])@pauli(0,[1-pinit,pinit,0,0])@v(rho(E[:,0]))
    r=m(S@init);check(r);target=U@E[:,0];ideal_success=sum(float(abs(target[i])**2) for i in targets);assert ideal_success>1-1e-10
    relative=su(U.mH)@S;Favg=channel_check(relative);state_f=float(T.vdot(target,r@target).real)
    probs=r.diag().real; b=T.tensor([[1-read,read],[read,1-read]],dtype=T.float64); observed=K(b,b)@probs
    b10=T.tensor([[.9,.1],[.1,.9]],dtype=T.float64);observed10=K(b10,b10)@probs
    return dict(circuit=name,T2e_us=t2,extra_MW_pauli=pg,memory=kind,pause_us=wall,accesses=naccess if wall and kind!='idle' else 0,total_us=duration,MW=counts['MW'],CZ=counts['CZ'],virtual=counts['virtual'],Favg=Favg,Fstate=state_f,success=sum(float(probs[i]) for i in targets),success_read1=sum(float(observed[i]) for i in targets),success_read10=sum(float(observed10[i]) for i in targets))
def main():
    start=time.perf_counter();circs=[('Grover',grover(),[3]),('DJ_balanced',dj(True),[2,3]),('DJ_constant',dj(False),[0,1])]+[(f'mirror_{n}',mirror(n),[0]) for n in (10,40,100)]
    rows=[]
    for name,gates,target in circs:
        for t2,pg in ((.2,.001),(1.,.001),(38.,.001),(100.,.0001)):
            rows.append(execute(name,gates,target,t2,pg,'idle',0))
        for wall in (11.,44.,110.):
            for kind in ('idle','local','diamond_0.95','diamond_0.995'):
                rows.append(execute(name,gates,target,38.,.001,kind,wall))
        if name.startswith('mirror'):
            for kind in ('idle','local','diamond_0.995'):
                rows.append(execute(name,gates,target,38.,.001,kind,44.,5))
    # Refined same parameters, fixed deterministic inputs; check success and process.
    for name,gates,target in (circs[0],circs[4]):
        for kind in ('idle','local','diamond_0.995'):
            a=execute(name,gates,target,38.,.001,kind,44.,steps=32);b=execute(name,gates,target,38.,.001,kind,44.,steps=64)
            assert max(abs(a[k]-b[k]) for k in ('Favg','success','Fstate'))<.002,(a,b)
    p=Path(__file__).parent
    with (p/'hbn_p18_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (p/'hbn_p18_results.json').write_text(json.dumps(dict(torch=T.__version__,rows=rows,checks='Choi CP/TP, ideal target, density matrix, six paired refinements passed',parameters={'r_nm':3,'delta_MHz':160,'Rabi_MHz':16,'echo_MHz':50,'T1e_us':100,'local_T1n_us':1000,'local_T2n_us':162,'A_eff_MHz':5,'local_reset_us':1,'pswap':.001,'preset':.0001,'diamond_T1_T2_us':1e6,'diamond_latency_us_per_direction':1,'pinit':.001},elapsed_s=time.perf_counter()-start),indent=2))
    print('rows',len(rows),'seconds',time.perf_counter()-start,'checks passed')
    for r in rows:
        if r['T2e_us']==38 and (r['pause_us']==0 or r['pause_us']==44 and r['accesses']<=1):print(r['circuit'],r['memory'],r['pause_us'],round(r['total_us'],4),*[round(100*r[k],4) for k in ('Favg','success','success_read1','success_read10')])
if __name__=='__main__':main()
