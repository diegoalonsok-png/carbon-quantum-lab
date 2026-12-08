"""P17 conditional memory-access budget. Torch density matrices and reference Choi.
No measured hBN-diamond interface. Exponential effective idle model; no active gates.
F_access is average one-qubit fidelity for a one-way depolarizing channel.
Each access is a write+read; total hold excludes transfer time.
"""
import torch as t, math, csv, itertools
from pathlib import Path
t.set_num_threads(1)
D=t.complex128; I=t.eye(2,dtype=D); X=t.tensor([[0,1],[1,0]],dtype=D); Y=t.tensor([[0,-1j],[1j,0]],dtype=D); Z=t.diag(t.tensor([1,-1],dtype=D)); P=[I,X,Y,Z]
phi=t.tensor([1,0,0,1],dtype=D)/math.sqrt(2); bell=t.outer(phi,phi.conj())
K=lambda a,b:t.kron(a.contiguous(),b.contiguous())
def channel(t1,t2,dt,f,n):
    assert 0<t2<=2*t1 and .5<=f<=1 and n>=1
    a=math.exp(-dt/t2)*(2*f-1)**(2*n); b=math.exp(-dt/t1)*(2*f-1)**(2*n)
    w=[(1+b+2*a)/4,(1-b)/4,(1-b)/4,(1+b-2*a)/4]
    assert min(w)>-1e-12
    J=sum(p*K(I,u)@bell@K(I,u).mH for p,u in zip(w,P))
    assert abs(t.trace(J).item()-1)<1e-12 and t.linalg.eigvalsh(J).min()>-1e-12
    fe=float(t.vdot(phi,J@phi).real); fa=(2*fe+1)/3
    # independent channels on both halves of a Bell pair
    r=sum(p*q*K(u,v)@bell@K(u,v).mH for p,u in zip(w,P) for q,v in zip(w,P))
    fb=float(t.vdot(phi,r@phi).real)
    neg=float((-t.linalg.eigvalsh(r.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4))).clamp(min=0).sum())
    assert abs(fa-(.5+(2*a+b)/6))<1e-12
    assert abs(fb-(1+2*a*a+b*b)/4)<1e-12
    return fa,fb,neg

def main():
    rows=[]
    # hBN 162us measured Hahn; T1 assumed. Diamond 1s effective coherence target based on precedent; T1 assumed.
    cases=[('hBN_reference',1000.,162.,.995),('hBN_protected_target',1000.,1000.,.995)]+[(f'diamond_F{f}',1e6,1e6,f) for f in (.90,.95,.99,.995,.999)]
    for (name,t1,t2,f),hold,n in itertools.product(cases,(0,1,10,100,1000,10000),(1,10,100,1000)):
        fa,fb,neg=channel(t1,t2,hold,f,n)
        rows.append(dict(case=name,T1_us=t1,T2_us=t2,F_access=f,hold_us=hold,roundtrips=n,Favg=fa,Fbell=fb,negativity=neg))
    assert abs(channel(1e20,1e20,0,1,1000)[0]-1)<1e-12
    p=Path(__file__).with_name('hbn_p17_results.csv')
    with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('Torch',t.__version__,'rows',len(rows),'Choi and Bell checks passed')
    for r in rows:
        if r['roundtrips']==1 and r['hold_us'] in (10,100,1000) and r['case'] in ('hBN_reference','hBN_protected_target','diamond_F0.95','diamond_F0.99','diamond_F0.995'):print(r['case'],r['hold_us'],round(r['Favg']*100,4),round(r['Fbell']*100,4))
    print('access sensitivity diamond 0.995 at hold=100us:')
    for n in (1,10,100,1000):print(n,channel(1e6,1e6,100,.995,n))
    for hold in (10,100,1000):
        local=channel(1000,162,hold,.995,1)[0]; a=math.exp(-hold/1e6); req=(1+math.sqrt(max(0,(2*local-1)/a)))/2
        print('crossover hold, diamond access fidelity',hold,req)
if __name__=='__main__':main()
