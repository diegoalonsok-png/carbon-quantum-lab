"""P11: repeated memory round trips, NOT full repeated computation or optical readout.
Requires torch and hbn_p8.py in same directory or PYTHONPATH. MHz, microseconds.
No device data. No state replacement between cycles except modeled electron reset.
"""
import torch as T, math, json, csv
from pathlib import Path
from hbn_p8 import K, I4, I16, O, E, BELL, rho, reduce, fid, check, jval, swap_step, transfer, idle, mix
T.set_num_threads(1)
D=T.complex128
vec=lambda x:x.T.contiguous().reshape(-1)
unvec=lambda v:v.reshape(16,16).T.contiguous()
def superu(u):return K(u.conj(),u)
P=[[superu(u) for u in a] for a in O]
def local(q,w):return sum(float(x)*s for x,s in zip(w,P[q]))
def noise(dt,t1,t2,nt1,nt2):
    s=T.eye(256,dtype=D)
    for q in range(4):
        a,b=(t1,t2) if q<2 else (nt1,nt2)
        l,h=math.exp(-dt/b),math.exp(-dt/a)
        s=local(q,[(1+h+2*l)/4,(1-h)/4,(1-h)/4,(1+h-2*l)/4])@s
    return s

def transfer_map(A,j,residual,t1,t2,nt1,nt2,steps,pswap):
    u,dt=swap_step(A,j,residual,steps)
    N=noise(dt/(2*steps),t1,t2,nt1,nt2)
    s=T.linalg.matrix_power(N@superu(u)@N,steps)
    for q in range(4):s=local(q,[1-pswap,pswap/3,pswap/3,pswap/3])@s
    return s,dt

def roundtrip(rnm=3,beta=90,A=5,residual=.01,t1=100,t2=38,nt1=1000,nt2=162,steps=16,pswap=.001,reset_us=1,preset=.0001,hold=0):
    j=jval(rnm,beta)
    tr,dt=transfer_map(A,j,residual,t1,t2,nt1,nt2,steps,pswap)
    R=sum(superu(K(T.outer(E[:,0],E[:,i].conj()),I4)) for i in range(4))
    # As P8, electron reset is ideal replacement and electrons idle noiselessly during reset.
    for q in (2,3):
        l,h=math.exp(-reset_us/nt2),math.exp(-reset_us/nt1)
        R=local(q,[1-preset,0,0,preset])@local(q,[(1+h+2*l)/4,(1-h)/4,(1-h)/4,(1+h-2*l)/4])@R
    return tr@noise(hold,t1,t2,nt1,nt2)@R@tr,2*dt+reset_us+hold

def run():
    init=K(rho(BELL),rho(E[:,0])); trace=vec(I16)
    base=dict(rnm=3,A=5,residual=.01,t1=100,t2=38,nt1=1000,nt2=162,steps=16,pswap=.001,reset_us=1,preset=.0001,hold=0)
    s,dt=roundtrip(**base); j=jval(3,90)
    direct,_=transfer(init,5,j,.01,100,38,1000,162,16,.001)
    direct=K(rho(E[:,0]),reduce(direct,'n'))
    for q in (2,3):direct=idle(direct,q,1,1000,162);direct=mix(direct,q,[.9999,0,0,.0001])
    direct,_=transfer(direct,5,j,.01,100,38,1000,162,16,.001)
    assert T.max(T.abs(unvec(s@vec(init))-direct))<1e-11
    ideal,_=roundtrip(**(base|dict(t1=1e15,t2=1e15,nt1=1e15,nt2=1e15,residual=0,pswap=0,preset=0)))
    assert T.max(T.abs(unvec(T.linalg.matrix_power(ideal,100)@vec(init))-init))<1e-9
    rows=[]
    for name,kw in [('reference',base),('optimistic',base|dict(t2=100,nt2=1000,pswap=.0001,reset_us=.25)),('optimistic_no_extra_reset_phase',base|dict(t2=100,nt2=1000,pswap=.0001,reset_us=.25,preset=0))]:
        s,dt=roundtrip(**kw)
        assert T.max(T.abs(trace.conj()@s-trace.conj()))<1e-10
        for n in (1,10,100,1000,10000):
            r=unvec(T.linalg.matrix_power(s,n)@vec(init));check(r);e=reduce(r,'e')
            f=fid(e,BELL)
            rows.append(dict(scenario=name,cycles=n,cycle_us=dt,total_us=n*dt,bell_overlap=f,negativity=float((-T.linalg.eigvalsh(e.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4))).clamp(min=0).sum())))
    p=Path(__file__).parent
    (p/'hbn_p11_results.json').write_text(json.dumps(dict(torch=T.__version__,base=base,rows=rows),indent=2))
    with (p/'hbn_p11_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in rows:print(r)
    print('Direct P8 consistency, ideal 100-round-trip identity, trace preservation and state checks passed')
if __name__=='__main__':run()
