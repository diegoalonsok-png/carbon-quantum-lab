"""P14: continuous correlated OU across repeated finite-RF memory round trips.
Requires P8/P11, torch, numpy, numba. Conditional effective SWAP; OU acts during
storage only, evolves through transfer gaps. No optical dynamics or hardware data.
"""
import os, sys, math, csv, json
from pathlib import Path
import numpy as np
import torch as T
from numba import njit
T.set_num_threads(1)
for p in (Path(__file__).parent, Path(__file__).parent.parent/'hbn_p11',Path(__file__).parent.parent/'hbn_p8'):
    sys.path.insert(0,str(p))
from hbn_p11_repeat import transfer_map, vec, unvec
from hbn_p8 import K, I4, E, BELL, rho, reduce, P

def setup(ideal=False):
    pa=[K(a,b) for a in P for b in P]; init=K(rho(BELL),rho(E[:,0]))
    t,ts=transfer_map(5.,51.92/27,0 if ideal else .01,1e15 if ideal else 100.,1e15 if ideal else 38.,1e15 if ideal else 1000.,1e15 if ideal else 1000.,16,0 if ideal else .001)
    def apply(r):return unvec(t@vec(r))
    def coeff(r):return np.array([float(T.trace(a@r).real) for a in pa])
    initial=coeff(reduce(apply(init),'n'))
    A=np.zeros((16,16)); B=A.copy()
    for k,a in enumerate(pa):
        out=apply(K(rho(E[:,0]),a/4));B[:,k]=coeff(reduce(out,'e'));A[:,k]=coeff(reduce(apply(out),'n'))
    assert np.max(abs(A[0]-np.eye(16)[0]))<1e-10 and np.max(abs(B[0]-np.eye(16)[0]))<1e-10
    return initial,A,B,ts,pa

def schedule(spacing,shape,dt):
    n=round(8*spacing/dt); times=(np.arange(n)+.5)*dt; xy=np.zeros((n,2)); ends=np.zeros(n,dtype=np.bool_)
    for k,axis in enumerate([0,1,0,1,1,0,1,0]):
        center=(k+.5)*spacing; ix=np.flatnonzero((times>=center-.25)&(times<center+.25)); assert len(ix)>0
        w=np.ones(len(ix)) if shape!='gaussian' else np.exp(-.5*((times[ix]-center)/.1)**2)
        if shape!='idle':xy[ix,axis]=w*np.pi/(w.sum()*dt);ends[ix[-1]]=True
    if shape!='idle':assert abs(np.abs(xy).sum()*dt-8*np.pi)<1e-10
    return xy,ends

@njit(cache=True)
def step(M,x,y,z,dt,dp,dz):
    n=math.sqrt(x*x+y*y+z*z); c=math.cos(n*dt); s=math.sin(n*dt)
    if n>1e-30:x/=n;y/=n;z/=n
    for k in range(1,4):
        a=M[1,k]*dp;b=M[2,k]*dp;d=M[3,k]*dz;dot=x*a+y*b+z*d
        M[1,k]=(c*a+s*(y*d-z*b)+(1-c)*x*dot)*dp
        M[2,k]=(c*b+s*(z*a-x*d)+(1-c)*y*dot)*dp
        M[3,k]=(c*d+s*(x*b-y*a)+(1-c)*z*dot)*dz

@njit(cache=True)
def simulate(initial,A,B,xy,ends,dt,ts,corr,seed,samples,points,sigma=.06,tau=50.,p_rf=.0001,p_reset=.0001,t1=1000.,t2=1000.,continuous=True):
    np.random.seed(seed);out=np.zeros((len(points),samples,16));alpha=math.exp(-dt/tau);noise=sigma*math.sqrt(1-alpha*alpha);cr=math.sqrt(1-corr*corr);gap=math.exp(-2*ts/tau);gn=sigma*math.sqrt(1-gap*gap)
    dp=math.exp(-dt/(2*t2));dz=math.exp(-dt/(2*t1));rf=1-4*p_rf/3; reset=round(1./dt)
    for tr in range(samples):
        a=np.random.normal();b=np.random.normal();z1=sigma*a;z2=sigma*(corr*a+cr*b);v=initial.copy();q=0
        amp1=1+.02*np.random.normal();amp2=1+.02*np.random.normal()
        for n in range(1,points[-1]+1):
            if not continuous:
                a=np.random.normal();b=np.random.normal();z1=sigma*a;z2=sigma*(corr*a+cr*b)
            m1=np.eye(4);m2=np.eye(4)
            for k in range(len(xy)):
                a=np.random.normal();b=np.random.normal();z1=alpha*z1+noise*a;z2=alpha*z2+noise*(corr*a+cr*b)
                step(m1,xy[k,0]*amp1,xy[k,1]*amp1,z1,dt,dp,dz);step(m2,xy[k,0]*amp2,xy[k,1]*amp2,z2,dt,dp,dz)
                if k+1==reset:
                    m1[1:3,:]*=1-2*p_reset;m2[1:3,:]*=1-2*p_reset
                if ends[k]:m1[1:,:]*=rf;m2[1:,:]*=rf
            v=(m1@v.reshape(4,4)@m2.T).flatten()
            if n==points[q]:
                out[q,tr]=B@v;q+=1
                if q==len(points):break
            v=A@v
            a=np.random.normal();b=np.random.normal();z1=gap*z1+gn*a;z2=gap*z2+gn*(corr*a+cr*b)
    return out

def summarize(out,pa,points,spacing,shape,corr,dt,seed,continuous=True):
    rows=[]
    for i,n in enumerate(points):
        m=out[i].mean(0);r=sum(float(x)*p for x,p in zip(m,pa))/4
        assert abs(T.trace(r).item()-1)<1e-9 and T.linalg.eigvalsh(r).min()>-1e-9
        neg=float((-T.linalg.eigvalsh(r.reshape(2,2,2,2).permute(0,3,2,1).reshape(4,4))).clamp(min=0).sum())
        f=(1+out[i,:,5]-out[i,:,10]+out[i,:,15])/4
        assert abs(f.mean()-float(T.vdot(BELL,r@BELL).real))<1e-10
        rows.append(dict(spacing_us=spacing,shape=shape,corr=corr,cycles=int(n),cycle_us=8*spacing+.2,total_us=n*(8*spacing+.2),bell_overlap=float(f.mean()),MC_SE=float(f.std(ddof=1)/math.sqrt(len(f))),negativity=neg,dt_us=dt,seed=seed,samples=len(f),continuous_OU=continuous))
    return rows

def main():
    initial,A,B,ts,pa=setup(); i0,a0,b0,_,_=setup(True)
    assert np.max(abs(b0@i0-np.array([float(T.trace(p@rho(BELL)).real) for p in pa])))<1e-10
    xy,ends=schedule(1.,'square',.1)
    ideal=simulate(i0,a0,b0,xy,ends,.1,ts,0.,1,2,np.array([1,10]),sigma=0.,p_rf=0.,p_reset=0.,t1=1e15,t2=1e15)
    x,e=schedule(1.,'idle',.1); ideal=simulate(i0,a0,b0,x,e,.1,ts,0.,1,2,np.array([1,10]),sigma=0.,p_rf=0.,p_reset=0.,t1=1e15,t2=1e15)
    assert np.max(abs(ideal[-1,0]-b0@i0))<1e-9
    pts=np.array([1,10,100,1000]);rows=[]
    for spacing in (1.,2.):
        for corr in (0.,.9):
            for shape in ('idle','square','gaussian'):
                xy,ends=schedule(spacing,shape,.1);out=simulate(initial,A,B,xy,ends,.1,ts,corr,1401,128,pts)
                rows+=summarize(out,pa,pts,spacing,shape,corr,.1,1401);print(rows[-4:-1],flush=True)
    for shape in ('idle','square'):
        xy,ends=schedule(1.,shape,.05);out=simulate(initial,A,B,xy,ends,.05,ts,.9,1402,256,np.array([1,10,100]));rows+=summarize(out,pa,np.array([1,10,100]),1.,shape,.9,.05,1402)
    p=Path(__file__).parent
    with (p/'hbn_p14_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (p/'hbn_p14_results.json').write_text(json.dumps(dict(torch=T.__version__,rows=rows),indent=2));print('checks passed; rows',len(rows),flush=True)
if __name__=='__main__':main()
