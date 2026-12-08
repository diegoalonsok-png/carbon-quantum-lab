"""P15: parked nuclear memory vs repeated transfers at equal time/reset count.
Conditional P14 model, not concurrent electronic gates or microscopic optical dynamics.
Run with P14/P11/P8 in same directory or PYTHONPATH. Time us, noise rad/us.
"""
import sys, math, csv, json
from pathlib import Path
import numpy as np
import torch as T
from numba import njit
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'hbn_p14'))
from hbn_p14 import setup,schedule,step,summarize

@njit(cache=True)
def simulate_park(initial,A,B,xy,ends,dt,ts,corr,seed,samples,points,parked,sigma=.06,tau=50.,p_rf=.0001,p_reset=.0001,t1=1000.,t2=1000.,amp_sd=.02):
    np.random.seed(seed)
    out=np.zeros((len(points),samples,16)); alpha=math.exp(-dt/tau); noise=sigma*math.sqrt(1-alpha*alpha); cr=math.sqrt(1-corr*corr)
    dp=math.exp(-dt/(2*t2));dz=math.exp(-dt/(2*t1));rf=1-4*p_rf/3;reset=round(1./dt);gap=round(2*ts/dt)
    for tr in range(samples):
        a=np.random.normal();b=np.random.normal();z1=sigma*a;z2=sigma*(corr*a+cr*b);v=initial.copy();q=0
        amp1=1+amp_sd*np.random.normal();amp2=1+amp_sd*np.random.normal()
        for n in range(1,points[-1]+1):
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
            if not parked:v=A@v
            # Matched physical time and identical OU innovations; OU does not act in the effective transfer Hamiltonian.
            m1=np.eye(4);m2=np.eye(4)
            for k in range(gap):
                a=np.random.normal();b=np.random.normal();z1=alpha*z1+noise*a;z2=alpha*z2+noise*(corr*a+cr*b)
                if parked:
                    step(m1,0.,0.,z1,dt,dp,dz);step(m2,0.,0.,z2,dt,dp,dz)
            if parked:v=(m1@v.reshape(4,4)@m2.T).flatten()
    return out

def main():
    initial,A,B,ts,pa=setup();i0,a0,b0,_,_=setup(True)
    pts=np.array([1,10,100,1000]);rows=[]
    xy,ends=schedule(1.,'square',.1)
    for park in (False,True):
        ideal=simulate_park(i0,a0,b0,xy,ends,.1,ts,.9,1,2,np.array([1,10]),park,sigma=0.,p_rf=0.,p_reset=0.,t1=1e15,t2=1e15,amp_sd=0.)
        assert np.max(abs(ideal[-1]-b0@i0))<1e-9
    for dt,samples,seed in ((.1,128,1501),(.05,256,1502)):
        pp=pts if dt==.1 else pts[:3]
        for shape in ('idle','square'):
            xy,ends=schedule(1.,shape,dt)
            outs=[]
            for park in (False,True):
                out=simulate_park(initial,A,B,xy,ends,dt,ts,.9,seed,samples,pp,park)
                rr=summarize(out,pa,pp,1.,shape,.9,dt,seed)
                for r in rr:r['protocol']='parked' if park else 'repeated';r['transfers']=2 if park else 2*r['cycles']
                rows+=rr;outs.append(out)
                print([(r['protocol'],r['shape'],r['cycles'],r['bell_overlap'],r['negativity']) for r in rr],flush=True)
            assert np.max(abs(outs[0][0]-outs[1][0]))<1e-12
    p=Path(__file__).parent
    with (p/'hbn_p15_results.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    (p/'hbn_p15_results.json').write_text(json.dumps({'torch':T.__version__,'rows':rows,'note':'matched time and reset count; read only once for parked protocol; no concurrent electron gates'},indent=2))
    print('checks passed',len(rows))
if __name__=='__main__':main()
