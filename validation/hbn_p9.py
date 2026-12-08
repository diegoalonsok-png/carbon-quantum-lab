"""P9: phase correction and pulse amplitude sweep. P8 effective model, no hardware calibration."""
import torch as T, math, itertools, json, csv
from pathlib import Path
from hbn_p8 import cycle, BELL, fid, K, I, Z
BASE=dict(rnm=3,delta=160,R=16,echoR=100,A=5,residual=.01,reset_us=1,hold=0,pswap=.001,pinit=.001,read=.01)
def evaluate(kw):
    e=cycle(**kw,return_density=True)
    f=fid(e,BELL)
    phase=float(T.angle(e[0,3]))
    # Rz(phi) on one spin multiplies rho00,11 by exp(-i phi).
    u=K(T.matrix_exp(-.5j*phase*Z),I)
    fz=fid(u@e@u.mH,BELL)
    cap=float(T.linalg.eigvalsh(e)[-1])
    assert fz>=f-1e-10 and cap>=fz-1e-10 and abs(T.trace(e).item()-1)<1e-9
    return dict(F=f,F_phase=fz,unitary_upper_bound=cap,phase_rad=phase,purity=float(T.trace(e@e).real))
if __name__=='__main__':
    base=evaluate(BASE)
    rows=[]
    for R,echoR in itertools.product((8,12,16,20,24,32),(20,50,100,200)):
        rows.append(dict(R_MHz=R,echoR_MHz=echoR,**evaluate(BASE|dict(R=R,echoR=echoR))))
    best=max(rows,key=lambda x:x['F_phase'])
    kw=BASE|dict(R=best['R_MHz'],echoR=best['echoR_MHz'])
    robust=[]
    # Test variation of static offsets; recalibration assumption of P8 selective phases retained.
    for off in (.1,.5,1,2):robust.append(dict(off_MHz=off,**evaluate(kw|dict(off=off))))
    coherent=evaluate(BASE|dict(t1=1e8,t2=1e8,nt1=1e8,nt2=1e8,pinit=0,pswap=0,preset=0))
    scenarios={}
    for name,k in [('baseline',kw),('faster_reset',kw|dict(reset_us=.25)),('lower_transfer_error',kw|dict(pswap=.0001)),('longer_memory',kw|dict(nt2=1000)),('combined',kw|dict(reset_us=.25,pswap=.0001,pinit=.0001,nt2=1000)),('combined_plus_e_coherence',kw|dict(reset_us=.25,pswap=.0001,pinit=.0001,nt2=1000,t2=100))]:scenarios[name]=evaluate(k)
    refined=evaluate(kw|dict(steps=32,pulsesteps=64))
    assert abs(refined['F']-best['F'])<.001
    out=dict(torch=T.__version__,base_parameters=BASE,baseline=base,coherent_only=coherent,best=best,refined=refined,robust=robust,scenarios=scenarios,sweep=rows)
    p=Path(__file__).parent;(p/'hbn_p9_results.json').write_text(json.dumps(out,indent=2));
    with (p/'hbn_p9_sweep.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps({k:v for k,v in out.items() if k!='sweep'},indent=2))
