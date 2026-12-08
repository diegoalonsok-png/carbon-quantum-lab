"""GENESIS R60 | MODEL ONLY. Python 3, NumPy, SciPy.
Effective ancilla-mediated logical gates, Poisson optics, Markov readout,
50-node asynchronous classical aggregation. No measured pulse or optical model.
Run python genesis_r60.py > r60_results.json
"""
import math,json
import numpy as np
from scipy.stats import poisson

def optical(bright,dark,conversion=1,mapping=1):
    k=np.arange(int(max(bright,dark)+16*math.sqrt(max(bright,dark)+1)+40))
    a,b=poisson.pmf(k,bright),poisson.pmf(k,dark)
    return .5+.25*sum(abs(a-b))*(2*conversion-1)*(2*mapping-1)

def read_curve(p,q,cap=101):
    a,b=np.array([1.]),np.array([0.])
    for n in range(1,cap+1):
        A=np.r_[a*p,0]+np.r_[0,a*(1-p)]
        B=np.r_[b*(1-p),0]+np.r_[0,b*p]
        assert abs(A.sum()+B.sum()-1)<1e-10
        if n%2:
            f=(A+B)[:n//2+1].sum(); s=(1+(1-2*q/10)**n)/2
            yield n,float(f*(s*f+(1-s)*(1-f)))
        a,b=(1-q)*A+q*B,q*A+(1-q)*B

def cnot(c,t):
    u=np.zeros((8,8))
    for i in range(8):
        bits=[(i>>2)&1,(i>>1)&1,i&1];bits[t]^=bits[c]
        u[4*bits[0]+2*bits[1]+bits[2],i]=1
    return u
U=[cnot(0,2),cnot(2,1),cnot(0,2)]
bits=np.array([[(i>>k)&1 for k in (2,1,0)] for i in range(8)])
diff=abs(bits[:,None,:]-bits[None,:,:])
anc=np.diag([1.,0.]); target=np.eye(4)[[0,1,3,2]]

def channel(r,t,Te,Tn,g):
    # Instant effective ideal gates followed by local phase damping and global
    # 3-spin depolarization over each assumed interval. Not pulse compilation.
    r=np.kron(r,anc)
    damp=np.exp(-np.sum(diff*np.array([t/Tn,t/Tn,t/Te]),axis=2))
    for u in U:
        r=(1-g)*(u@r@u.T)*damp+g*np.trace(r)*np.eye(8)/8
    return np.trace(r.reshape(4,2,4,2),axis1=1,axis2=3)

def process(t,Te,Tn,g):
    fe=0j
    for i in range(4):
        for j in range(4):
            a=np.zeros((4,4));a[i,j]=1
            r=target.T@channel(a,t,Te,Tn,g)@target
            fe+=r[i,j]/16
    return float(np.real((4*fe+1)/5))

def run():
    direct=optical(.05,.035)
    gate=[]
    for Te in [.001,.003,.01]:
        for t in [1e-6,5e-6,25e-6,100e-6]:
            plus=np.array([1,0,1,0])/math.sqrt(2); bell=np.array([1,0,0,1])/math.sqrt(2)
            r=channel(np.outer(plus,plus),t,Te,.1,1e-4)
            gate.append(dict(Te_ms=Te*1e3,interval_us=t*1e6,gate_total_us=3*t*1e6,bell_F=float(bell@r@bell),avg_CNOT_F=process(t,Te,.1,1e-4)))
    # SCC scaling: assumed count rates, conversion and mapping held constant;
    # q is an assumed per-interrogation flip, independent of duration.
    rows=[]
    for ms in [.1,.25,.5,1,2,3,5]:
        p=optical(12*ms/3,.15*ms/3,.99,.999)
        for q in [1e-6,1e-5,1e-4]:
            curve=list(read_curve(p,q)); best=max(curve,key=lambda x:x[1]); feasible=next((x for x in curve if x[1]>=.9999),None)
            n,f=feasible or best
            # Assume 100 us per bit per interrogation mapping/reset overhead plus
            # 100 us for preparation and gates; not measured, not a full timing budget.
            cycle=.0001+2*n*(ms*.001+.0001)
            rows.append(dict(probe_ms=ms,q=q,p=float(p),reads=n,read_F=f,best_reads=best[0],best_F=best[1],target_met=bool(feasible),cycle_ms=cycle*1000,all50_read=f**50,packets_per_s=50/cycle,wire_mbps=50/cycle*130*8/1e6))
    # CPU receives independent sample histograms, never votes over different outcomes.
    choice=min((r for r in rows if r['q']==1e-6 and r['target_met']),key=lambda r:r['cycle_ms'])
    global_options=[]
    for row in rows:
        if row['q']!=1e-6: continue
        for n,f in read_curve(row['p'],row['q']):
            if f**50>=.999:
                cycle=.0001+2*n*(row['probe_ms']*.001+.0001)
                global_options.append(dict(probe_ms=row['probe_ms'],reads=n,read_F=f,all50_read=f**50,cycle_ms=cycle*1000,packets_per_s=50/cycle,wire_mbps=50/cycle*130*8/1e6));break
    global_choice=min(global_options,key=lambda r:r['cycle_ms'])
    f=choice['read_F']; n=choice['reads']; p=choice['p']; q=choice['q']
    # readout model yields joint correctness f, but exact asymmetric pair error
    # allocation not represented here. Use a separate symmetric four-output proxy.
    M=np.full((4,4),(1-f)/3);np.fill_diagonal(M,f)
    rng=np.random.default_rng(20261208); hist=[]
    for i,theta in enumerate(np.linspace(.1,np.pi-.1,50)):
        v=np.array([math.cos(theta/2),0,math.sin(theta/2),0]);r=channel(np.outer(v,v),25e-6,.003,.1,1e-4)
        probs=np.real(np.diag(r))@M; h=rng.multinomial(1000,probs)
        hist.append(dict(node=i+1,counts=h.tolist(),exact_Z=float(probs@[1,1,-1,-1]),sample_Z=float(h@[1,1,-1,-1]/1000)))
    assert abs(process(0,1,1,0)-1)<1e-12
    assert abs(optical(1,1)-.5)<1e-12
    assert .5<direct<.51
    assert abs(dict(read_curve(.8,0,3))[3]-.896**2)<1e-12
    assert all(0<=x['avg_CNOT_F']<=1+1e-12 for x in gate)
    assert all(sum(x['counts'])==1000 for x in hist)
    assert sum(sum(x['counts']) for x in hist)==50000
    assert np.allclose(M.sum(1),1)
    return dict(status='MODEL_ONLY',direct=dict(window_ns=250,bright_mean=.05,dark_mean=.035,single_NV_F=float(direct),two_independent_resolved_F=float(direct**2),unresolved_ideal_ceiling=.75),gate=gate,readout=rows,fastest_read_target=choice,fastest_global_read_target=global_choice,cpu_histograms=hist,cpu_mean_abs_Z_error=float(np.mean([abs(x['exact_Z']-x['sample_Z']) for x in hist])),checks=8)
if __name__=='__main__': print(json.dumps(run(),indent=2))
