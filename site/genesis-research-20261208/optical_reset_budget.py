"""Population-sector Lindblad model of optical NV reset. MODEL ONLY.
Rates in inverse microseconds, times in microseconds. Not a calibrated SCC protocol.
"""
import json
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

# Robledo et al. (2011), Table 1, NV J, 300 K; DOI 10.1088/1367-2630/13/2/025013.
# The branching reduction neglects direct optical spin mixing; all other inputs assumed.
LEVELS = ['g0','g+','g-','e0','e+','e-','s','NV0']
TAU = np.array([.01326,.00689,.00689])
ISC = np.array([.14,.55,.55])

def generator(pump,ion,rec):
    Q=np.zeros((8,8))
    def add(i,j,k): Q[i,j]+=k; Q[i,i]-=k
    for i in range(3):
        add(i,i+3,pump)
        add(i+3,i,(1-ISC[i])/TAU[i])
        add(i+3,6,ISC[i]/TAU[i])
        add(i+3,7,ion)
        add(7,i,rec/3)
    # Assumed effective singlet lifetime .30 us; measured aggregate return ratio 1.15.
    for i,b in enumerate([1.15/2.15,.5/2.15,.5/2.15]): add(6,i,b/.30)
    assert np.max(np.abs(Q.sum(1)))<1e-12
    return Q

def evaluate(t,pump,ion,rec,flip):
    Q=generator(pump,ion,rec); D=generator(0,0,0)
    # Two independent, equal nuclear flip hazards in excited, singlet and neutral states.
    # These are illustrative effective hazards, not measured hyperfine-driven rates.
    h=np.array([0,0,0,1,1,1,1,1])*flip
    A=np.kron(Q,np.eye(4)); B=np.kron(D,np.eye(4))
    for e in range(8):
        for n in range(4):
            i=4*e+n
            for bit in (1,2):
                for M in (A,B): M[i,4*e+(n^bit)]+=h[e]; M[i,i]-=h[e]
    T=expm(A*t)@expm(B*2)
    assert np.min(T)>-1e-10 and np.max(np.abs(T.sum(1)-1))<1e-8
    K=expm((Q-np.diag(2*h))*t)@expm((D-np.diag(2*h))*2)
    # Occupation integral in optically vulnerable manifolds, using augmented exponential.
    C=np.zeros((9,9)); C[:8,:8]=Q; C[:8,8]=(h>0) if flip>0 else np.array([0,0,0,1,1,1,1,1]);
    CD=C.copy(); CD[:8,:8]=D
    V=(expm(C*t)@expm(CD*2))[:8,8]
    out=[]
    for e in [0,1,2,7]:
        state=T[4*e].reshape(8,4)
        out.append(dict(initial=LEVELS[e],P_g0=float(state[0].sum()),P_NVminus=float(state[:7].sum()),P_both_nuclear_labels_unchanged=float(state[:,0].sum()),P_no_nuclear_flip=float(K[e].sum()),vulnerable_us=float(V[e])))
    return dict(pump_us_inv=pump,ion_us_inv=ion,recomb_us_inv=rec,pulse_us=t,dark_us=2,assumed_flip_hazard_per_nucleus_us_inv=flip,worst_reset=min(x['P_g0'] for x in out),worst_no_flip=min(x['P_no_nuclear_flip'] for x in out),initial_states=out)

def main():
    cases=[evaluate(t,5,.1,.05,q) for q in [1e-7,1e-6,1e-5] for t in [.1,.5,1,2,5,10,20,50,100]]
    nominal=[evaluate(t,5,.1,.05,1e-6) for t in np.linspace(.1,100,101)]
    best=max(nominal,key=lambda x:x['worst_reset']);
    # Separate reset of already-negative spin vs charge recovery; no fabricated threshold.
    target=1e-6
    thresholds=[]
    for t in [1,5,20,100]:
        r=brentq(lambda h:1-evaluate(t,5,.1,.05,h)['worst_no_flip']-target,0,1e-3,xtol=1e-15)
        thresholds.append(dict(pulse_us=t,maximum_assumed_hazard_for_any_flip_1ppm=float(r)))
    zero=evaluate(1,5,.1,.05,0); assert abs(zero['worst_no_flip']-1)<1e-8
    return dict(status='MODEL ONLY / TRL 2',scope='population-sector Lindblad jump model; no coherent optical or excited-state hyperfine dynamics; no SCC readout or full cycle integration',cases=cases,grid_points=len(nominal),best_sampled_reset=best,thresholds=thresholds,zero_flip_check=zero)
if __name__=='__main__': print(json.dumps(main(),indent=2))
