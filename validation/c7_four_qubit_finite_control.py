"""MODEL ONLY: projected four-qubit ZZ Hamiltonian with finite rectangular X pulses.
Frequencies MHz, times us. Coherent errors only; no T1/T2, spin-1 leakage, charge
kinetics, calibrated microwave selectivity or fabrication yield. Synthetic J values.
"""
import itertools, json
import numpy as np
import scipy
from scipy.linalg import eigh
EDGES = list(itertools.combinations(range(4), 2))
SIGNS = np.array([[1,1,1,1], [1,1,-1,-1], [-1,-1,1,-1], [-1,-1,-1,1]])
BITS = np.array(list(itertools.product([0,1], repeat=4)))
Z = (1-2*BITS).T
X = []
for q in range(4):
    a = np.zeros((16,16))
    for k in range(16):
        a[k ^ (1 << (3-q)), k] = 1
    X.append(a)
X = np.array(X)
I = np.eye(16, dtype=complex)

def evolution(h, duration):
    e,v = eigh(h)
    return (v*np.exp(-1j*e*duration))@v.conj().T

def simulate(j, offset, pulse_us, amplitude_error=0., echo=True):
    j,offset = np.asarray(j),np.asarray(offset)
    assert j.shape==(6,) and offset.shape==(4,) and abs(j[0])>0
    assert pulse_us>=0 and amplitude_error>-1
    t = 1/(2*abs(j[0]))
    h = np.pi*(sum(j[k]*Z[a]*Z[b]/2 for k,(a,b) in enumerate(EDGES))+offset@Z)
    H = np.diag(h)
    target = np.exp(-1j*np.pi*j[0]*Z[0]*Z[1]*t/2)
    if not echo:
        U = np.diag(np.exp(-1j*h*t)); total=t
    else:
        free=np.diag(np.exp(-1j*h*t/4)); U=I.copy()
        for n in range(4):
            U=free@U
            flip=np.where(SIGNS[n]!=SIGNS[(n+1)%4])[0]
            drive=np.sum(X[flip],axis=0)*np.pi*(1+amplitude_error)/2
            U=evolution(H*pulse_us+drive,1.)@U
        total=t+4*pulse_us
    err=float(np.max(np.abs(U.conj().T@U-I)))
    f=float((abs(np.vdot(target,np.diag(U)))**2+16)/(16*17))
    assert err<1e-10 and 0<=f<=1+1e-10
    return dict(F_avg=min(f,1.),unitarity_error=err,total_us=total)

def main():
    j=np.array([.055,.003,-.004,.002,.001,-.055])
    offset=np.array([.020,-.010,.015,-.020])
    assert np.all((SIGNS.T@SIGNS)[np.triu_indices(4,1)]==[4,0,0,0,0,0])
    assert np.all(SIGNS.sum(axis=0)==0)
    assert abs(simulate(j,offset,0)['F_avg']-1)<1e-12
    clean=np.array([.055,0,0,0,0,0])
    assert abs(simulate(clean,np.zeros(4),0,echo=False)['F_avg']-1)<1e-12
    assert abs(simulate(j,offset,1e-8)['F_avg']-1)<1e-10
    rows=[]
    for scale in [0.,1.,2.]:
        det=offset*scale
        rows.append(dict(offset_scale=scale,echo=False,pulse_us=0.,amplitude_error=0.,**simulate(j,det,0,echo=False)))
        for p in [.025,.05,.1,.2]:
            for err in [0.,.01,.03]:
                rows.append(dict(offset_scale=scale,echo=True,pulse_us=p,amplitude_error=err,**simulate(j,det,p,err)))
    print(json.dumps(dict(status='MODEL ONLY; synthetic couplings and offsets; coherent projected ZZ dynamics; not measured performance',numpy=np.__version__,scipy=scipy.__version__,edges=EDGES,J_kHz=(j*1000).tolist(),base_detuning_kHz=(offset*1000).tolist(),checks=['sign cancellation','ideal echo','isolated target','zero-duration limit','unitarity and fidelity bounds'],scenarios=rows),indent=2))

if __name__=='__main__': main()
