"""C7-Ring: nearest-neighbour versus all-pair secular single-excitation model.
Parallel NV axes normal to an ideal planar ring; no noise, pulses or placement errors.
Historical D0 in MHz nm^3; time in microseconds. Not a device prediction.
"""
import json
import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.optimize import minimize_scalar
D0=52.07; N=8; d=15.0
R=d/(2*np.sin(np.pi/N))
angle=2*np.pi*np.arange(N)/N
pos=R*np.c_[np.cos(angle),np.sin(angle)]
rows={}
for full in (False,True):
    H=np.zeros((N,N))
    for i in range(N):
        for j in range(i+1,N):
            if full or j-i in (1,N-1):
                H[i,j]=H[j,i]=-D0/(2*np.linalg.norm(pos[i]-pos[j])**3)
    # Uniform longitudinal diagonal shifts in the single-excitation sector
    # are omitted as a global phase; exchange is the secular spin-1 projection.
    e,v=eigh(H); c=v[4]*v[0]
    def p(t): return float(abs(np.sum(c*np.exp(-2j*np.pi*e*t)))**2)
    ts=np.linspace(0,150,301); k=int(np.argmax([p(t) for t in ts]))
    opt=minimize_scalar(lambda t:-p(t),bounds=(max(0,ts[k]-1),min(150,ts[k]+1)),method='bounded')
    err=max(abs(p(t)-abs(expm(-2j*np.pi*H*t)[4,0])**2) for t in (0,50,100,133.5,150))
    assert err<1e-12
    rows['all_pairs' if full else 'nearest_only']=dict(grid_peak_us=float(ts[k]),grid_peak_population=p(ts[k]),refined_local_peak_us=float(opt.x),refined_local_peak_population=float(-opt.fun),population_at_133_5_us=p(133.5),max_expm_error=float(err))
print(json.dumps(dict(scope='Ideal secular single-excitation model; scan limited to 0–150 us, no physical C7 validation',numpy=np.__version__,scipy=scipy.__version__,radius_nm=float(R),nearest_longitudinal_kHz=D0/d**3*1000,second_neighbour_longitudinal_kHz=float(D0/(2*R*np.sin(2*np.pi/N))**3*1000),opposite_longitudinal_kHz=float(D0/(2*R)**3*1000),cases=rows),indent=2))
