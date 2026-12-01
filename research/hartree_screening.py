"""CQ-H01: illustrative neutral ABC trilayer, scalar Hartree screening.
U_ext is bare outer-layer onsite asymmetry (eV), not gate voltage.
Model follows electrostatic sheet-charge reasoning, not a fit to published data.
References: doi:10.1103/PhysRevB.81.115432; doi:10.1021/nl303375a.
Assumes symmetric layer potentials, minimal isotropic six-band model and
effective interlayer dielectric constant; neglects exchange, remote hopping,
interface charge, finite gate capacitance, and spin. Cutoff dependent.
"""
import json
import numpy as np
from scipy.optimize import brentq

def calc(U,kmax=3,N=1801,T=298):
    k=np.linspace(0,kmax,N)
    H=np.zeros((N,6,6))
    H[:,range(6),range(6)]=[U/2,U/2,0,0,-U/2,-U/2]
    for i,j,v in [(0,1,.658*k),(2,3,.658*k),(4,5,.658*k),(1,2,.39),(3,4,.39)]:
        H[:,i,j]=H[:,j,i]=v
    E,V=np.linalg.eigh(H)
    occ=1/(1+np.exp(np.clip(E/(8.617333262e-5*T),-700,700)))
    weights=(V[:,:2,:]**2).sum(1)-(V[:,4:,:]**2).sum(1)
    pol=4/(2*np.pi)*np.trapezoid(k*(weights*occ).sum(1),k)
    return float(pol),float((E[:,3].min()-E[:,2].max())*1000)

def solve(Uext,eps=2.5,kmax=3,N=1801):
    # e²/(4 pi eps0)=1.439964 eV nm, adjacent layer spacing 0.335 nm.
    a=4*np.pi*1.439964*.335/eps
    U=brentq(lambda u:u-Uext-a*calc(u,kmax,N)[0],0,Uext,xtol=1e-10) if Uext else 0.
    p,gap=calc(U,kmax,N)
    assert abs(U-Uext-a*p)<1e-8
    return [U,gap,calc(Uext,kmax,N)[1]]

def run():
    rows=[]
    for U in [.05,.1,.2]:
        nominal=solve(U)
        cutoff=solve(U,kmax=5,N=3001)
        sensitivity=[solve(U,eps=e) for e in [1,4]]
        rows.append(dict(Uext_eV=U,nominal=nominal,larger_cutoff=cutoff,epsilon_1=sensitivity[0],epsilon_4=sensitivity[1]))
    return dict(experiment="CQ-H01",temperature_K=298,epsilon_assumed=2.5,columns=["screened_U_eV","screened_gap_meV","unscreened_gap_meV"],rows=rows)
if __name__=="__main__":print(json.dumps(run(),indent=2))
