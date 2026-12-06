#!/usr/bin/env python3
"""C7-RT SPIN12 v0.1. MODEL ONLY, TRL 2.
NV electron S=1 + 15N I=1/2 + 13C I=1/2. MHz, mT, us.
The 13C hyperfine tensor is site-dependent and MUST be supplied for a real site.
None means an uncoupled placeholder, not a physical claim about a nearby 13C.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm

D_MHZ=2870.0
GAMMA_E=28.024
GAMMA_15N=-0.004316
GAMMA_13C=0.010705
A15N=np.diag([3.65,3.65,3.03])

S=np.array([[[0,1,0],[1,0,1],[0,1,0]],
            [[0,-1j,0],[1j,0,-1j],[0,1j,0]],
            np.diag([1,0,-1])*np.sqrt(2)],dtype=complex)/np.sqrt(2)
I2=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])],dtype=complex)/2
DIMS=(3,2,2)
def embed(op,slot):
    out=np.array([[1.+0j]])
    for k,d in enumerate(DIMS): out=np.kron(out,op if k==slot else np.eye(d))
    return out
SOPS=np.array([embed(x,0) for x in S])
N15=np.array([embed(x,1) for x in I2])
N13=np.array([embed(x,2) for x in I2])

def hamiltonian(B_mT=(0,0,2),A15_MHz=A15N,A13_MHz=None,D=D_MHZ,E=0.0):
    B=np.asarray(B_mT,float); A15=np.asarray(A15_MHz,float)
    A13=np.zeros((3,3)) if A13_MHz is None else np.asarray(A13_MHz,float)
    if B.shape!=(3,) or A15.shape!=(3,3) or A13.shape!=(3,3): raise ValueError("B=(3,), A15/A13=(3,3) required")
    H=D*(SOPS[2]@SOPS[2])+E*(SOPS[0]@SOPS[0]-SOPS[1]@SOPS[1])
    for k in range(3):
        H+=GAMMA_E*B[k]*SOPS[k]-GAMMA_15N*B[k]*N15[k]-GAMMA_13C*B[k]*N13[k]
        for q in range(3): H+=A15[k,q]*(SOPS[k]@N15[q])+A13[k,q]*(SOPS[k]@N13[q])
    return H

def spectrum(H):
    if H.shape!=(12,12): raise ValueError("12x12 Hamiltonian required")
    return eigh(H,check_finite=True)

def transitions(H,operator,threshold=1e-10):
    e,v=spectrum(H); M=v.conj().T@operator@v; out=[]
    for i in range(12):
        for j in range(i+1,12):
            strength=float(abs(M[j,i])**2)
            if strength>threshold: out.append({"i":i,"j":j,"frequency_MHz":float(e[j]-e[i]),"strength":strength})
    return sorted(out,key=lambda x:x["frequency_MHz"])

def finite_gaussian_rwa(Hrot,control,duration_us,peak_MHz,steps=400):
    """Finite Gaussian-envelope coherent propagator in a declared rotating frame.
    RWA model only; not calibrated to a laboratory B1 or a hardware pulse.
    """
    if duration_us<=0 or steps<2: raise ValueError("duration_us>0 and steps>=2 required")
    Hrot=np.asarray(Hrot,complex); control=np.asarray(control,complex)
    if Hrot.shape!=(12,12) or control.shape!=(12,12): raise ValueError("12x12 matrices required")
    dt=duration_us/steps; t=(np.arange(steps)+.5)/steps
    env=np.exp(-.5*((t-.5)/.18)**2); env/=env.max(); U=np.eye(12,dtype=complex)
    for amp in peak_MHz*env: U=expm(-2j*np.pi*(Hrot+amp*control)*dt)@U
    return U

def run():
    H=hamiltonian()
    e,v=spectrum(H)
    return {"status":"MODEL ONLY; C7-RT SPIN12 v0.1; TRL 2; zero C7 devices fabricated/measured",
      "temperature_K":300,"dimension":12,"basis":"NV electron S=1; 15N I=1/2; 13C I=1/2",
      "literature_anchored_or_standard_inputs":{"D_MHz":D_MHZ,"gamma_e_MHz_per_mT":GAMMA_E,
      "gamma_15N_MHz_per_mT":GAMMA_15N,"gamma_13C_MHz_per_mT":GAMMA_13C,"A15N_tensor_MHz":A15N.tolist()},
      "assumptions":{"B_mT":[0,0,2],"strain_E_MHz":0,"A13C_tensor_MHz":None,
      "A13C_status":"unparameterized: specific lattice site not selected","T1_T2_noise":"not yet included"},
      "spectrum_MHz":e.tolist(),"hermiticity_error":float(np.linalg.norm(H-H.conj().T)),
      "eigensystem_residual":float(np.linalg.norm(H@v-v@np.diag(e))),
      "MW_Sx_transitions":transitions(H,SOPS[0]),"RF_15N_Ix_transitions":transitions(H,N15[0]),
      "RF_13C_Ix_transitions":transitions(H,N13[0]),
      "interpretation":"Transition strengths are matrix elements, not ODMR contrast, readout fidelity, or gate fidelity."}

if __name__=="__main__":
    result=run()
    Path(__file__).with_name("c7_rt_spin12_results.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if "transitions" not in k},indent=2))
