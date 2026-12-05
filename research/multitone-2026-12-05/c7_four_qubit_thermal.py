"""MODEL ONLY: projected four-qubit local thermal Markovian reference.
Reuses the archived downward-only Lindblad model, without modifying it.
MHz, microseconds, kelvin. Constant bare-basis rates; not a driven-bath model.
"""
import json
import numpy as np
import scipy
from scipy.constants import h, k
from scipy.sparse.linalg import expm_multiply
import c7_four_qubit_lindblad as ref

D, N = ref.D, ref.N
DA_UP = sum(ref.diss(a.conj().T) for a in ref.A)

def thermal_rates(T1, temperature, gap_MHz):
    """T1 = inverse sum of up/down rates for each projected transition."""
    if T1 <= 0 or temperature < 0 or gap_MHz <= 0:
        raise ValueError('T1 and gap must be positive; temperature nonnegative')
    ratio = 0. if temperature == 0 else np.exp(-h*gap_MHz*1e6/(k*temperature))
    down = 1/(T1*(1+ratio))
    return down, ratio*down

def generator(T1, T2, temperature, gap_MHz):
    gphi = 1/T2-1/(2*T1)
    if T2 <= 0 or gphi < 0:
        raise ValueError('Require 0 < T2 <= 2*T1')
    down, up = thermal_rates(T1, temperature, gap_MHz)
    return gphi/2*ref.DZ+down*ref.DA+up*DA_UP

def simulate(T2=650., T1=5000., temperature=300., gap_MHz=2870., pulse=.05, err=0., echo=True, j=ref.J, offset=ref.OFFSET, check_choi=True):
    j,offset=np.asarray(j),np.asarray(offset)
    if pulse<0 or not np.abs(j[0])>0: raise ValueError('Invalid duration or target coupling')
    t=1/(2*abs(j[0]))
    H=ref.diags(np.pi*(sum(j[k]*ref.Z[a]*ref.Z[b]/2 for k,(a,b) in enumerate(ref.EDGES))+offset@ref.Z),format='csc')
    L=ref.liouville(H)+generator(T1,T2,temperature,gap_MHz)
    target=np.exp(-1j*np.pi*j[0]*ref.Z[0]*ref.Z[1]*t/2)
    ideal=np.kron(target.conj(),target)
    C=np.eye(N,dtype=complex)
    if echo:
        for n in range(4):
            C=expm_multiply(L*t/4,C)
            flips=np.where(ref.SIGNS[n]!=ref.SIGNS[(n+1)%4])[0]
            drive=sum(ref.X[q] for q in flips)*np.pi*(1+err)/2
            C=expm_multiply(L*pulse+ref.liouville(drive),C)
    else:
        C=expm_multiply(L*t,C)
    tr=ref.ID.reshape(-1,order='F')
    trace_error=float(np.max(np.abs(tr@C-tr)))
    f=float((np.vdot(ideal,C.diagonal()).real+D)/(D*(D+1)))
    assert trace_error<1e-9 and -1e-9<=f<=1+1e-9
    out=dict(F_avg=f,trace_error=trace_error,total_us=t+(4*pulse if echo else 0))
    if check_choi:
        choi=C.reshape(D,D,D,D,order='F').transpose(0,2,1,3).reshape(N,N,order='F')
        herm=float(np.max(np.abs(choi-choi.conj().T)))
        assert herm<1e-9
        ev=float(np.linalg.eigvalsh(choi).min()); assert ev>=-1e-9
        out.update(choi_min_eigenvalue=ev,choi_hermiticity_error=herm)
    return out

def main():
    T1=5000.; T=300.; gap=2870.
    down,up=thermal_rates(T1,T,gap); p=up/(down+up)
    assert abs(down+up-1/T1)<1e-15
    assert abs(up/down-np.exp(-h*gap*1e6/(k*T)))<1e-14
    rho_eq=np.diag(np.prod(np.where(ref.BITS,p,1-p),axis=1)).reshape(-1,order='F')
    L=generator(T1,650.,T,gap)
    assert np.max(np.abs(L@rho_eq))<1e-14
    # Population relaxation benchmark: initially all spins excited, evolve T1.
    rho0=np.zeros(N); rho0[-1]=1
    evolved=expm_multiply(L*T1,rho0).reshape(D,D,order='F')
    excited=float(np.real(np.diag(evolved)@ref.BITS[:,0]))
    assert abs(excited-(p+(1-p)*np.exp(-1)))<1e-10
    # Independent archived model as T=0 limit.
    zero=simulate(temperature=0,check_choi=False)
    assert abs(zero['F_avg']-ref.simulate()['F_avg'])<1e-11
    # Noiseless coherent benchmark and analytic pure dephasing.
    assert abs(simulate(T1=1e25,T2=1e25,check_choi=False)['F_avg']-.9998121938409208)<1e-9
    t=1/(2*abs(ref.J[0])); clean=np.array([.055,0,0,0,0,0])
    expected=(D*((1+np.exp(-t/100))/2)**4+1)/(D+1)
    assert abs(simulate(T1=1e25,T2=100,j=clean,offset=np.zeros(4),echo=False,check_choi=False)['F_avg']-expected)<1e-10
    rows=[]
    for T2 in [100.,300.,650.]:
        for pulse,err,echo in [(0.,0.,False),(.05,0.,True),(.05,.01,True),(.05,.03,True),(.2,0.,True)]:
            out=simulate(T2=T2,T1=T1,temperature=T,gap_MHz=gap,pulse=pulse,err=err,echo=echo)
            old=ref.simulate(T2=T2,T1=T1,pulse=pulse,err=err,echo=echo)
            rows.append(dict(T2_Markov_us=T2,T1_us=T1,pulse_us=pulse,amplitude_error=err,echo=echo,**out,F_downward_only=old['F_avg'],delta_F=out['F_avg']-old['F_avg']))
    print(json.dumps(dict(status='MODEL ONLY; local bare-basis thermal Markovian two-level approximation; not measured NV performance',numpy=np.__version__,scipy=scipy.__version__,temperature_K=T,assumed_gap_MHz=gap,gamma_down_per_us=down,gamma_up_per_us=up,equilibrium_excited_population=p,checks=['rate normalization','detailed balance','Gibbs stationary state for local dissipator','analytic T1 relaxation','zero temperature regression','noiseless coherent regression','analytic pure dephasing','trace and Choi all cases'],scenarios=rows),indent=2))

if __name__=='__main__': main()
