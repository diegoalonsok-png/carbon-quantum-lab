"""GENESIS physical-layout study, MODEL ONLY. Frequencies in MHz, times in us.
Static 12-state Hamiltonian and selective-pulse population test are illustrative,
not a calibrated pulse compilation. Existing models cover effective gates/readout.
Run python genesis_layout_engine.py; requires numpy/scipy.
"""
import json, math, csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from genesis_dual_laser_cycle import optical, sweep
from genesis_r56_integral import bell, joint_read
from genesis_parallel50 import run
D=2870.; B=0.010; ge=28024.; gn=-4.316; gc=10.705 # MHz/T for signed nuclear gamma
AN=np.diag([3.65,3.65,3.03]) # illustrative 15N tensor; sign convention explicitly assumed
AC=np.diag([.12,.12,.20]) # hypothetical selected 13C site; MUST measure tensor
sx=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2)
sy=np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/np.sqrt(2)
sz=np.diag([1,0,-1]); S=[sx,sy,sz]
I=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])]
k=lambda a,b,c:np.kron(np.kron(a,b),c)
e2=np.eye(2); e3=np.eye(3)
H=D*k(sz@sz,e2,e2)+ge*B*k(sz,e2,e2)-gn*B*k(e3,I[2],e2)-gc*B*k(e3,e2,I[2])
for a in range(3):
 for b in range(3):
  H=H+AN[a,b]*k(S[a],I[b],e2)+AC[a,b]*k(S[a],e2,I[b])

def pulse(detuning,rabi):
    # rectangular pulse tuned to target transition; ideal two-level RWA
    u=expm(-1j*np.pi*(detuning*np.diag([1,-1])+rabi*np.array([[0,1],[1,0]]))/(2*rabi))
    return float(abs(u[1,0])**2)

def main():
    assert H.shape==(12,12) and np.allclose(H,H.conj().T)
    levels=np.linalg.eigvalsh(H)
    # four secular 0 -> -1 ESR lines with nuclear projections +/-1/2
    esr=sorted(D-ge*B-AN[2,2]*m-AC[2,2]*n for m in [-.5,.5] for n in [-.5,.5])
    spacing=min(np.diff(esr)); pulse_rows=[]
    for rabi in [.005,.01,.02,.05,.1]:
        pulse_rows.append(dict(rabi_MHz=rabi,pi_us=1/(2*rabi),nearest_off_resonant_flip=pulse(spacing,rabi),worst_case_envelope=rabi*rabi/(rabi*rabi+spacing*spacing)))
    assert abs(pulse(0,.02)-1)<1e-12
    assert all(x['nearest_off_resonant_flip']<=x['worst_case_envelope']+1e-12 for x in pulse_rows)
    p=optical(12,.15,.99,.999)
    fixed=sweep(p,1e-6,1e-7,3000)
    r,a,n=joint_read(p,1e-6,1e-7,.9999)
    f=bell(5e-5,5e-5,1e-4,50e-6,.1)
    hist=run(); assert hist.shape==(50,4)
    packet_bytes=64; subtotal=50e-6+n*0.003
    result=dict(status='MODEL ONLY',temperature_K=300,static_levels_MHz=levels.tolist(),secular_ESR_MHz=esr,min_spacing_MHz=spacing,pulse_scan=pulse_rows,readout=dict(p=p,fixed_reads_per_bit=fixed[0],fixed_joint=fixed[1],adaptive_correct=r,adaptive_accept=a,adaptive_conditional=r/a,adaptive_mean_reads_both=n,assumed_read_ms=3),bell_fidelity=f,adaptive_cycle_partial_s=subtotal,independent_50_readout_correct=r**50,independent_50_Bell_projector=f**50,required_per_node=.999**(1/50),payload_bps=50/subtotal*packet_bytes*8,zero_failure_trials_95pct_for_1e_6=math.ceil(math.log(.05)/math.log1p(-1e-6)))
    assert 0<=r<=a<=1 and 0<=f<=1
    assert result['required_per_node']>.999
    Path('layout_results.json').write_text(json.dumps(result,indent=2)+'\n')
    with open('node_histograms.csv','w',newline='') as out:
        w=csv.writer(out); w.writerow(['node','task_theta_rad','00','01','10','11']); w.writerows([[i+1,theta,*row] for i,(theta,row) in enumerate(zip(np.linspace(.1,np.pi-.1,50),hist))])
    print(json.dumps(result,indent=2)); print('6 layout checks PASS (including Hamiltonian hermiticity)')
if __name__=='__main__': main()
