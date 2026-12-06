"""C7 v0.10 SPIN36+DRAG negative benchmark. MODEL ONLY, TRL 2."""
import json, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment, minimize
from scipy.stats import binom
D_ZFS=2870.0
GAMMA_E=28.024
GAMMA_N15=-0.004316
A_PAR=3.03
A_PERP=3.65
D_DIP=52.07
S1_BASE=np.array([[[0,1,0],[1,0,1],[0,1,0]],[[0,-1j,0],[1j,0,-1j],[0,1j,0]],np.diag([np.sqrt(2),0.,-np.sqrt(2)])],dtype=complex)/np.sqrt(2)
I2_BASE=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1.,-1.])],dtype=complex)/2
E3=np.eye(3,dtype=complex)
E2=np.eye(2,dtype=complex)
def kron4(a,b,c,d):
    return np.kron(np.kron(np.kron(a,b),c),d)
def lin_op(vec,ops):
    return np.einsum('i,ijk->jk',vec,ops)
S1=np.array([kron4(s,E3,E2,E2) for s in S1_BASE])
S2=np.array([kron4(E3,s,E2,E2) for s in S1_BASE])
N1=np.array([kron4(E3,E3,s,E2) for s in I2_BASE])
N2=np.array([kron4(E3,E3,E2,s) for s in I2_BASE])
def build_spin36(B_mT,n1_axis,n2_axis,u_sep,d_nm):
    n1=n1_axis/np.linalg.norm(n1_axis)
    n2=n2_axis/np.linalg.norm(n2_axis)
    u=u_sep/np.linalg.norm(u_sep)
    H1=D_ZFS*(lin_op(n1,S1_BASE)@lin_op(n1,S1_BASE))+GAMMA_E*lin_op(B_mT,S1_BASE)
    H2=D_ZFS*(lin_op(n2,S1_BASE)@lin_op(n2,S1_BASE))+GAMMA_E*lin_op(B_mT,S1_BASE)
    H_tot=kron4(H1,E3,E2,E2)+kron4(E3,H2,E2,E2)-GAMMA_N15*lin_op(B_mT,N1+N2)
    A1=A_PERP*np.eye(3)+(A_PAR-A_PERP)*np.outer(n1,n1)
    A2=A_PERP*np.eye(3)+(A_PAR-A_PERP)*np.outer(n2,n2)
    for a in range(3):
        for b in range(3):
            H_tot+=A1[a,b]*(S1[a]@N1[b])+A2[a,b]*(S2[a]@N2[b])
    T_dip=(D_DIP/d_nm**3)*(np.eye(3)-3*np.outer(u,u))
    for a in range(3):
        for b in range(3):
            H_tot+=T_dip[a,b]*(S1[a]@S2[b])
    _,v1=np.linalg.eigh(H1)
    _,v2=np.linalg.eigh(H2)
    _,vn1=np.linalg.eigh(lin_op(n1,I2_BASE)); vn1=vn1[:,::-1]
    _,vn2=np.linalg.eigh(lin_op(n2,I2_BASE)); vn2=vn2[:,::-1]
    P_ref=kron4(v1,v2,vn1,vn2)
    evals,evecs=np.linalg.eigh(H_tot)
    _,cols=linear_sum_assignment(-np.abs(P_ref.conj().T@evecs)**2)
    evecs=evecs[:,cols]
    evecs*=np.exp(-1j*np.angle(np.sum(P_ref.conj()*evecs,axis=0)))[None,:]
    evals=evals[cols]
    return evals,evecs,float(np.min(np.abs(np.sum(P_ref.conj()*evecs,axis=0))**2))
def simulate_drag_mw_gate_36(evals,evecs,peak_rabi_MHz=5.0,use_drag=True,steps=256,calibration=None):
    labels=np.array([(a,b,c,d) for a in range(3) for b in range(3) for c in range(2) for d in range(2)])
    logical16=np.where((labels[:,0]<2)&(labels[:,1]<2))[0]
    w_pol=np.array([1.,-1.,0.])/np.sqrt(2)
    drive=evecs.conj().T@lin_op(w_pol,GAMMA_E*(S1+S2)-GAMMA_N15*(N1+N2))@evecs
    trans_pairs=[(a*12+c*2+d,a*12+4+c*2+d) for a in range(2) for c in range(2) for d in range(2)]
    f_carrier=float(np.mean([evals[j]-evals[i] for i,j in trans_pairs]))
    coef_mw=float(np.mean([np.abs(drive[i,j]) for i,j in trans_pairs]))
    if calibration is not None:
        f_carrier,coef_mw=calibration
    delta_leak_MHz=float(evals[8]-evals[4])
    tau=(np.arange(steps)+0.5-steps/2)/(steps/6)
    env_I=np.exp(-0.5*tau**2)
    t_gate=1/(2*peak_rabi_MHz*np.mean(env_I))
    dt=t_gate/steps
    d_env_dt=(-tau/(t_gate/6))*env_I
    alpha_drag=-0.5/(2*np.pi*delta_leak_MHz) if use_drag else 0.
    num_exc=(labels[:,0]>0).astype(int)+(labels[:,1]>0).astype(int)
    H_rot=np.diag(evals-f_carrier*num_exc)
    M_plus=drive*((num_exc[:,None]-num_exc[None,:])==1)
    U=np.eye(36,dtype=complex)
    b1_peak=peak_rabi_MHz/coef_mw
    for k in range(steps):
        amp_complex=b1_peak*(env_I[k]+1j*alpha_drag*d_env_dt[k])
        H_t=H_rot+0.5*(amp_complex*M_plus+np.conj(amp_complex)*M_plus.conj().T)
        U=expm(-2j*np.pi*H_t*dt)@U
    U_sub=U[np.ix_(logical16,logical16)]
    survival_16=float(np.trace(U_sub.conj().T@U_sub).real/16)
    X_tgt16=np.zeros((16,16),dtype=complex)
    for idx in range(16):
        X_tgt16[idx^4,idx]=1.
    z_signs=1.-2.*labels[logical16]
    def zrot16(angles):
        return np.diag(np.exp(-0.5j*(z_signs@angles)))
    def loss_fn(angles):
        U_corr=zrot16(angles[:4])@X_tgt16@zrot16(angles[4:])
        fe=np.abs(np.trace(U_corr.conj().T@U_sub))**2/256.
        return -float((16.*fe+survival_16)/17.)
    res=minimize(loss_fn,np.zeros(8),method='BFGS')
    return dict(use_drag=use_drag,peak_rabi_MHz=peak_rabi_MHz,duration_us=float(t_gate),carrier_MHz=f_carrier,coef_mw=coef_mw,Favg_logical16_Zcorr=float(-res.fun),logical_survival=survival_16,leakage_prob=float(1-survival_16))
def run_full_benchmark():
    n1=np.array([1.,1.,1.])/np.sqrt(3)
    n2=np.array([1.,-1.,-1.])/np.sqrt(3)
    u_sep=np.array([1.,0.,0.])
    B0=2.5*n1
    evals,evecs,ov_min=build_spin36(B0,n1,n2,u_sep,7.5)
    gate_no_drag=simulate_drag_mw_gate_36(evals,evecs,use_drag=False)
    gate_with_drag=simulate_drag_mw_gate_36(evals,evecs,use_drag=True)
    robustness=[]
    for dB_uT in [0.,5.,20.,50.]:
        ev_p,evec_p,_=build_spin36(B0+dB_uT*1e-3*n1,n1,n2,u_sep,7.5)
        res_p=simulate_drag_mw_gate_36(ev_p,evec_p,use_drag=True,calibration=(gate_with_drag["carrier_MHz"],gate_with_drag["coef_mw"]))
        robustness.append(dict(delta_B_uT=dB_uT,Favg_logical16=res_p["Favg_logical16_Zcorr"],leakage=res_p["leakage_prob"]))
    p_net=0.04*0.8132*0.75*0.50
    redundancy=[]
    for n_sites in (250,256,625):
        redundancy.append(dict(candidate_sites=n_sites,assumed_p_net=round(p_net,5),expected_usable_registers=round(n_sites*p_net,2),P_at_least_1=float(binom.sf(0,n_sites,p_net)),P_at_least_4=float(binom.sf(3,n_sites,p_net))))
    output=dict(status="MODEL ONLY; C7 v0.10 SPIN36+DRAG; TRL 2; zero fabricated devices",single_point_label_min_overlap=ov_min,gate_MW_e2_5MHz_no_DRAG=gate_no_drag,gate_MW_e2_5MHz_with_DRAG=gate_with_drag,robustness_field_drift=robustness,alpha01_redundancy_yield=redundancy)
    Path(__file__).with_name("c7_v10_spin36_drag_results.json").write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(output,indent=2))
if __name__=="__main__":
    run_full_benchmark()
