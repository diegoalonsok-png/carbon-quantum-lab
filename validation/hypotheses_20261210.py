"""Bounds for the working hypotheses of the programme (10 December 2026).
Point-dipole model, g=2, D0=52.04 MHz nm^3. Calculated; no device has been built."""
import json, pathlib, numpy as np
D0=52.04e3  # kHz nm^3
rng=np.random.default_rng(20261210); R={}
# 1 moire hBN: defects assumed one period apart, field normal to the plane
r=0.2504/(2*np.sin(np.deg2rad(3)/2)); J=D0/r**3; t=1e3/(2*J); e=np.exp(-t/38)
R['moire']={'period_nm':r,'J_kHz':J,'tCZ_us':t,'F_avg_dephasing_T2_38us':(4*((1+e)/2)**2+1)/5}
# 2 ring: spin-1 {0,-1} subspace, field normal to the ring, |hop|=J/2
n=8; rad=15/(2*np.sin(np.pi/n)); a=np.arange(n)*2*np.pi/n; p=rad*np.c_[np.cos(a),np.sin(a)]
d=np.linalg.norm(p[:,None]-p[None],axis=2); np.fill_diagonal(d,np.inf); H=D0/d**3/2
near=H*(d<16); ts=np.linspace(0,400,1601)*1e-3  # ms
def transfer(H,ts):
    w,V=np.linalg.eigh(H); return abs((V[4]*V[0])@np.exp(-2j*np.pi*np.outer(w,ts)))**2
def best(H):
    P=transfer(H,ts); i=P.argmax(); return [float(P[i]),float(ts[i]*1e3)]
R['ring']={'radius_nm':rad,'J_kHz':D0/15**3,'hop_kHz':D0/15**3/2,'nearest':best(near),'all':best(H)}
t0=np.array([R['ring']['all'][1]*1e-3])
for s in (1,3,10,100):
    R['ring'][f'mean_transfer_disorder_{s}kHz']=float(np.mean([transfer(H+np.diag(rng.normal(0,s,n)),t0)[0] for _ in range(2000)]))
# 3 magic angle, r=20 nm, isotropic error of the relative position
th=np.arccos(1/np.sqrt(3)); m=20*np.array([np.sin(th),0,np.cos(th)]); R['magic']={'angle_deg':float(np.rad2deg(th)),'J0_kHz':D0/8000,'tol_deg_1kHz':float(np.rad2deg(1/(3*np.sin(2*th)*D0/8000)))}
for s in (.5,1,2,3):
    q=m+rng.normal(0,s,(400000,3)); l=np.linalg.norm(q,axis=1); J=D0*(1-3*(q[:,2]/l)**2)/l**3
    R['magic'][f'P_abs_J_below_1kHz_sigma_{s}nm']=float(np.mean(abs(J)<1))
# 4 charge on a 1 fF electrode, kTC noise at 300 K
k=1.380649e-23; C=1e-15; q=1.602176634e-19; nk=np.sqrt(k*300*C)/q
R['capacitor']={'signal_uV_per_electron':q/C*1e6,'kTC_noise_electrons':nk,'repetitions_SNR5_one_electron':(5*nk)**2}
# 5 arrays
R['array']={'independent_gain_25':5.0,'ring12_diameter_um':float(1/np.sin(np.pi/12)),'ring12_highest_harmonic':6}
# 6 two pairs at 20 nm
J=D0/8000; R['compute']={'J_kHz':[J,2*J],'tCZ_us':[1e3/(4*J),1e3/(2*J)]}
# 7 four tetrahedral axes, least squares
N=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3); R['vector']={'sigma_component_over_sigma_axis':float(np.sqrt(np.linalg.inv(N.T@N)[0,0]))}
def rd(x): return {k:rd(v) for k,v in x.items()} if isinstance(x,dict) else [rd(v) for v in x] if isinstance(x,list) else float(f'{x:.6g}')
R=rd(R)
out=pathlib.Path(__file__).parent/'results/hypotheses-20261210.json'; out.write_text(json.dumps(R,indent=1)+'\n'); print(out.read_text())
