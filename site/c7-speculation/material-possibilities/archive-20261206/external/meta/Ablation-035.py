"""Ablation for Alpha 03.5 lindblad.py. MODEL ONLY, TRL2.
Runs the same secular Strang channel as lindblad.py with rates overridden
to isolate contributions: T1, electron pure dephasing, nuclear pure dephasing.
INF = 1e12 us disables a channel. Do not use as device calibration.
Usage: python ablation_035.py (reads coherent_input_repro.json)
"""
import json, numpy as np
from pathlib import Path
import lindblad_repro as L
from track_fixed import setup_phase_fixed, models
from scipy.linalg import expm

def run_with_rates(row, rates, block=32):
    name=row['material']; sign=row['sign']; D,E,g1,g2,a1,a2=models[name]
    e,M,v=setup_phase_fixed((D,E,g1,g2,[sign*x for x in a1],a2)); e=e-e.mean()
    T=row['T_us']; B=row['B1_mT']; f=row['carrier_MHz']; dt=row['dt_us']; N=int(np.ceil(T/dt)); h=T/N
    q,decay=L.bath(e,v,*rates)
    rho=np.zeros((8,8,12,12),complex); a,b=np.indices((8,8)); rho[a,b,a+4,b+4]=1
    rho=rho.reshape(64,12,12); cache={}; idx=np.arange(12)
    for start in range(0,N,block):
        n=min(block,N-start); t=(np.arange(start,start+n)+.5)*h
        drv=B*np.sin(np.pi*t/T)**2*np.cos(2*np.pi*f*t)
        w,u=np.linalg.eigh(np.diag(e)[None]+drv[:,None,None]*M[None]); ps=(u*np.exp(-2j*np.pi*h*w)[:,None,:])@u.conj().transpose(0,2,1)
        U=np.eye(12,dtype=complex)
        for p in ps: U=p@U
        if n not in cache: cache[n]=(expm(q*n*h/2),np.exp(-decay*n*h/2))
        pop,coh=cache[n]
        def diss(r):
            d=r[:,idx,idx]@pop.T; r*=coh; r[:,idx,idx]=d; return r
        rho=diss(rho); rho=U@rho@U.conj().T; rho=diss(rho)
    rho=rho.reshape(8,8,12,12)
    target=(np.exp(-2j*np.pi*e[4:]*T)*np.exp(.5j*(L.Z@row['retuned']['phase_rad'])))[:,None]*L.V
    r=rho[:,:,4:,4:]; fe=np.einsum('ai,ijab,bj->',target.conj(),r,target).real/64
    surv=np.trace(r[np.arange(8),np.arange(8)],axis1=1,axis2=2).real.mean()
    return (8*fe+surv)/9, fe, surv

if __name__=='__main__':
    rows=json.loads(Path("/mnt/data/coherent_input_repro.json").read_text())["rows"]
    INF=1e12
    for name in ["PL6","NV"]:
        row=[r for r in rows if r["material"]==name and r["sign"]==1][0]
        base=(5500.,390.,1000.,1000.) if name=='NV' else (146.,4.62,13.,1000.)
        print(f"{name} sign+ T={row['T_us']:.2f} us base {base}")
        for label, rates in [("full",base),("no T1",(INF,base[1],base[2],base[3])),("no electron dephasing",(base[0],INF,base[2],base[3])),("no nuclear dephasing",(base[0],base[1],INF,INF)),("only T1",(base[0],INF,INF,INF)),("only electron dephasing",(INF,base[1],INF,INF)),("only nuclear n1 dephasing",(INF,INF,base[2],INF))]:
            F,Fe,surv=run_with_rates(row, rates)
            print(f"  {label:30s} Favg {F:.6f} Fe {Fe:.6f} surv {surv:.6f}")