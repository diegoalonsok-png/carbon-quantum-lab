"""R65 audit refinement. MODEL ONLY; MHz and microseconds; not compiled RF."""
import json, math, csv
from decimal import Decimal, localcontext
import torch as t
import numpy as np
import genesis_r62_torch as r

def evaluate(T,det,scale=1.,D=None,steps=800,phase=0.):
    rho,U=r.propagate(T,det,scale,Te=3000.,Tn=100000.,steps=steps)
    if D is None: D=r.correction(U)
    D=t.diag(t.exp(1j*t.tensor([0.,phase,phase,2*phase],dtype=r.C)))@D
    m,ch=r.metrics(rho,U,D)
    J=ch.permute(0,2,1,3).reshape(16,16)/4
    assert (t.einsum('iaja->ij',J.reshape(4,4,4,4))-t.eye(4,dtype=r.C)/4).abs().max()<1e-8
    return dict(T_us=T,det_kHz=det*1000,scale=scale,phase_rad=phase,**m),U

def main():
    spec=[]
    for i in r.G.tolist():
        for j in r.Q.tolist():
            f=float(r.E[j]-r.E[i]); spec.append(dict(i=i,j=j,f_MHz=f,delta_kHz=(f-r.freq)*1000,relative_matrix_element=float(r.M[i,j].abs()),target=(i,j)==(r.a,r.b)))
    near=min((x for x in spec if not x['target']),key=lambda x:abs(x['delta_kHz']))
    rows=[]
    for T in [20.,25.,30.,35.,40.,50.,60.,75.,100.]:
        for det in np.linspace(-.025,.025,11):
            m,_=evaluate(T,float(det));rows.append(m)
    center=max(rows,key=lambda x:x['F_avg'])
    for T in np.arange(max(20,center['T_us']-4),min(100,center['T_us']+4)+.1,2):
        for dk in np.arange(center['det_kHz']-4,center['det_kHz']+4.1,1):
            if abs(dk)<=25: rows.append(evaluate(float(T),float(dk/1000))[0])
    best=max(rows,key=lambda x:x['F_avg']); T=best['T_us'];det=best['det_kHz']/1000
    _,U=r.propagate(T,det,steps=800);D=r.correction(U)
    best,_=evaluate(T,det,D=D);fine,_=evaluate(T,det,D=D,steps=1600)
    stress=[dict(offset_kHz=off,**evaluate(T,det+off/1000,amp,D)[0]) for off in [-5,-1,-.1,0,.1,1,5] for amp in [.999,1,1.001]]
    phase=[evaluate(T,det,D=D,phase=e)[0] for e in [0,.005,.01,.05,.1]]
    read=[]
    for ms in [.25,.5,1.,2.,3.]:
        for floor in [0.,.5,1.]:
            q0=1e-6; q_reset=floor*q0; lam=-math.log1p(-(q0-q_reset)/(1-q_reset))/.5
            q=1-(1-q_reset)*math.exp(-lam*ms);options=[]
            for n in range(1,102,2):
                R,p=r.readout(ms,q,n);f=float(R[0,0]);options.append(dict(n=n,read_F=f,all50=f**50,partial_ms=2*n*(ms+.1)+T/1000))
            feasible=[x for x in options if x['all50']>=.999]
            read.append(dict(ms=ms,reset_fraction=floor,q=q,p=p,best=max(options,key=lambda x:x['read_F']),fastest_global=min(feasible,key=lambda x:x['partial_ms']) if feasible else None))
    local=[dict(extra_global_depol=g,Favg=(1-g)*best['F_avg']+g/4,prepare_both_correct_if_independent=(1-g)**2) for g in [0,1e-4,1e-3,.01]]
    with localcontext() as ctx:
        ctx.prec=80;p=Decimal('0.9938');fail=sum(Decimal(math.comb(33,k))*(1-p)**k*p**(33-k) for k in range(17,34))
    with open('r65_pulse.csv','w') as f:
        w=csv.writer(f);w.writerow(['time_us','Rabi_frequency_MHz','drive_frequency_MHz']);x=(np.arange(1600)+.5)/1600;env=np.exp(-.5*((x-.5)/.15)**2);env/=T*env.mean();w.writerows(zip(x*T,env,np.repeat(r.freq+det,len(x))))
    assert abs(best['F_avg']-fine['F_avg'])<1e-5 and len(spec)==32
    print(json.dumps(dict(status='MODEL ONLY',transition_count=32,selected_branch_count=16,resonance_MHz=r.freq,nearest_all=near,spectrum=spec,grid=rows,best=best,fine=fine,stress=stress,phase=phase,read=read,extra_control_sensitivity=local,majority33_failure=str(fail),drive_MHz=r.freq+det),indent=2))
if __name__=='__main__':main()
