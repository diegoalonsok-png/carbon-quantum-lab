"""GENESIS R57 sensitivity study, MODEL ONLY. Frequencies MHz, times us.
Run alongside genesis_r56_integral.py and genesis_dual_laser_cycle.py.
No measured tensors, pulse compilation, or hardware data. Two-level RWA only.
"""
import json, math
import numpy as np
from genesis_r56_integral import joint_read, bell
from genesis_dual_laser_cycle import optical

def pulse(T, shape, d, scale):
    # unitary piecewise-constant evolution, normalized pi area
    d,scale=np.broadcast_arrays(d,scale)
    a=np.ones(d.shape,complex); b=np.zeros(d.shape,complex)
    steps=800; dt=T/steps; x=(np.arange(steps)+.5)/steps
    env=np.ones(steps) if shape=='rect' else np.exp(-.5*((x-.5)/.15)**2)
    env*=.5/(T*env.mean())
    for amp in env:
        r=amp*scale; w=np.hypot(d,r); c=np.cos(np.pi*w*dt); s=np.sin(np.pi*w*dt)/w
        a,b=(c-1j*d*s)*a-1j*r*s*b,-1j*r*s*a+(c+1j*d*s)*b
    assert np.max(abs(abs(a)**2+abs(b)**2-1))<1e-10
    return abs(b)**2

def scan():
    rows=[]
    for drift in [.0001,.001,.005]:
        d,s=np.meshgrid(np.linspace(-drift,drift,21),[.99,1,1.01]);
        for shape in ['rect','gauss']:
            for T in [10,25,50,100,250,500]:
                target=float(1-pulse(T,shape,d,s).min()); leak=float(pulse(T,shape,.2+d,s).max())
                rows.append(dict(drift_kHz=drift*1000,shape=shape,pi_us=T,target_error=target,spectator_leak=leak,worst=max(target,leak)))
    return rows

def main():
    assert abs(float(pulse(25,'rect',np.array(0.),np.array(1.)))-1)<1e-10
    assert abs(float(pulse(25,'gauss',np.array(0.),np.array(1.)))-1)<1e-10
    rows=scan(); best=[min((r for r in rows if r['drift_kHz']==d),key=lambda r:r['worst']) for d in [.1,1,5]]
    p=optical(12,.15,.99,.999); read=[]
    for q in [1e-6,1e-5,1e-4]:
        for th in [.99,.999,.9999,.99998]:
            r,a,n=joint_read(p,q,q/10,th,15)
            assert 0<=r<=a<=1
            read.append(dict(q=q,threshold=th,correct=r,accept=a,conditional=r/a,mean_reads=n,all50=r**50))
    from c7_dual_laser import read_curve, joint
    fixed=[]
    for q in [1e-6,1e-5,1e-4]:
        f={n:joint(v,n,q/10) for n,v in read_curve(p,q,101).items()}
        n=max(f,key=f.get)
        fixed.append(dict(q=q,reads_per_bit=n,correct=f[n],all50=f[n]**50))
    # Test a tighter amplitude specification, not a measured calibration.
    d,s=np.meshgrid(np.linspace(-.0001,.0001,21),[.999,1,1.001])
    tight=dict(pi_us=25,shape='gauss',drift_kHz=.1,amplitude_error=.001,target_error=float(1-pulse(25,'gauss',d,s).min()),spectator_leak=float(pulse(25,'gauss',.2+d,s).max()))
    # Common outage affects all modules; conditional independent correctness p_good.
    goal=.999; corr=[]
    for c in [0,.0001,.0005,.001,.002]:
        req=(goal/(1-c))**(1/50) if 1-c>=goal else None
        corr.append(dict(common_outage=c,required_conditional_node=req,all50_if_good_node=.99999**50*(1-c)))
    assert corr[-1]['required_conditional_node'] is None
    assert abs(corr[0]['required_conditional_node']**50-goal)<1e-12
    # Bell fidelity with previous effective gate assumptions: no optical-readout multiplication.
    B=[dict(total_coherent_us=t,T2_ms=T2*1000,bell_F=bell(5e-5,5e-5,1e-4,t*1e-6,T2)) for t in [50,100,250,500,1000] for T2 in [.01,.1,1.]]
    assert all(0<=r['bell_F']<=1 for r in B)
    out=dict(status='MODEL_ONLY',assumptions=dict(separation_MHz=.2,amplitude_error=.01,drift_samples=21,readout_p=p,cap_reads_per_bit=15),pulse_rows=rows,best_pulse_by_drift=best,readout=read,fixed=fixed,tight_pulse=tight,common_outage=corr,bell=B)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
