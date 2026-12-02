"""CQ-DIAMOND03: conditional all-diamond robust co-design; no calibration."""
import torch as t, math, json, csv, pathlib, sys
D=t.float64;t.set_num_threads(1)
def run():
    def grid(*a):return t.cartesian_prod(*[t.tensor(x,dtype=D) for x in a])
    g=grid([.2,.5,1.],[2.,5.,10.],[.05,.1,.2],[10.,20.,30.,50.,100.])
    w,L,h,d=(g*t.tensor([1e-6,1e-6,1e-6,1e-9],dtype=D)).T
    def field(n):
        u=(t.arange(n,dtype=D)+.5)/n
        x=w[:,None,None]*(u[None,:,None]-.5);z=d[:,None,None]+h[:,None,None]*u[None,None,:]
        r2=x*x+z*z
        return 1e-7*(L[:,None,None]*z/(r2*t.sqrt((L[:,None,None]/2)**2+r2))).mean((1,2))/math.sqrt(3)
    b=field(256);err=float(((b-field(128)).abs()/b).max());assert err<1e-4
    # Three deliberately hypothetical joint scenarios, not material measurements.
    # resistivity ohm cm, contact ohm, added dephasing rate at 20 nm, return projection factor
    s=t.tensor([[.01,5e4,1e3,.95],[.1,1e5,1e4,.85],[.3,3e5,5e4,.7]],dtype=D)
    rho,rc,noise,ret=s.T
    R=L[:,None]*rho[None,:]*.01/(w*h)[:,None]+rc
    # Current setpoint is common across uncertainty scenarios; compliance reduces actual I.
    setpoints=t.tensor([14.1,25,50,75,100],dtype=D)*1e-9
    I=t.minimum(setpoints[None,:,None],.01/R[:,None,:]);P=I**2*R[:,None,:]
    assert float((I*R[:,None,:]).max())<=.010000000001 and float(P.max())<=1.000000001e-9
    rows=[]
    for T,bare in [(.3,186),(77,150),(300,100)]:
        # Phenomenological distance-dependent dephasing; not a prediction of boron noise.
        T2=1/(1/(bare*1e-6)+noise[None,:]*(20e-9/d[:,None])**2)
        dead=10e-6;C=.1;n=8.3;gamma=2*math.pi*28.024e9
        tau=(T2-2*dead+t.sqrt((2*dead-T2)**2+16*T2*dead))/4
        eta=t.sqrt(tau+dead)*t.exp(tau/T2)/(gamma*(2/math.pi)*tau*C*math.sqrt(n))
        B=b[:,None,None]*I*ret[None,None,:];snr=B/eta[:,None,:]
        worst=snr.min(2).values;maxp=P.max(2).values
        for i,j in t.cartesian_prod(t.arange(len(g)),t.arange(len(setpoints))).tolist():
            rows.append(dict(T_K=T,width_um=float(g[i,0]),length_um=float(g[i,1]),thickness_um=float(g[i,2]),distance_nm=float(g[i,3]),setpoint_nA=float(setpoints[j]*1e9),worst_SNR_1s=float(worst[i,j]),max_power_pW=float(maxp[i,j]*1e12),min_current_nA=float(I[i,j].min()*1e9),min_T2_us=float(T2[i].min()*1e6),worst_eta_nT_sqrtHz=float(eta[i].max()*1e9),worst_time_for_SNR5_s=float((5/worst[i,j])**2),scenario_SNR=snr[i,j].tolist()))
    best={};counts={}
    for T in [.3,77,300]:
        subset=[r for r in rows if r['T_K']==T];best[str(T)]=max(subset,key=lambda r:r['worst_SNR_1s']);counts[str(T)]=sum(r['worst_SNR_1s']>=5 and r['worst_eta_nT_sqrtHz']<=20 for r in subset)
    baseline=next(r for r in rows if r['T_K']==300 and r['width_um']==.5 and r['length_um']==10 and r['thickness_um']==.1 and r['distance_nm']==20 and abs(r['setpoint_nA']-14.1)<1e-8)
    return dict(id='CQ-DIAMOND03',torch=str(t.__version__),geometry_count=len(g),design_temperature_cases=len(rows),scenario_evaluations=len(rows)*len(s),grid_delta=err,scenarios=s.tolist(),best=best,pass_counts=counts,baseline=baseline,limitations='Normal ohmic all-diamond channel, uniform finite rectangular current; ideal cubic axis projection multiplied by assumed return-path factor, not a solved return geometry. Uncalibrated rho/contact/dephasing priors independent of T, bare T2 assumptions 186/150/100 us. No doping calibration, cooling power, measured optical readout, DC sensitivity or fabrication proof. Joule power only, <=1 nW by 10 mV and 100 nA cap. Same current setpoint with voltage compliance in all scenarios.',rows=rows)
if __name__=='__main__':
    result=run();p=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'resultados_diamond03');p.mkdir(parents=True,exist_ok=True);rows=result.pop('rows');(p/'summary.json').write_text(json.dumps(result,indent=2)+'\n');
    with (p/'scenarios.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    print(json.dumps(result,indent=2))
