"""CQ-DIAMOND04: boron vs no boron; sealed environment scenario screen."""
import torch as t, math, itertools, json, csv, pathlib, sys
t.set_default_dtype(t.float64);t.set_num_threads(1)
def run():
    # Assumed normal-state resistivity (ohm cm) at 0.3,77,300 K.
    # No superconductivity, actual vacuum or encapsulation physics inferred.
    materials=["intrinsic_no_B","light_B","heavy_B","graphitic_no_B"]
    rho=t.tensor([[1e14,1e14,1e12],[1e8,1e3,10],[.1,.05,.02],[.4,.1,.04]])
    # Extra dephasing at 20 nm, s^-1: hypothetical, not fitted.
    rates=t.tensor([0.,2000.,20000.,50000.])
    envs=["open_air","sealed_dry_inert","sealed_vacuum"]
    # Independent stress assumptions; vacuum is not guaranteed quieter.
    env_rate=t.tensor([[3000.,10000.,30000.],[1000.,3000.,15000.],[500.,3000.,30000.]])
    temps=[.3,77.,300.];bare=t.tensor([186.,150.,100.])*1e-6
    w,L,h=200e-9,2e-6,200e-9
    rows=[]
    for m,e,j,d,s in itertools.product(range(4),range(3),range(3),[20.,50.,100.],range(3)):
        u=(t.arange(256)+.5)/256;x=w*(u[:,None]-.5);z=d*1e-9+h*u[None,:]
        r2=x*x+z*z
        b=1e-7*(L*z/(r2*t.sqrt((L/2)**2+r2))).mean()/math.sqrt(3)*.85
        R=rho[m,j]*t.tensor([.3,1.,3.])[s]*.01*L/(w*h)+t.tensor([5e4,1e5,3e5])[s]
        I=t.minimum(t.tensor(100e-9),.01/R)
        T2=1/(1/bare[j]+env_rate[e,s]+rates[m]*t.tensor([.3,1.,3.])[s]*(20/d)**2)
        dead=1e-5;tau=(T2-2*dead+t.sqrt((2*dead-T2)**2+16*T2*dead))/4
        eta=t.sqrt(tau+dead)*t.exp(tau/T2)/(2*math.pi*28.024e9*(2/math.pi)*tau*.1*math.sqrt(8.3))
        snr=b*I/eta
        rows.append(dict(material=materials[m],environment=envs[e],T_K=temps[j],distance_nm=d,stress=s,I_nA=float(I*1e9),T2_us=float(T2*1e6),eta_nT_sqrtHz=float(eta*1e9),SNR_1s=float(snr),time_SNR5_s=float((5/snr)**2),joule_pW=float(I**2*R*1e12)))
    assert len(rows)==324 and all(r["joule_pW"]<=1000.000001 for r in rows)
    best=[]
    for m,e,j in itertools.product(materials,envs,temps):
        cases=[r for r in rows if r["material"]==m and r["environment"]==e and r["T_K"]==j]
        d=max([20.,50.,100.],key=lambda d:min(r["SNR_1s"] for r in cases if r["distance_nm"]==d))
        worst=max([r for r in cases if r["distance_nm"]==d],key=lambda r:r["time_SNR5_s"])
        best.append(worst)
    return dict(id="CQ-DIAMOND04",torch=str(t.__version__),cases=len(rows),rho_ohm_cm=rho.tolist(),env_rate_s_inv=env_rate.tolist(),material_extra_rate_s_inv=rates.tolist(),best_worst=best,rows=rows,limitations="Hypothetical normal-state ohmic resistivity and dephasing stress scenarios, not measured dopant concentrations, pressure, gas or surface properties. No superconductivity, charge stability, leakage, package stress, optical loss, or real thermal boundary. 0.3 K means thermalized package, not room-temperature gas. 100 nA cap, 10 mV compliance, ideal AC echo, assumed 0.85 return factor. Intrinsic diamond control cannot carry useful current under these assumptions.")
if __name__=="__main__":
    r=run();p=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "resultados_diamond04");p.mkdir(parents=True,exist_ok=True);rows=r.pop("rows")
    (p/"summary.json").write_text(json.dumps(r,indent=2)+"\n")
    with (p/"scenarios.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(json.dumps(r,indent=2))
