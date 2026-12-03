"""C6: conditional room-temperature NV screening, not atomistic or device validation."""
import torch as t, math, json, csv, pathlib
D=t.float64;t.set_num_threads(1)
O=pathlib.Path(__file__).parent/'resultados_c6';O.mkdir(exist_ok=True)
# C13 percent, strain percent, nearest conductor nm, scenario index
x=t.cartesian_prod(t.tensor([1.1,.1,.01],dtype=D),t.tensor([0,.05,.1,.2],dtype=D),t.tensor([50.,100.,150.],dtype=D),t.arange(3,dtype=D))
c,e,d,j=x.T;j=j.long()
# Explicit uncalibrated assumptions: T1, residual rate, extra conductor noise,
# transverse splitting slope MHz per percent strain; longitudinal magnetic and transverse splitting noise MHz.
P=t.tensor([[6e-3,500,2e3,10,.020,.005],[3e-3,2500,2e4,10,.050,.025],[1e-3,8000,1e5,10,.100,.100]],dtype=D)
T1,r0,rc,k,sb,se=P[j].T
# Hypothetical residual rates, no inference from strain to Hahn improvement.
# Nuclear contribution normalized to illustrative 1.8 ms at .3% C13; not a fit.
rn=(c/.3).sqrt()/1.8e-3
T2=1/(1/(2*T1)+r0+rn+rc*.9*(20/d)**2)
# Effective ms=+-1 splitting, quasi-static independent noise; bias 0.05 mT.
b=28.024*.05; E=k*e; den=(b*b+E*E).sqrt()
sigma=((b/den*sb)**2+(E/den*se)**2+(.005*(c/.01).sqrt())**2+.005**2).sqrt()
Tstar=1/(math.sqrt(2)*math.pi*sigma*1e6)
# Thin conductor, 2 um length, 200 nm width, 2 nm thickness, 90% effective sp2 fraction
rho=t.tensor([.0028,.02,.1],dtype=D);contact=t.tensor([5e4,1e5,3e5],dtype=D);pc=t.tensor([.3,.5,.7],dtype=D);kappa=t.tensor([1.6,2.,2.4],dtype=D)
sig=1/(rho*.01)*((.9-pc)/(1-pc))**kappa
I=.01/(2e-6/(sig*200e-9*2e-9)+contact)*1e9
# No-conductor matched control for isolating proximity cost.
Tbare=1/(1/(2*T1)+r0+rn)
rows=[]
for i in range(len(x)):
 rows.append(dict(C13_pct=float(c[i]),strain_pct=float(e[i]),clearance_nm=float(d[i]),scenario=int(j[i]),T1_ms=float(T1[i]*1e3),T2_us=float(T2[i]*1e6),T2star_us=float(Tstar[i]*1e6),no_conductor_T2_us=float(Tbare[i]*1e6),I_nA=float(I[j[i]])))
with (O/'scenarios.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
# Independent electron spins, secular ZZ, angular factor=1; ideal refocused CZ.
r=t.tensor([5.,10.,15.,20.,25.,50.,150.,2000.],dtype=D);J=52.04e6/r**3;tg=1/(2*J)
F=(4*((1+t.exp(-tg[:,None]/T2[None,:]))/2)**2+1)/5
coupling=[dict(distance_nm=float(r[i]),J_Hz=float(J[i]),CZ_us=float(tg[i]*1e6),Favg_min=float(F[i].min()),Favg_max=float(F[i].max())) for i in range(len(r))]
sel=[q for q in rows if q['C13_pct']==.01 and q['strain_pct']==.1 and q['clearance_nm']==150]
summary=dict(id='CQ-C6-01',torch=str(t.__version__),cases=len(rows),scenario_parameters=P.tolist(),reference=sel,thin_channel_I_nA=I.tolist(),coupling=coupling,limitations='Uncalibrated phenomenological screen. No atomistic superlattice, no actual strain tensor or measured noise PSD, no T1 prediction, no optical initialization/readout or control fidelity validation. Ramsey proxy for a double-quantum splitting; common temperature/electric noise floor assumed. Hahn strain benefit not presumed. CZ uses independent Markov dephasing at Hahn T2, ideal refocusing and angular factor one; not a gate prediction. No SNR inference from conductor current.')
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
