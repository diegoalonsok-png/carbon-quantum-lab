"""CQL v1.4: conditional CPU screens; no calibrated hardware predictions."""
import csv,json,math,sys,pathlib
import torch as t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
t.set_default_dtype(t.float64);t.set_num_threads(1);t.manual_seed(1401)
o=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else 'resultados_v14');o.mkdir(parents=True,exist_ok=True)
ref=t.tensor([3,0,-3,.01,.3,88.3,14.1,186,648,.55,.02,.3]);names='Vtop Vchannel Vbottom Vsd T_K Eg_meV Isd_nA Hahn_us CPMG8_us SIL_fraction MW_target leakage_pA_target'.split();cfg=dict(zip(names,ref.tolist()))
def save(n,h,rows):
 with (o/(n+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(h);w.writerows(rows)
def plot(n,x,ys,xl,yl,log=False):
 fig,ax=p.subplots();
 for k,v in ys.items():ax.plot(x,v,marker='.',label=k)
 if log:ax.set(xscale='log',yscale='log')
 ax.set(xlabel=xl,ylabel=yl);ax.grid(alpha=.2);ax.legend();fig.tight_layout();fig.savefig(o/(n+'.png'),dpi=150);p.close(fig)
# T1: assumed extra dephasing at 300 K; T2(0.3 K) fixed, not measured.
T=t.tensor([.3,1,4,10,20,50,77,100,150,200,250,300]);r=t.tensor([0,1e3,1e5,1e6]);Q=1e6/(1/(ref[7]*1e-6)+r[:,None]*(T**2-.3**2)/(300**2-.3**2));assert t.allclose(Q[:,0],ref[7].expand(4))
save('01_temperature',['T_K']+[f'T2_us_rate_{x:g}' for x in r.tolist()],zip(T.tolist(),*Q.tolist()));plot('01_temperature',T.tolist(),{str(x):q for x,q in zip(r.tolist(),Q.tolist())},'T (K)','Hahn T2 (us)',True)
# T2: global rectangular pi pulse; 1 MHz Rabi, ideal single transition. Optical assumed 2.9% at 2 um.
xy=t.cartesian_prod(t.arange(5.),t.arange(5.))*2;d=t.cdist(xy,xy);off=~t.eye(25,dtype=t.bool);opt=t.exp(math.log(.029)*(d/2)**2);mws=[];xt=[]
for g in [(8,0),(8,40)]:
 f=xy@t.tensor(g,dtype=t.float64);delta=f[:,None]-f[None,:];R=t.sqrt(1+delta**2);mw=t.sin(math.pi*R/2)**2/R**2;assert t.allclose(mw.diag(),t.ones(25));mws.append(mw);xt.append([len(t.unique(f)),float(mw[off].max()),float((f.max()-f.min()))])
save('02_crosstalk',['target','other','distance_um','MW_1D_probability','MW_2D_probability','optical_relative'],[(i,j,float(d[i,j]),float(mws[0][i,j]),float(mws[1][i,j]),float(opt[i,j])) for i in range(25) for j in range(25)])
fig,axs=p.subplots(1,3,figsize=(10,3));
for ax,v,label in zip(axs,[*mws,opt],['MW 1D','MW 2D candidate','Optical']):
 im=ax.imshow(v.numpy(),vmin=0,vmax=1);ax.set_title(label);fig.colorbar(im,ax=ax)
fig.tight_layout();fig.savefig(o/'02_crosstalk.png',dpi=150);p.close(fig)
# T3: ideal AC echo, not DC; 8.3 detected versus emitted photons; 10 us overhead.
gamma=2*math.pi*28.024e9;tau=t.logspace(-8,-2,1000);n=t.tensor([8.3,8.3*ref[9]]);eta=1e9*t.sqrt(tau+1e-5)/(gamma*(2/math.pi)*tau*.1*t.sqrt(n[:,None])*t.exp(-tau/(ref[7]*1e-6)));idx=eta.argmin(1)
save('03_sensitivity',['tau_us','detected_nT_sqrtHz','emitted_nT_sqrtHz'],zip((tau*1e6).tolist(),*eta.tolist()));plot('03_sensitivity',(tau*1e6).tolist(),{'detected':eta[0].tolist(),'emitted':eta[1].tolist()},'tau (us)','AC sensitivity (nT/sqrt Hz)',True)
# T4: same 1000 virtual chips under 3 hypothetical response laws; bounded Gaussian copula.
N=1000;load=t.tensor([.6,.4,-.4,.3,.5]);z=t.randn(N,1)*load+t.randn(N,5)*t.sqrt(1-load**2);a,b,c,dosepos,e=(t.erf(z/math.sqrt(2))*t.tensor([.05,.01,.01,.1,.1])).T;rows=[];counts=[]
for k in [.5,1,2]:
 E=ref[5]+k*(-100*a+5*(b-c)+10*e);I=ref[6]*t.exp(k*(-4*a+2*(b-c)-2*dosepos.abs()+e));H=ref[7]*t.exp(-k*(4*a.abs()+3*dosepos.abs()+2*e.abs()+5*(b-c).abs()));ok=(E>=80)&(E<=95)&(I>=10)&(I<=18)&(H>150);counts.append(int(ok.sum()));rows.extend(zip([k]*N,range(N),a.tolist(),b.tolist(),c.tolist(),dosepos.tolist(),e.tolist(),E.tolist(),I.tolist(),H.tolist(),ok.int().tolist()))
save('04_monte_carlo',['scale','chip','hBN_fraction','Vplus_error','Vminus_error','alignment_um','dose_fraction','Eg_meV','Isd_nA','T2_us','pass'],rows);plot('04_monte_carlo',[.5,1,2],{'pass %':[x/10 for x in counts]},'Assumed response scale','Pass fraction (%)')
# T5: exact integrated exponential covariance, ideal pulses, normalize Hahn to 186 us.
def chi(x,n,c):
 edges=[0]+[(i+.5)/n for i in range(n)]+[1];m=0.;s=0.
 for i,(a,b) in enumerate(zip(edges,edges[1:])):
  dt=x*(b-a);q=-t.expm1(-dt/c);sg=(-1)**i;s+=c*(dt-c*q)+sg*m*c*q;m=m*(1-q)+sg*c*q
 return s
seq=[1,4,8,16,8];labels=['Hahn','CPMG4','CPMG8','CPMG16','XY8'];times=[]
for c in [1.,20.,200.,2000.]:
 norm=chi(ref[7],1,c);row=[]
 for n in seq:
  lo=t.tensor(0.);hi=t.tensor(10000.)
  for _ in range(64):
   mid=(lo+hi)/2
   if chi(mid,n,c)<norm:lo=mid
   else:hi=mid
  row.append(float((lo+hi)/2))
 assert abs(row[0]-186)<1e-6 and row[2]==row[4];times.append(row)
save('05_sequences',['correlation_us']+labels,zip([1,20,200,2000],*zip(*times)));plot('05_sequences',[1,20,200,2000],dict(zip(labels,zip(*times))),'Correlation (us)','T2 (us)',True)
# C: normal-state current hypotheses only, no transferable ABC gap or calibrated noise.
rho=t.tensor([[.04,.4,4],[.01,.04,.4],[.001,.01,.1]]);I=ref[3]/(rho*.01*10e-6/(.5e-6*.1e-6)+1e5)*1e9
save('06_design_c',['variant','rho_ohm_cm','I_nA_100kohm_contacts'],[(m,float(rho[i,j]),float(I[i,j])) for i,m in enumerate(['C1','C2','C3']) for j in range(3)])
plot('06_design_c',range(3),dict(zip(['C1','C2','C3'],I.tolist())),'Resistivity scenario index','Current (nA)')
s={'reference_hypotheses':cfg,'torch':str(t.__version__),'seed':1401,'T2_300K_us':Q[:,-1].tolist(),'crosstalk_groups_max_probability_span_MHz':xt,'optical_assumed_max':float(opt[off].max()),'AC_eta_nT_sqrtHz':eta[t.arange(2),idx].tolist(),'MC_pass_counts':counts,'sequences_us':times,'C_current_nA':I.tolist(),'limitations':'All values conditional. No common calibrated operating point. No measured thermal noise, transport, leakage, optical collection, manufacturing yield or gate fidelity. 2D gradient candidate needs field map and pulse validation; ideal XY8 equals CPMG8. AC only. No DOI change.'};(o/'summary.json').write_text(json.dumps(s,indent=2)+'\n');(o/'resumen.txt').write_text(json.dumps(s,indent=2)+'\n');print(json.dumps(s,indent=2))
