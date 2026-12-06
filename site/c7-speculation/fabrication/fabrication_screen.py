"""Conditional geometry sensitivity study; NOT an implantation or yield simulator."""
import numpy as np, json
from pathlib import Path
N=200000
rng=np.random.default_rng(710)
n=np.array([1,1,1])/np.sqrt(3); m=np.array([1,-1,-1])/np.sqrt(3)
results=[]
for r0 in (7.5,10.,12.):
 for sigma in (1.,2.,3.):
  x=rng.normal(0,sigma,(N,3)); x[:,0]+=r0
  r=np.linalg.norm(x,axis=1); u=x/r[:,None]
  J=-52070*(n@m-3*(u@n)*(u@m))/r**3
  ok=(r>=5)&(r<=15)&(abs(J)>=50)
  results.append(dict(nominal_nm=r0,sigma_relative_xyz_nm=sigma,conditional_fraction=float(ok.mean()),mc_se=float(np.sqrt(ok.mean()*(1-ok.mean())/N)),J_abs_median_kHz=float(np.median(abs(J))),samples=N))
lot=[dict(p=p,sites95=int(np.ceil(np.log(.05)/np.log1p(-p)))) for p in (.001,.005,.01,.02)]
out=dict(status='hypothetical conditional geometry screening, zero measured devices',assumptions='Gaussian relative displacement around [100]; conditional on two NVs existing; orientation fixed; no implantation physics or coherence model',screen=results,independent_site_scenarios=lot)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
