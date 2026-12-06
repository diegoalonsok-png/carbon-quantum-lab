import numpy as np, json
from pathlib import Path
from itertools import combinations
A=.3567/4; v=np.array([-38,-38,-36])*A; z=np.ones(3)/np.sqrt(3)
pairs=list(combinations(range(4),2)); cross=[1,2,3,4]
def coupling(p):
 r=np.stack([p[...,j,:]-p[...,i,:] for i,j in pairs],axis=-2); n=np.linalg.norm(r,axis=-1); return 52.07*(1-3*(r@z/n)**2)/n**3,n
# Translation of the second pair on the same fcc sublattice; preserve intra-pair geometry.
q=np.arange(-80,81,2); x,y,z0=np.meshgrid(q,q,q,indexing='ij'); k=np.stack([x.ravel(),y.ravel(),z0.ravel()],axis=1); k=k[k.sum(axis=1)%4==0]; s=k*A
keep=(np.linalg.norm(s,axis=1)>=4)&(np.linalg.norm(s,axis=1)<=10); s=s[keep]
p=np.stack([np.zeros_like(s),np.broadcast_to(v,s.shape),s,s+v],axis=1)
with np.errstate(divide='ignore',invalid='ignore'): j,r=coupling(p)
keep=r.min(axis=1)>=4; p,j,r=p[keep],j[keep],r[keep]; strength=abs(j[:,cross]); order=np.argsort(strength,axis=1); bridge=strength.max(axis=1); second=np.sort(strength,axis=1)[:,-2]; ratio=second/bridge
# Pick strongest bridge under a 4 nm minimum distance, and a more selective bridge with <= 25% relative second edge.
idxs={'strongest':int(np.argmax(bridge)),'selective':int(np.argmax(np.where(ratio<=.25,bridge,-1)))}
assert ratio[idxs['selective']]<=.25
old=np.array([np.zeros(3),v,[11.0577,21.7587,-5.3505],np.array([11.0577,21.7587,-5.3505])+v]); rng=np.random.default_rng(6120697); delta=rng.normal(0,.025/np.sqrt(2),(4096,4,3)); rows=[]
for name, pp in [('isolated_D80',old)]+[(name,p[i]) for name,i in idxs.items()]:
 jj,rr=coupling(pp); best=cross[int(np.argmax(abs(jj[cross])))]; js,_=coupling(pp+delta); times=125/abs(js[:,best]); nominal=125/abs(jj[best]); ratio0=sorted(abs(jj[cross]))[-2]/abs(jj[best]); rows.append(dict(name=name,positions_nm=pp.tolist(),pair_order=pairs,J_MHz=jj.tolist(),bridge=list(pairs[best]),bridge_ns=nominal,bridge_time_p95_ns=float(np.quantile(times,.95)),second_to_bridge_ratio=ratio0,min_distance_nm=float(rr.min()),intrapair_ns=125/abs(jj[0])))
out=dict(stage='D9.4a',seed=6120697,eligible_translations=len(p),samples=4096,relative_displacement_sd_nm=.025,minimum_separation_nm=4,translation_radius_nm=[4,10],selective_ratio_cap=.25,scope='Geometric point-dipole longitudinal DQ model. Ideal isolated-edge time, not full gate; 4 nm bound is assumed not manufacturing verified. No pulses, bath, cross-edge cancellation or fabrication yield.',results=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
