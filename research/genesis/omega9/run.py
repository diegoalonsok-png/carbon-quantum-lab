import numpy as np,json
from pathlib import Path
a=3.567; b=a/np.sqrt(2); d=a*np.sqrt(3)/4; H=4*d/3
rows=[]
for name,seq,s in [('3C','ABC',0),('2H','AB',0),('4H','ABAC',0),('3C trigonal','ABC',-.01)]:
 cell=np.array([[b,0,0],[-b/2,b*np.sqrt(3)/2,0],[0,0,H*len(seq)*(1+s)]])
 pts=[]
 for i,L in enumerate(seq):
  x={'A':0,'B':1/3,'C':2/3}[L]; y=(-x)%1
  for z in [0,d]: pts.append([x,y,(i*H+z)/(len(seq)*H)])
 p=np.array(pts)@cell
 shifts=np.array([(i,j,k) for i in [-1,0,1] for j in [-1,0,1] for k in [-1,0,1]])@cell
 bonds=[];angles=[]; fifth=[]
 for q in p:
  v=(p[None,:,:]+shifts[:,None,:]-q).reshape(-1,3); r=np.linalg.norm(v,axis=1); ix=np.argsort(r); ix=ix[r[ix]>1e-8]; u=v[ix[:4]]; l=r[ix[:4]]; bonds.extend(l); fifth.append(r[ix[4]])
  angles.extend(np.degrees(np.arccos(np.clip((u@u.T/np.outer(l,l))[np.triu_indices(4,1)],-1,1))))
 rows.append(dict(phase=name,bond_min=float(min(bonds)),bond_max=float(max(bonds)),angle_min=float(min(angles)),angle_max=float(max(angles)),fifth_min=float(min(fifth)),density=float(len(p)*12*1.66053906660/abs(np.linalg.det(cell)))))
print(json.dumps(rows,indent=2));Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2))
