import numpy as np, json
from pathlib import Path
from itertools import combinations
A=np.array([-128,-128,-128]); B=np.array([32,-32,0]); basis=np.array([[0,0,0],[-38,-38,-36],[-70,-64,-54],[-108,-102,-90]])
p=np.array([x*A+y*B+b for y in range(5) for x in range(5) for b in basis])*.3567/4
r=p[:,None,:]-p[None,:,:]; d=np.linalg.norm(r,axis=-1); np.fill_diagonal(d,np.inf)
J=52.07*(1-(r.sum(-1)/d)**2)/d**3
edges={k:[] for k in ('outer','central','horizontal','vertical')}
for y in range(5):
 for x in range(5):
  i=4*(5*y+x); edges['outer'] += [(i,i+1),(i+2,i+3)]; edges['central'] += [(i+1,i+2)]
  if x<4: edges['horizontal'].append((i+3,i+4))
  if y<4: edges['vertical'].append((i,i+20))
# All nonactive electronic sites ideally parked in m=0; ignore transverse/hyperfine and transfers.
def phase_budget(es,t):
 return 2*np.pi*t*sum(abs(J[i,j]) for a,b in combinations(es,2) for i in a for j in b)
rows=[]
for budget in [1e-4,1e-3,1e-2]:
 out=[]
 for name,es in edges.items():
  t=1/(8*abs(J[es[0]])); assert all(np.isclose(abs(J[e]),abs(J[es[0]])) for e in es)
  batches=[]
  for e in es:
   for b in batches:
    if not set(e)&set(sum((list(q) for q in b),[])) and phase_budget(b+[e],t)<=np.arcsin(np.sqrt(budget)):
     b.append(e); break
   else: batches.append([e])
  out.append(dict(family=name,edges=len(es),batches=len(batches),max_parallel=max(map(len,batches)),interaction_ns=t*1000,total_interaction_ns=t*1000*len(batches),max_phase_bound_rad=max(phase_budget(b,t) for b in batches)))
 rows.append(dict(crosstalk_infidelity_bound=budget,families=out,total_interaction_ns=sum(x['total_interaction_ns'] for x in out)))
result=dict(stage='D95-concept',scope='Ideal projected DQ longitudinal model; all inactive electrons in m_s=0, nuclear memory and transfer assumed ideal and excluded. Greedy batches not optimal; norm bound on coherent crosstalk alone, no device gate fidelity.',N=100,pair_count=4950,selected_edge_count=sum(map(len,edges.values())),single_pair_serial_ns=sum(1000/(8*abs(J[e])) for es in edges.values() for e in es),rows=rows)
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
