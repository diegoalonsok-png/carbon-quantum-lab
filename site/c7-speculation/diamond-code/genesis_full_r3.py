import numpy as np, json
from scipy.stats import binom
# Reduced logical Pauli channel; all rates hypothetical. No physical pulse simulation.
def run(n,gate,k,optical,persistent):
    d=np.array([1.,0.,0.,0.]); out={}; success=1.; elapsed=0.
    def fault(p,mask):
        nonlocal d
        d=(1-p)*d+p*d[np.arange(4)^mask]
    for i in range(1,1001):
        if not persistent: d=np.array([1.,0.,0.,0.])
        fault(.0002,1); fault(.0001,2)
        fault(.0002 if persistent else .0004,1)
        fault(optical,2)
        elapsed+=10+gate+5
        if i%k==0 or not persistent:
            span=k if persistent else 1
            p=-np.expm1(-(span*(10+gate+5)+2*(n-1)*gate)/5000)/2
            fault(float(binom.sf(n//2,n,p)),2)
            fault((1-(1-2*.00002)**(2*(n-1)))/2,2)
            elapsed+=2*(n-1)*gate
        success*=.998
        if i in (10,100,1000):
            rem=i%k if persistent else 0
            p=-np.expm1(-rem*(10+gate+5)/5000)/2
            q=float(binom.sf(n//2,n,p)); final=(1-q)*d+q*d[np.arange(4)^2]
            assert abs(final.sum()-1)<1e-10 and min(final)>=0
            out[str(i)]={'entanglement_fidelity':float(final[0]),'average_fidelity':float((2*final[0]+1)/3),'all_diagnostics_success':success,'elapsed_us':elapsed}
    return out
rows=[]
for n in (3,5,7):
 for g in (.5,1,2):
  for k in (1,5,10,20):
   for o in (.00001,.0001,.001):
    rows.append(dict(n=n,gate=g,interval=k,optical=o,persistent=True,results=run(n,g,k,o,True)))
best=max((r for r in rows if r['optical']==.0001),key=lambda r:r['results']['1000']['entanglement_fidelity'])
reset=run(best['n'],best['gate'],best['interval'],best['optical'],False)
result=dict(model='hypothetical logical Pauli channel',configurations=len(rows),best_at_optical_1e_4=best,independent_reset=reset,optical_sensitivity=[max((r for r in rows if r['optical']==o),key=lambda r:r['results']['1000']['entanglement_fidelity']) for o in (.00001,.0001,.001)],rows=rows)
with open('genesis_full_r3.json','w') as f: json.dump(result,f,indent=2)
print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
