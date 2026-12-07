import math,json
rows=[]
for rate in [100,1000,10000,100000]:
 for exposure in [.1,1,5,10]:
  for n in [1,4]:
   rows.append(dict(rate_s=rate,exposure_us=exposure,n=n,survival=math.exp(-n*rate*exposure*1e-6)))
comparison=[dict(rate_s=rate,gate_us=t,extra_survival_continuous=math.exp(-4*rate*t*1e-6)) for rate in [100,1000,10000,100000] for t in [.707456,38.832]]
print(json.dumps(dict(rows=rows,comparison=comparison,assumptions="Hypothetical independent irreversible charge loss; no recovery or spin fidelity."),indent=2))
