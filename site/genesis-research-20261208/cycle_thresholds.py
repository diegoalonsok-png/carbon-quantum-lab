"""Conditional nuclear-flip threshold. All rates unmeasured."""
import json
from scipy.optimize import brentq
from optical_budget import p50
rows=[]
for rate in [0.,.01,.04]:
    q=brentq(lambda q:p50(rate,rate,q)-.999,0,1e-5,xtol=1e-15)
    rows.append(dict(rate_per_ms=rate,q_crossing=q,all50=p50(rate,rate,q)))
print(json.dumps(dict(status="MODEL ONLY",rows=rows),indent=2))
