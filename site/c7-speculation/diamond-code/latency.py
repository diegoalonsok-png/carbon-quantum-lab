import math,json
rows=[]
for latency in [0,1,5,10,20,50,100]:
 for n in range(1,1001):
  dt=1000/n
  if dt<latency: continue
  p=-math.expm1(-dt/10000)/2
  p=p+0.0001-2*p*0.0001
  q=3*p*p-2*p**3
  q=q+0.000001-2*q*0.000001
  f=(1+(1-2*q)**n)/2
  rows.append(dict(latency_us=latency,cycles=n,interval_us=dt,logical_no_phase_flip=f,available_fraction=1-latency/dt))
print(json.dumps([max((r for r in rows if r['latency_us']==l),key=lambda r:r['logical_no_phase_flip']) for l in [0,1,5,10,20,50,100]],indent=2))
