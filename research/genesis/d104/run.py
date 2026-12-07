import numpy as np,json
from pathlib import Path
rng=np.random.default_rng(6120644)
# Classical OU longitudinal noise, ideal instantaneous pi pulses, 100 us hold.
n=4096; steps=1000; dt=.1; sigma=.002; tau=20
b=np.empty((n,steps)); b[:,0]=rng.normal(0,sigma,n); a=np.exp(-dt/tau)
for k in range(1,steps): b[:,k]=a*b[:,k-1]+sigma*np.sqrt(1-a*a)*rng.normal(size=n)
rows=[]
for pulses in [0,1,4,8,16,32]:
 t=(np.arange(steps)+.5)*dt; flips=(np.arange(pulses)+.5)*100/max(pulses,1); y=(-1.)**np.searchsorted(flips,t); phase=2*np.pi*dt*(b@y); c=float(np.cos(phase).mean()); se=float(np.cos(phase).std(ddof=1)/np.sqrt(n)); rows.append(dict(pulses=pulses,coherence=c,se=se,phase_error=(1-c)/2))
Path(__file__).with_name('results.json').write_text(json.dumps(rows));print(json.dumps(rows))
