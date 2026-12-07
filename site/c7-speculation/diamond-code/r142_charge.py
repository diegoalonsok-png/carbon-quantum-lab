import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
# Hypothetical charge/spin optical rates per microsecond; states NV- bright, dark, NV0.
# Conditional nuclear coherence: charge-dependent frequency and optical dephasing.
rows=[]
for ion in (.001,.02):
 for delta in (.00005,.05):
  for t in (.5,1,2,5,10):
   Q=np.array([[-ion,1,.2],[0,-1-ion,0],[ion,ion,-.2]])
   P=expm(Q*t); assert np.allclose(P.sum(0),1)
   L=Q-np.diag([.0001,.0001,.002])-1j*2*np.pi*np.diag([0,delta,delta])
   C=expm(L*t); idle=np.exp(-20/1e6)
   for n in (1,10,100,1000):
    p=np.linalg.matrix_power(P,n)@np.array([0.,1.,0.]); c=np.linalg.matrix_power(C*idle,n)@np.array([0.,1.,0.]); assert abs(c.sum())<=1+1e-10
    rows.append(dict(ion=ion,delta_MHz=delta,pulse_us=t,cycles=n,bright=float(p[0]),neutral=float(p[2]),mean_memory_fidelity=float((2+abs(c.sum()))/3),elapsed_us=n*(20+t)))
Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2))
print(len(rows)); print([r for r in rows if r['ion']==.001 and r['delta_MHz']==.00005 and r['cycles']==1000])
