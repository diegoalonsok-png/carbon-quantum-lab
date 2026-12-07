import numpy as np,json
from scipy.linalg import eigh_tridiagonal
from pathlib import Path
rng=np.random.default_rng(6120650); rows=[]
for n in [4,8,16,32,64,100]:
 noise=rng.normal(0,.02,(32,n))
 for det in [0,10,30,100]:
  vals=[]
  for d in noise:
   v=np.zeros(n,complex);v[0]=1
   for k in range(n-1):
    # Spectators alternate detuning; active pair resonant. Effective exchange only.
    z=d+2*np.pi*det*(-1.)**np.arange(n);z[k:k+2]=d[k:k+2]
    j=np.full(n-1,np.pi*.01);j[k]=np.pi
    w,U=eigh_tridiagonal(z,j);v=U@(np.exp(-.5j*w)*(U.T@v))
   a=v[-1]*(1j)**(n-1);vals.append((3+abs(a)**2+2*a.real)/6)
  rows.append(dict(n=n,detuning_MHz=det,mean=float(np.mean(vals)),p05=float(np.quantile(vals,.05))))
Path(__file__).with_name('results.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows))
