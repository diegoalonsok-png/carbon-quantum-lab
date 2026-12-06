"""C7 speculative model. MHz, us, mT. Selective transition RWA, not hardware validation."""
import numpy as np, json
from pathlib import Path
from scipy.linalg import expm
from scipy.optimize import linear_sum_assignment
from scipy.integrate import solve_ivp
from c7_v10_spin36_static import S,I,n,m,B,k,lin,local
h1,e1,v1=local(n); h2,e2,v2=local(m); R=k(v1,v2)
O=np.array([k(s,np.eye(2)) for s in S]); Id=np.eye(36); H0=k(h1,np.eye(6))+k(np.eye(6),h2)
idx=np.array([6*a+b for a in range(4) for b in range(4)])
w=np.array([1,-1,0])/np.sqrt(2); M=k(lin(w,28.024*O+.004316*np.array([k(np.eye(3),i) for i in I])),np.eye(6)); M+=k(np.eye(6),lin(w,28.024*O+.004316*np.array([k(np.eye(3),i) for i in I])))
def metrics(U,T):
 A=U[np.ix_(idx,idx)]; d=len(idx); s=np.trace(A.conj().T@A).real/d; fe=abs(np.trace(T.conj().T@A))**2/d**2
 return dict(survival=float(s),F_ent=float(fe),F_avg_unconditional=float((d*fe+s)/(d+1)),unitarity=float(np.max(abs(U.conj().T@U-Id))))
def model(u):
 u=np.asarray(u)/np.linalg.norm(u); H=H0.copy(); D=52.07/7.5**3*(np.eye(3)-3*np.outer(u,u))
 for a in range(3):
  for b in range(3): H+=D[a,b]*k(O[a],O[b])
 E,V=np.linalg.eigh(H); _,c=linear_sum_assignment(-abs(R.conj().T@V)**2); E=E[c]; V=V[:,c]; V*=np.exp(-1j*np.angle(np.sum(R.conj()*V,axis=0)))
 return E,V
def pulse(E,V,carrier,amp,duration,steps,cutoff,drag=0):
 D=V.conj().T@M@V; delta=E[:,None]-E[None,:]; mask=(delta>0)&(abs(delta-carrier)<cutoff); C=D*mask; det=delta-carrier; U=Id.copy(); dt=duration/steps
 for j in range(steps):
  t=(j+.5)*dt; x=(t-duration/2)/(duration/6); g=np.exp(-x*x/2); dg=-x*g/(duration/6); z=amp*(g+1j*drag*dg); A=z*C*np.exp(2j*np.pi*det*t)/2; U=expm(-2j*np.pi*(A+A.conj().T)*dt)@U
 return U
def run():
 E,V=model([1,0,0]); D=V.conj().T@M@V; a,b=0,2; f=E[b]-E[a]; omega=2.; duration=1/(2*omega*.416643); amp=omega/abs(D[b,a]); T=np.zeros((16,16),complex)
 for j in range(16): T[j^2,j]=1
 out=[]
 for cutoff in (20,80,150):
  for steps in (64,128,256):
   for drag in (0,.01):
    U=pulse(E,V,f,amp,duration,steps,cutoff,drag); out.append(dict(cutoff_MHz=cutoff,steps=steps,drag_us=drag,**metrics(U,T)))
 psi=np.zeros(36,complex); psi[idx[0]]=psi[idx[-1]]=2**-.5; rho=np.outer(psi,psi.conj()); Z=np.diag([1 if a//6<2 else -1 for a in range(36)]); g=1/(2*465)
 def rhs(t,y):
  r=y.reshape(36,36); return (g*(Z@r@Z-r)).ravel()
 r=solve_ivp(rhs,(0,20),rho.ravel(),rtol=1e-9,atol=1e-11).y[:,-1].reshape(36,36)
 assert abs(np.trace(r)-1)<1e-8 and np.linalg.eigvalsh(r).min()>-1e-8
 optical=[]
 for det in (.6,.9):
  eta=.03*15/(1+.03*15)*.5*.8*det; p=.05; good=2*p*(1-p)*eta; bad=p*p*(2*eta-eta*eta); optical.append(dict(detector=det,eta=eta,one_click_good_rate=2e5*good,one_click_false_rate=2e5*bad,BK_ideal_rate=1e5*.5*eta**2))
 result=dict(status='speculative computational model; no devices measured',mw_target='swap energy-ordered e2 doublets, not calibrated nuclear-preserving X',carrier_MHz=float(f),duration_us=duration,scan=out,lindblad_dephasing_only=dict(dimension=1296,trace_error=float(abs(np.trace(r)-1)),min_eigenvalue=float(np.linalg.eigvalsh(r).min()),coherence_ratio=float(abs(r[idx[0],idx[-1]])/.5),expected=float(np.exp(-20/465))),optical=optical)
 Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)); print(json.dumps(result,indent=2))
if __name__=='__main__':run()
