"""C7 integration reference: conditional fabricated pair -> spin-1 projection -> global drive + thermal Lindblad.
Not a fabrication simulation. MHz, us, nm, mT. CPU float64/complex128.
"""
import json, math, itertools
import numpy as np
import torch as T
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.constants import h,k,physical_constants
T.set_num_threads(1); T.set_default_dtype(T.float64)
c=T.complex128; pi=math.pi
I2=T.eye(2,dtype=c); I4=T.eye(4,dtype=c); I16=T.eye(16,dtype=c)
X=T.tensor([[0,1],[1,0]],dtype=c); Y=T.tensor([[0,-1j],[1j,0]],dtype=c); Z=T.diag(T.tensor([1.,-1.])).to(c); A=(X+1j*Y)/2; N=A.mH@A
K=lambda a,b:T.kron(a.contiguous(),b.contiguous())
embed=lambda a,q:K(a,I2) if q==0 else K(I2,a)
xs=[embed(X,q) for q in range(2)];ys=[embed(Y,q) for q in range(2)]; ns=[embed(N,q) for q in range(2)]
def L(H):return -1j*2*pi*(K(I4,H)-K(H.T,I4))
def diss(a):
 b=a.mH@a;return K(a.conj(),a)-.5*(K(I4,b)+K(b.T,I4))
D0=52.07; D=2870.; gamma=28.025
AX=T.tensor([[1.,1,1],[1,-1,-1]])/math.sqrt(3)
s=1/math.sqrt(2); S=T.tensor([[[0,s,0],[s,0,s],[0,s,0]],[[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]],[[1,0,0],[0,0,0],[0,0,-1]]],dtype=c)
def spin(v):return T.einsum('i,ijk->jk',v.to(c),S)
def notch(w,s,R=30.):return 5*w/R*math.exp(-s/15)
def beam_transfer(E):
 # Heavy stationary 12C recoil approximation, NOT displacement yield or EBIE rate.
 return 2*E*(E+2*510.99895)/(12*physical_constants['atomic mass constant energy equivalent in MeV'][0]*1000)*1000

def build(d=7.5,theta=0.,mixed=False,shifts=(0.,0.),B=3.,rvec=None):
 # Local geometric frame: axis [111], perpendicular [1,-1,0].
 n=AX[0]; perp=T.tensor([1.,-1,0])/math.sqrt(2); rhat=math.cos(theta*pi/180)*n+math.sin(theta*pi/180)*perp
 if rvec is not None:
  rhat=T.as_tensor(rvec,dtype=T.float64); assert rhat.shape==(3,) and float(rhat.norm())>0
  rhat=rhat/rhat.norm()
 axes=[n,AX[1] if mixed else n]; b=B*n
 q=[]; f=[]; amp=[]
 for ax,shift in zip(axes,shifts):
  na=spin(ax); H=(D+shift)*na@na+gamma*spin(b); e,v=T.linalg.eigh(H); v=v[:,:2].clone()
  # Gauge each transition to positive real transverse drive matrix element.
  z=(v[:,1].conj()@spin(perp)@v[:,0]); v[:,1]*=T.exp(1j*T.angle(z)); q.append(v); f.append(float(e[1]-e[0]));amp.append(float(abs(z)))
 Hdip=D0/d**3*sum((K(S[i],S[i])-3*K(S[i],spin(rhat))*rhat[i]) for i in range(3))
 P=K(*q); hp=P.mH@Hdip@P
 # Secular in TOTAL excitation number, not individual qubit. Retain |01><10| exchange.
 count=T.tensor([0,1,1,2]); mask=count[:,None]==count[None,:]; Hsec=hp*mask
 J=float((hp[0,0]+hp[3,3]-hp[1,1]-hp[2,2]).real);g=complex(hp[1,2]);
 return dict(f=f,amp=amp,J=J,g=g,Hsec=Hsec,P=P,Hdip=Hdip,rhat=rhat,axes=axes)

def noise(f,T1=5000.,T2=650.,temperature=300.):
 gphi=1/T2-1/(2*T1);assert gphi>=0
 out=T.zeros((16,16),dtype=c)
 for q,nu in enumerate(f):
  ratio=math.exp(-h*nu*1e6/(k*temperature)) if temperature else 0.; down=1/T1/(1+ratio);up=ratio*down
  out+=gphi/2*diss(embed(Z,q))+down*diss(embed(A,q))+up*diss(embed(A.mH,q))
 return out

def fidelity(C,U):
 target=K(U.conj(),U);return float(((T.trace(target.mH@C).real+4)/20))
def metrics(C):
 tr=I4.T.reshape(-1).to(c);err=float((tr@C-tr).abs().max())
 # Column-major Choi reshuffle; unnormalized Choi.
 chn=C.numpy().reshape(4,4,4,4,order='F').transpose(0,2,1,3).reshape(16,16,order='F')
 herm=float(np.max(np.abs(chn-chn.conj().T))); ev=float(np.linalg.eigvalsh(chn).min());assert err<1e-8 and herm<1e-8 and ev>-1e-7,(err,herm,ev)
 return dict(trace_error=err,choi_min=ev,choi_hermiticity=herm)

def apply_virtual_z(C, theta0, theta1):
 # Column-major vec(V rho V^dagger) = (V* tensor V) vec(rho).
 diag=T.exp(-.5j*(theta0*T.tensor([1.,1.,-1.,-1.])+theta1*T.tensor([1.,-1.,1.,-1.])))
 V=T.diag(diag)
 return K(V.conj(),V)@C

def optimize_virtual_z(C,U):
 # Full superoperator overlap, including non-diagonal X targets.
 target=K(U.conj(),U).numpy(); channel=C.numpy()
 signs=np.array([[1,1,-1,-1],[1,-1,1,-1]])
 coeff=np.stack([.5*(np.repeat(z,4)-np.tile(z,4)) for z in signs],axis=1)
 weight=np.sum(target.conj()*channel,axis=1)
 def score(x):
  w=weight*np.exp(1j*(coeff@x))
  return float((w.real.sum()+4)/20),(1j*w[:,None]*coeff).real.sum(axis=0)/20
 seeds=list(itertools.product(np.linspace(-pi,pi,16,endpoint=False),repeat=2))
 seeds=sorted(seeds,key=lambda x:score(x)[0],reverse=True)[:8]+[(0.,0.)]
 candidates=[(np.zeros(2),score((0.,0.))[0])]
 for seed in seeds:
  sol=minimize(lambda x:(-score(x)[0],-score(x)[1]),seed,method='BFGS',jac=True,tol=1e-11)
  candidates.append((sol.x,score(sol.x)[0]))
 best=max(candidates,key=lambda z:z[1]); angles=(best[0]+pi)%(2*pi)-pi
 return angles.tolist(),score(angles)[0]

def gate(m,pulse=.2,mode='echo',shape='rect',T2=650.,solver='cptp',step=.000125,thermal=True,virtual_z=True):
 f=m['f']; df=[0.,f[1]-f[0]]; H0=m['Hsec']+sum(df[q]*ns[q] for q in range(2)); G=L(H0)+(noise(f,T2=T2) if thermal else 0)
 J=m['J']; t=1/(2*abs(J)) if mode=='echo' else 0.; C=I16.clone();time=0.
 def free(dt):
  nonlocal C,time
  C=T.matrix_exp(G*dt)@C;time+=dt
 def driven(targets):
  nonlocal C,time
  # All tones irradiate both spins. Each tone calibrated to its intended transition.
  LX=[L(x) for x in xs];LY=[L(y) for y in ys]
  def coeff(tau):
   a=1. if shape=='rect' else 1-math.cos(2*pi*tau/pulse)
   return [(a*m['amp'][q]/m['amp'][p]/(4*pulse)*math.cos(2*pi*df[p]*(time+tau)), -a*m['amp'][q]/m['amp'][p]/(4*pulse)*math.sin(2*pi*df[p]*(time+tau)),q) for q in range(2) for p in targets]
  if solver=='scipy':
   gn=G.numpy();xn=[a.numpy() for a in LX];yn=[a.numpy() for a in LY]
   def rhs(tau,v):
    H=gn.copy()
    for a,b,q in coeff(tau):H+=a*xn[q]+b*yn[q]
    return (H@v.reshape(16,16)).ravel()
   sol=solve_ivp(rhs,(0,pulse),C.numpy().ravel(),method='DOP853',rtol=2e-11,atol=2e-13,max_step=min(pulse/10,1/(10*max(1,abs(df[1])))));assert sol.success; C=T.from_numpy(sol.y[:,-1].reshape(16,16).copy())
  elif solver=='cptp':
   n=math.ceil(pulse/min(step,1/(80*max(1,abs(df[1]),1/pulse))));dt=pulse/n
   for i in range(n):
    H=G.clone()
    for a,b,q in coeff((i+.5)*dt):H+=a*LX[q]+b*LY[q]
    C=T.matrix_exp(H*dt)@C
  else:
   def rhs(tau,V):
    H=G.clone()
    for a,b,q in coeff(tau):H+=a*LX[q]+b*LY[q]
    return H@V
   n=math.ceil(pulse/min(step,1/(400*max(1,abs(df[1]),1/pulse))));dt=pulse/n
   for i in range(n):
    a=i*dt;k1=rhs(a,C);k2=rhs(a+dt/2,C+dt*k1/2);k3=rhs(a+dt/2,C+dt*k2/2);k4=rhs(a+dt,C+dt*k3);C=C+dt*(k1+2*k2+2*k3+k4)/6
  time+=pulse
 if mode=='echo':
  # A degenerate pair gets ONE tone, not two coincident copies.
  targets=[0] if abs(df[1])<1e-8 else [0,1]
  for _ in range(2):free(t/2);driven(targets)
  U=T.matrix_exp(-1j*2*pi*J*t*K(Z,Z)/4)
 else:driven([0]);U=xs[0]
 # Undo bare local carrier evolution, not dipolar or microwave-induced phases.
 R=T.matrix_exp(1j*2*pi*time*sum(df[q]*ns[q] for q in range(2))); C=K(R.conj(),R)@C
 # Post-channel local phase calibration; no additional physical pulse.
 raw=fidelity(C,U); raw_metrics=metrics(C)
 angles,score=optimize_virtual_z(C,U) if virtual_z else ([0.,0.],raw)
 corrected=apply_virtual_z(C,*angles); cal=fidelity(corrected,U)
 assert abs(cal-score)<1e-10 and cal>=raw-1e-10
 out_metrics=metrics(corrected)
 def eigvals(ch):
  a=ch.numpy().reshape(4,4,4,4,order='F').transpose(0,2,1,3).reshape(16,16,order='F')
  return np.linalg.eigvalsh(a)
 spectrum_delta=float(np.max(np.abs(eigvals(C)-eigvals(corrected))))
 assert spectrum_delta<1e-10
 return dict(F_raw=raw,F_avg=cal,vz_rad=angles,duration_us=time,**out_metrics,raw_choi_min=raw_metrics['choi_min'],choi_spectrum_delta=spectrum_delta)

def main():
 nominal=notch(14,12); cases=[('A_no_notch',(0.,0.),False),('B_common_shift',(nominal,nominal),False),('B_differential',(0.,nominal),False),('mixed_axes_no_notch',(0.,0.),True),('mixed_axes_differential',(0.,nominal),True)]
 rows=[]; geometric=[]
 for label,shift,mixed in cases:
  m=build(shifts=shift,mixed=mixed); assert float((m['Hsec']-m['Hsec'].mH).abs().max())<1e-12
  g=abs(m['g']);delta=(m['f'][1]-m['f'][0])+float((m['Hsec'][1,1]-m['Hsec'][2,2]).real)
  geometric.append(dict(case=label,frequencies_MHz=m['f'],gap_MHz=m['f'][1]-m['f'][0],J_kHz=1000*m['J'],exchange_kHz=1000*g,idle_max_swap=4*g*g/(delta*delta+4*g*g) if g else 0))
  for pulse in [.05,.2,.5]:
   for shape in ['rect','cos']:
    for mode in ['single','echo']:
     # exact adaptive solver for broad mixed-orientation spectral separation, torch otherwise
     result=gate(m,pulse,mode,shape,solver='cptp',step=.000125)
     reference=gate(m,pulse,mode,shape,solver='scipy')
     delta=max(abs(result[k]-reference[k]) for k in ['F_raw','F_avg']); assert delta<1e-4,(label,pulse,shape,mode,delta)
     result['adaptive_delta_max']=delta
     assert result['choi_min']>=-1e-10
     rows.append(dict(case=label,pulse_us=pulse,shape=shape,mode=mode,**result))
 # independent integrator checks for different regimes
 checks=[]
 for label,shift,mixed in [cases[0],cases[2],cases[4]]:
  m=build(shifts=shift,mixed=mixed); a=gate(m,.05,'echo','cos',solver='torch',step=.00025); b=gate(m,.05,'echo','cos',solver='scipy'); err=abs(a['F_raw']-b['F_raw']);assert err<2e-7,(label,err);checks.append(dict(case=label,integrator_delta=err))
 assert abs(build()['J']+2*D0/7.5**3)<1e-10
 magic=math.degrees(math.acos(1/math.sqrt(3))); assert abs(build(d=20,theta=magic)['J'])<1e-10
 assert abs(build(shifts=(nominal,nominal))['f'][1]-build(shifts=(nominal,nominal))['f'][0])<1e-9
 # Energy-transfer arithmetic check (not a transport model).
 assert abs(beam_transfer(200)-43.7)<.2
 print(json.dumps(dict(status='MODEL ONLY; conditional formed NV pair; fabrication uncalibrated; projected two-level RWA with thermal noise; midpoint exponential and numerical post-virtual-Z calibration',torch=T.__version__,numpy=np.__version__,beam_keV=200,beam_max_recoil_eV=beam_transfer(200),notch_nominal_shift_MHz=nominal,geometry=geometric,checks=checks,scenarios=rows),indent=2))
if __name__=='__main__':main()
