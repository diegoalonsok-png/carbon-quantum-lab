"""MODEL ONLY. Four projected qubits, coherent ZZ, global multi-tone RWA.
MHz and us. Synthetic equal coupling, line spacing and phases. No T1/T2,
spin-1, hyperfine, charge or calibrated hardware parameters.
"""
import itertools,json
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
D=16; I=np.eye(D,dtype=complex)
BITS=np.array(list(itertools.product([0,1],repeat=4))); Z=(1-2*BITS).T
EDGES=list(itertools.combinations(range(4),2))
SIGNS=np.array([[1,1,1,1],[1,1,-1,-1],[-1,-1,1,-1],[-1,-1,-1,1]])
J=np.array([.055,.003,-.004,.002,.001,-.055]); OFFSET=np.array([.02,-.01,.015,-.02])
X=[]; Y=[]
for q in range(4):
    x=np.zeros((D,D),complex); y=x.copy()
    for b in range(D):
        dest=b^(1<<(3-q)); x[dest,b]=1; y[dest,b]=1j*Z[q,b]
    X.append(x); Y.append(y)
X=np.array(X); Y=np.array(Y)
GLX,GLW=leggauss(64); GN=np.dot(GLW,np.exp(-.5*(GLX/(2*.18))**2))/2

def envelope(s,shape):
    if shape=='rectangular': return 1.
    if shape=='gaussian': return np.exp(-.5*((s-.5)/.18)**2)/GN
    if shape=='raised_cosine': return 1-np.cos(2*np.pi*s)
    raise ValueError(shape)

def propagate(spacing=20.,pulse=.05,shape='rectangular',global_drive=True,rtol=2e-9,atol=2e-11):
    assert pulse>0 and spacing>0
    freqs=np.arange(4)*spacing
    h=np.pi*(sum(J[k]*Z[a]*Z[b]/2 for k,(a,b) in enumerate(EDGES))+OFFSET@Z)
    t=1/(2*abs(J[0])); target=np.exp(-1j*np.pi*J[0]*Z[0]*Z[1]*t/2)
    free=np.exp(-1j*h*t/4); U=I.copy(); absolute=0.; nfev=0
    for n in range(4):
        U=free[:,None]*U; absolute+=t/4
        flip=np.where(SIGNS[n]!=SIGNS[(n+1)%4])[0]; delta=freqs[:,None]-freqs[flip][None,:]
        def rhs(s,v):
            a=(np.exp(2j*np.pi*delta*(absolute+s*pulse)).sum(axis=1) if global_drive else np.isin(np.arange(4),flip).astype(float))
            H=np.diag(h*pulse)+np.pi/2*envelope(s,shape)*(np.einsum('q,qij->ij',a.real,X)+np.einsum('q,qij->ij',a.imag,Y))
            return (-1j*H@v.reshape(D,D)).ravel()
        sol=solve_ivp(rhs,(0.,1.),U.ravel(),method='DOP853',rtol=rtol,atol=atol,max_step=min(.2,1/(8*max(1.,3*spacing*pulse))))
        assert sol.success
        U=sol.y[:,-1].reshape(D,D); nfev+=sol.nfev; absolute+=pulse
    err=float(np.max(np.abs(U.conj().T@U-I))); f=float((abs(np.vdot(target,np.diag(U)))**2+D)/(D*(D+1)))
    assert err<2e-7 and -1e-9<=f<=1+2e-7
    return dict(F_avg=f,unitarity_error=err,total_us=absolute,rhs_evaluations=nfev)

def single_spin_check():
    delta=20.; tau=.05; omega=1/(2*tau)
    expected=omega**2/(omega**2+delta**2)*np.sin(np.pi*tau*np.hypot(omega,delta))**2
    x=np.array([[0,1],[1,0]],complex); y=np.array([[0,-1j],[1j,0]],complex)
    def rhs(t,v): return -1j*np.pi*omega*(np.cos(2*np.pi*delta*t)*x+np.sin(2*np.pi*delta*t)*y)@v
    s=solve_ivp(rhs,(0,tau),np.array([1.,0.],complex),method='DOP853',rtol=1e-12,atol=1e-14)
    actual=abs(s.y[1,-1])**2; assert abs(expected-actual)<1e-10
    return dict(analytic_probability=float(expected),ode_probability=float(actual))

def main():
    shapes=['rectangular','gaussian','raised_cosine']
    for shape in shapes: assert abs(np.dot(GLW,[envelope(s,shape) for s in (GLX+1)/2])/2-1)<1e-12
    assert np.all((SIGNS.T@SIGNS)[np.triu_indices(4,1)]==[4,0,0,0,0,0])
    single=single_spin_check(); ref=propagate(global_drive=False)
    assert abs(ref['F_avg']-.9998121938409208)<1e-7
    rows=[]
    for pulse in [.05,.2]:
        for shape in shapes:
            rows.append(dict(pulse_us=pulse,shape=shape,spacing_MHz=None,global_drive=False,**propagate(pulse=pulse,shape=shape,global_drive=False)))
            for spacing in [5.,20.,50.,100.]:
                result=propagate(pulse=pulse,shape=shape,spacing=spacing)
                tight=propagate(pulse=pulse,shape=shape,spacing=spacing,rtol=2e-11,atol=2e-13)
                diff=abs(result['F_avg']-tight['F_avg']); assert diff<2e-7
                rows.append(dict(pulse_us=pulse,shape=shape,spacing_MHz=spacing,global_drive=True,**tight,convergence_delta_F=diff))
    print(json.dumps(dict(status='MODEL ONLY; coherent projected ZZ, global equal-coupling multi-tone RWA, synthetic spacing and fixed phase schedule',numpy=np.__version__,scipy=scipy.__version__,J_kHz=(J*1000).tolist(),static_offsets_kHz=(OFFSET*1000).tolist(),checks=['unit-area envelopes','echo signs','analytic off-resonant Rabi','ideal selective PR50 regression','unitarity and fidelity bounds','ODE convergence all global-drive cases'],single_spin_benchmark=single,scenarios=rows),indent=2))
if __name__=='__main__': main()
