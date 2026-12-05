"""MODEL ONLY: effective two spin qubits plus a charge-erasure flag per NV.
MHz, us, rates 1/us. No measured parameters; not full spin-1/SCC model.
Recombination resets spin to equal incoherent mixture.
"""
import json, numpy as np, scipy
from scipy.linalg import expm
I=np.eye(3); Z=np.diag([1.,-1.,0.]); X=np.array([[0,1,0],[1,0,0],[0,0,0.]])
K=np.kron; d=9; I9=np.eye(d); zz=K(Z,Z); xx=K(X,I)+K(I,X)
P=np.eye(9)[:,[0,1,3,4]]; V=K(P.conj(),P); tr=I9.reshape(-1,order='F')
J=.055; t=1/(2*J); H0=2*np.pi*J*zz/4
ideal=expm(-1j*(P.T@H0@P)*t); U=K(ideal.conj(),ideal)
def jump(i,j):
    a=np.zeros((3,3)); a[i,j]=1; return a
def D(a):
    b=a.conj().T@a;return K(a.conj(),a)-.5*(K(I9,b)+K(b.T,I9))
def L(H,T2,T1,ki,kr):
    g=1/T2-1/(2*T1); assert g>=0
    ops=[(Z,g/2),(jump(0,1),1/T1),(jump(2,0),ki),(jump(2,1),ki),(jump(0,2),kr/2),(jump(1,2),kr/2)]
    return -1j*(K(I9,H)-K(H.T,I9))+sum(rate*(D(K(a,I))+D(K(I,a))) for a,rate in ops if rate)
def run(T2=650,T1=5000,ki=0,kr=0,offset=0,pulse=0):
    h=H0+np.pi*offset*(K(Z,I)+K(I,Z))
    l=L(h,T2,T1,ki,kr)
    if pulse:
        # Two simultaneous rectangular pi pulses; interactions remain active.
        a=expm(l*t/2); b=expm(L(h+np.pi*xx/(2*pulse),T2,T1,ki,kr)*pulse)
        C=b@a@b@a
    else:C=expm(l*t)
    err=float(np.max(np.abs(tr@C-tr)));assert err<1e-9
    M=V.conj().T@C@V
    v=np.eye(4).reshape(-1,order='F'); surv=float(np.real(v@M@v)/4)
    F=float((np.trace(U.conj().T@M).real+4*surv)/20)
    assert -1e-10<=F<=surv+1e-10<=1+1e-9
    return dict(F_unconditional=F,mean_survival=surv,trace_error=err,total_us=t+2*pulse)
def main():
    assert abs(run(1e20,1e20)['F_unconditional']-1)<1e-10
    k=.001;r=.01; S=run(1e20,1e20,k,r)['mean_survival']; exact=(r/(r+k)+k/(r+k)*np.exp(-(r+k)*t))**2
    assert abs(S-exact)<1e-10
    rows=[]
    for T2,ki,kr in [(100,0,0),(650,0,0),(650,.001,.01),(650,.01,.1)]:
        for offset in [0,.02]:
            for pulse in [0,.05,.2]:
                rows.append(dict(T2_us=T2,T1_us=5000,ionization_per_us=ki,recombination_per_us=kr,common_static_offset_kHz=offset*1000,pulse_us=pulse,**run(T2,5000,ki,kr,offset,pulse)))
    print(json.dumps(dict(status='MODEL; effective spin and charge flags, hypothetical rates, rectangular simultaneous pulses, not full physical NV model',numpy=np.__version__,scipy=scipy.__version__,J_kHz=55,free_evolution_us=t,checks=['noiseless gate','analytic charge survival','trace preservation and fidelity bounds'],scenarios=rows),indent=2))
if __name__=='__main__':main()
