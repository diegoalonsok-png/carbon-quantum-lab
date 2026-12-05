"""MODEL ONLY: four projected qubits, finite rectangular controls and local Lindblad noise.
Units: MHz, microseconds; no charge kinetics, leakage, measured noise or hardware claim.
"""
import itertools, json
import numpy as np
import scipy
from scipy.linalg import expm, eigh
from scipy.sparse import csc_matrix, eye, kron, diags
from scipy.sparse.linalg import expm_multiply
D=16; I=eye(D,format='csc',dtype=complex); ID=np.eye(D); N=D*D
BITS=np.array(list(itertools.product([0,1],repeat=4)))
Z=(1-2*BITS).T; EDGES=list(itertools.combinations(range(4),2))
SIGNS=np.array([[1,1,1,1],[1,1,-1,-1],[-1,-1,1,-1],[-1,-1,-1,1]])
J=np.array([.055,.003,-.004,.002,.001,-.055]); OFFSET=np.array([.02,-.01,.015,-.02])
X=[]; A=[]
for q in range(4):
    x=np.zeros((D,D)); a=x.copy()
    for k,b in enumerate(BITS):
        x[k^(1<<(3-q)),k]=1
        if b[q]: a[k^(1<<(3-q)),k]=1
    X.append(csc_matrix(x)); A.append(csc_matrix(a))
def diss(a):
    b=a.conj().T@a
    return kron(a.conj(),a,format='csc')-.5*(kron(I,b,format='csc')+kron(b.T,I,format='csc'))
DZ=sum(diss(diags(z.astype(float),format='csc')) for z in Z); DA=sum(diss(a) for a in A)
def liouville(h):
    return -1j*(kron(I,h,format='csc')-kron(h.T,I,format='csc'))
def simulate(j=J, offset=OFFSET, pulse=.05, err=0., T2=650., T1=5000., echo=True, check_choi=False):
    j=np.asarray(j); offset=np.asarray(offset)
    assert T1>0 and T2>0 and 1/T2>=1/(2*T1) and pulse>=0
    t=1/(2*abs(j[0])); h=np.pi*(sum(j[k]*Z[a]*Z[b]/2 for k,(a,b) in enumerate(EDGES))+offset@Z)
    H=diags(h,format='csc'); L=liouville(H); noise=(1/T2-1/(2*T1))/2*DZ+DA/T1
    target=np.exp(-1j*np.pi*j[0]*Z[0]*Z[1]*t/2)
    ideal=np.kron(target.conj(),target)
    C=np.eye(N,dtype=complex)
    if echo:
        for n in range(4):
            C=expm_multiply((L+noise)*t/4,C)
            flips=np.where(SIGNS[n]!=SIGNS[(n+1)%4])[0]
            drive=sum(X[q] for q in flips)*np.pi*(1+err)/2
            C=expm_multiply((L+noise)*pulse+liouville(drive),C)
    else:
        C=expm_multiply((L+noise)*t,C)
    tr=ID.reshape(-1,order='F'); trace_error=float(np.max(np.abs(tr@C-tr)))
    f=float((np.vdot(ideal,C.diagonal()).real+D)/(D*(D+1)))
    assert trace_error<1e-9 and -1e-9<=f<=1+1e-9
    out=dict(F_avg=f,trace_error=trace_error,total_us=t+(4*pulse if echo else 0))
    if check_choi:
        choi=C.reshape(D,D,D,D,order='F').transpose(0,2,1,3).reshape(N,N,order='F')
        assert np.max(np.abs(choi-choi.conj().T))<1e-9
        ev=float(np.linalg.eigvalsh(choi).min()); assert ev>=-1e-9
        out['choi_min_eigenvalue']=ev
    return out

def main():
    inf=1e25; clean=np.array([.055,0,0,0,0,0]); t=1/(2*.055)
    assert abs(simulate(clean,np.zeros(4),0,T1=inf,T2=inf,echo=False)['F_avg']-1)<1e-10
    assert abs(simulate(pulse=0,T1=inf,T2=inf)['F_avg']-1)<1e-10
    expected=(D*((1+np.exp(-t/100))/2)**4+1)/(D+1)
    assert abs(simulate(clean,np.zeros(4),0,T1=inf,T2=100,echo=False)['F_avg']-expected)<1e-10
    # Independent coherent regression against archived PR 50.
    assert abs(simulate(pulse=.05,T1=inf,T2=inf)['F_avg']-.9998121938409208)<1e-9
    rows=[]
    for T2 in [100.,300.,650.]:
        for pulse,err,echo in [(0.,0.,False),(.05,0.,True),(.05,.01,True),(.05,.03,True),(.2,0.,True)]:
            rows.append(dict(T2_us=T2,T1_us=5000.,pulse_us=pulse,amplitude_error=err,echo=echo,**simulate(pulse=pulse,err=err,T2=T2,echo=echo,check_choi=True)))
    print(json.dumps(dict(status='MODEL ONLY; synthetic ZZ and local Markovian noise; no charge/leakage or experimental validation',numpy=np.__version__,scipy=scipy.__version__,edges=EDGES,J_kHz=(J*1000).tolist(),offset_kHz=(OFFSET*1000).tolist(),checks=['isolated noiseless target','ideal instantaneous echo','analytic independent dephasing','coherent PR50 regression','trace preservation and Choi positivity for all 15 scenarios'],scenarios=rows),indent=2))
if __name__=='__main__': main()
