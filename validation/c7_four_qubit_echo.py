"""MODEL: projected four-electron-qubit ZZ dynamics, not full spin-1 dynamics.
MHz, microseconds, nm. Instantaneous ideal refocusing; assumed Markovian T1/T2.
Run: OPENBLAS_NUM_THREADS=1 python c7_four_qubit_echo.py
"""
import json, itertools
import numpy as np
import scipy
from scipy.optimize import differential_evolution
from scipy.sparse import csc_matrix, diags, eye, kron
from scipy.sparse.linalg import expm

D0=52.07
AX=np.array([[1,1,1],[1,-1,-1]],float)/np.sqrt(3)
s=1/np.sqrt(2)
S=np.array([[[0,s,0],[s,0,s],[0,s,0]],[[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]],np.diag([1,0,-1])],complex)
EDGES=list(itertools.combinations(range(4),2)); CROSS=[1,2,3,4]
BITS=np.array(list(itertools.product([0,1],repeat=4)))
Z=1-2*BITS; DIM=16

def moments():
    out=[]
    for n in AX:
        ns=np.einsum('i,ijk->jk',n,S)
        h=2870*ns@ns+28.025*3*np.einsum('i,ijk->jk',AX[0],S)
        _,v=np.linalg.eigh(h)
        out.append(np.array([np.vdot(v[:,1],m@v[:,1]).real-np.vdot(v[:,0],m@v[:,0]).real for m in S]))
    return np.array(out*2)
M=moments()

def couplings(translation):
    r=np.array([[0,0,0],7.5*AX[0],translation,translation+7.5*AX[0]])
    vals=[]
    for i,j in EDGES:
        dr=r[j]-r[i]; d=np.linalg.norm(dr); u=dr/d
        vals.append(D0/d**3*(M[i]@M[j]-3*(M[i]@u)*(M[j]@u)))
    return np.array(vals)

def vector(x,R):
    a,b=x
    return R*np.array([np.sin(a)*np.cos(b),np.sin(a)*np.sin(b),np.cos(a)])

def optimize(R):
    def objective(x): return np.max(np.abs(couplings(vector(x,R))[CROSS]))
    sol=differential_evolution(objective,[(0,np.pi),(0,2*np.pi)],seed=20261205,popsize=20,maxiter=350,tol=1e-9,polish=True)
    v=vector(sol.x,R); j=couplings(v)
    rng=np.random.default_rng(20261205)
    # Translation error only; NOT per-defect placement uncertainty or yield.
    sample=np.array([np.max(np.abs(couplings(v+delta)[CROSS])) for delta in rng.normal(0,1,(2000,3))])*1000
    return dict(translation_nm=v.tolist(),J_kHz=(1000*j).tolist(),max_cross_kHz=float(1000*objective(sol.x)),translation_error_sigma_nm=1,median_max_cross_kHz=float(np.median(sample)),p95_max_cross_kHz=float(np.quantile(sample,.95)),fraction_all_cross_lt_1kHz=float(np.mean(sample<1)))

def jump(i,sign):
    # In toggling frame a pi pulse swaps downward and upward relaxation.
    mat=np.zeros((DIM,DIM))
    for k,b in enumerate(BITS):
        if b[i]==(1 if sign==1 else 0):
            dest=b.copy(); dest[i]=1-dest[i]; l=int(''.join(map(str,dest)),2); mat[l,k]=1
    return csc_matrix(mat)

def dissipator(a):
    b=a.T@a; I=eye(DIM,format='csc'); return kron(a,a,format='csc')-.5*(kron(I,b,format='csc')+kron(b.T,I,format='csc'))
DISS={(i,sg):dissipator(jump(i,sg)) for i in range(4) for sg in [-1,1]}

def channel(J,T2,T1,echo,imbalance=0):
    t=1/(2*abs(J[0])); target=2*np.pi*J[0]*Z[:,0]*Z[:,1]/4
    ideal=np.exp(-1j*t*(target[:,None]-target[None,:])).flatten(order='F')
    signs=np.array([[1,1,1,1],[1,1,-1,-1],[-1,-1,1,-1],[-1,-1,-1,1]]) if echo else np.ones((1,4),int)
    weights=np.array([.25+imbalance,.25-imbalance,.25,.25]) if echo else np.ones(1)
    gp=1/T2-1/(2*T1); assert gp>=0
    deph= -gp*np.sum(Z[:,None,:]!=Z[None,:,:],axis=2)
    C=eye(DIM**2,format='csc',dtype=complex)
    for sg,w in zip(signs,weights):
        h=sum(2*np.pi*j*sg[i]*sg[k]*Z[:,i]*Z[:,k]/4 for (i,k),j in zip(EDGES,J))
        L=diags((-1j*(h[:,None]-h[None,:])+deph).flatten(order='F'),format='csc')+sum(DISS[i,int(sg[i])]/T1 for i in range(4))
        C=expm(L*t*w)@C
    tr=np.eye(DIM).flatten(order='F'); trace_err=float(np.max(np.abs(tr@C-tr)))
    F=float((np.real(np.vdot(ideal,C.diagonal()))+DIM)/(DIM*(DIM+1)))
    assert trace_err<1e-10 and 0<=F<=1+1e-10
    return dict(F_avg=F,trace_error=trace_err,t_us=t)

def main():
    base=couplings(np.array([20.,0,0])); opt={str(R):optimize(R) for R in [20,25,30,40]}
    test=channel(base,1e20,1e20,True); assert abs(test['F_avg']-1)<1e-10
    # With no spectators' couplings, analytic four-spin dephasing benchmark.
    J=np.zeros(6); J[0]=base[0]; tt=1/(2*abs(J[0])); f=(DIM*((1+np.exp(-tt/100))/2)**4+1)/(DIM+1)
    assert abs(channel(J,100,1e20,False)['F_avg']-f)<1e-10
    cases=[]
    for label,j in [('baseline_20nm',base),('optimized_20nm',np.array(opt['20']['J_kHz'])/1000)]:
        for T2 in [100,300,650]:
            for echo,imb in [(False,0),(True,0),(True,.025)]:
                cases.append(dict(geometry=label,T2_us=T2,T1_us=5000,ideal_echo=echo,segment_weight_imbalance=imb,**channel(j,T2,5000,echo,imb)))
    print(json.dumps(dict(status='MODEL; projected ZZ only, no leakage, exchange, realistic pulse dynamics or charge kinetics',numpy=np.__version__,scipy=scipy.__version__,edges=EDGES,baseline_J_kHz=(base*1000).tolist(),optimization=opt,checks=['ideal echo cancels spectator couplings','analytic independent four-spin pure dephasing','trace preservation'],scenarios=cases),indent=2))
if __name__=='__main__': main()
