"""GENESIS R56 candidate: effective circuit and photon/readout budget, MODEL ONLY.
All rates, fidelities and times below are illustrative, not Carbon measurements.
No laser dynamics or calibrated hyperfine Hamiltonian; Python 3 + numpy.
"""
import math
import numpy as np
from c7_dual_laser import read_curve, joint

def poisson(mu, k):
    return math.exp(-mu)*mu**k/math.factorial(k)

def optical(mu_b, mu_d, conversion, mapping):
    # Symmetric conversion and mapping errors; equal priors, optimal count decision.
    a=np.array([poisson(mu_b,k) for k in range(100)])
    b=np.array([poisson(mu_d,k) for k in range(100)])
    assert abs(a.sum()-1)<1e-10 and abs(b.sum()-1)<1e-10
    p=.5+.25*abs(a-b).sum()*(2*conversion-1)*(2*mapping-1)
    return float(p)

def cnot(control,target):
    u=np.zeros((8,8))
    for i in range(8):
        b=[(i>>2)&1,(i>>1)&1,i&1]
        b[target]^=b[control]
        u[4*b[0]+2*b[1]+b[2],i]=1
    return u

def bell_circuit(t,T2,g):
    # Order Q1,Q2,NV. Effective ancilla-mediated CNOT, not a pulse compilation.
    h=np.array([[1,1],[1,-1]])/math.sqrt(2)
    v=np.eye(8)[:,0]
    v=np.kron(h,np.eye(4))@v
    for c,d in [(0,2),(2,1),(0,2)]: v=cnot(c,d)@v
    assert np.allclose(v.reshape(4,2)[:,1],0)
    r=v.reshape(4,2)@v.reshape(4,2).T
    r[0,3]*=math.exp(-t/T2); r[3,0]*=math.exp(-t/T2)
    r=(1-g)*r+g*np.eye(4)/4
    target=np.array([1,0,0,1])/math.sqrt(2)
    assert np.isclose(np.trace(r),1) and np.linalg.eigvalsh(r).min()>-1e-12
    return float(target@r@target),float(np.trace(r@np.kron([[0,1],[1,0]],[[0,1],[1,0]]))),float(np.trace(r@np.diag([1,-1,-1,1])))

def sweep(p,q,c,read_us):
    f={n:joint(v,n,c) for n,v in read_curve(p,q,101).items()}
    n=max(f,key=f.get)
    return n,f[n],100+2*n*read_us,f[n]**50

if __name__=='__main__':
    # Conventional fluorescence: illustrative 200 kcps x 250 ns, 30% contrast.
    direct=optical(.05,.035,1,1)
    # SCC counts include background; parameters are targets, not empirical data.
    scc=optical(6,.3,.90,.99)
    high=optical(12,.15,.99,.999)
    print('p_direct,p_SCC,p_optimistic',direct,scc,high)
    print('scenario,n_per_bit,F_read,cycle_us,F_all50_read_independent')
    for name,p,q,c,us in [('direct',direct,1e-4,1e-5,20),('SCC',scc,1e-4,1e-5,3000),('SCC_low_flip',scc,1e-5,1e-6,3000),('SCC_optimistic',high,1e-5,1e-6,3000)]:
        print(name,*sweep(p,q,c,us))
    print('Bell F,XX,ZZ',bell_circuit(100e-6,.01,.002))
    print('Per-node readout required for all 50 >= .999:',.999**(1/50))
    print('Shared equal-brightness detector: P(01)=P(10); uniform four-state accuracy <= .75 even with noiseless total count.')
    assert abs(optical(1,1,1,1)-.5)<1e-12
    assert abs(optical(6,.3,.5,1)-.5)<1e-12
    assert abs(bell_circuit(0,1,0)[0]-1)<1e-12
    assert sweep(.9,0,0,1)[1]>.99999
    assert sweep(.9,1e-3,1e-4,1)[1]<sweep(.9,0,0,1)[1]
    print('5 additional sanity checks PASS')
