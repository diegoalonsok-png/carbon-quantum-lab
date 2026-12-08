"""C7 R56: exact finite adaptive readout + effective three-spin circuit. MODEL ONLY.
All numbers are assumed; no laser dynamics, pulse compilation or hardware data.
Requires numpy. Python 3 genesis_r56_integral.py
"""
import numpy as np
from math import exp, sqrt


def adaptive(p,q,threshold,cap=15):
    # w[initial bit,current bit]: joint likelihood, equal prior on initial bit.
    # After each report, stop if posterior certainty meets threshold, else flip.
    stats=np.zeros((cap+1,3)) # correct, wrong, rejected
    def walk(w,n):
        for y in (0,1):
            v=w*np.array([p if y==0 else 1-p,p if y==1 else 1-p])
            z=v.sum(axis=1); mass=z.sum()
            if not mass: continue
            if max(z)>=threshold*mass:
                stats[n,0]+=max(z); stats[n,1]+=min(z)
            elif n==cap: stats[n,2]+=mass
            else: walk(v@np.array([[1-q,q],[q,1-q]]),n+1)
    walk(np.eye(2)/2,1)
    assert abs(stats.sum()-1)<1e-10
    return stats


def joint_read(p,q,c,threshold,cap=15):
    a=adaptive(p,q,threshold,cap)
    s=(1+(1-2*c)**np.arange(cap+1))/2
    # spectator flips during first measurement; second policy remains symmetric.
    correct=(a[:,0]*(s*a[:,0].sum()+(1-s)*a[:,1].sum())).sum()
    accept=(a[:,:2].sum())**2
    return correct,accept,2*np.arange(cap+1)@a.sum(axis=1)


def cnot(c,t):
    u=np.zeros((8,8))
    for i in range(8):
        b=[(i>>2)&1,(i>>1)&1,i&1]; b[t]^=b[c]
        u[4*b[0]+2*b[1]+b[2],i]=1
    return u


def bell(init,g1,g2,t,T2):
    # independent initial bit error; effective global depolarization after each gate
    rho=np.diag([np.prod([1-init if not ((i>>k)&1) else init for k in range(3)]) for i in range(8)])
    h=np.array([[1,1],[1,-1]])/sqrt(2)
    for u,g in [(np.kron(h,np.eye(4)),g1),(cnot(0,2),g2),(cnot(2,1),g2),(cnot(0,2),g2)]:
        rho=(1-g)*(u@rho@u.T)+g*np.eye(8)/8
    r=np.trace(rho.reshape(4,2,4,2),axis1=1,axis2=3)
    r[0,3]*=exp(-t/T2); r[3,0]*=exp(-t/T2)
    # same dephasing factor on all other off-diagonals: physical phase-damping channel
    for i in range(4):
        for j in range(4):
            if i!=j and (i,j) not in [(0,3),(3,0)]: r[i,j]*=exp(-t/T2)
    target=np.array([1,0,0,1])/sqrt(2)
    assert np.isclose(np.trace(r),1) and np.linalg.eigvalsh(r).min()>-1e-12
    return float(target@r@target)


def report():
    print('case F_Bell read_correct read_accept F_read_cond mean_reads union_bound_cond all50_read_correct')
    for name,init,g1,g2,t,T2,p,q,c in [
        ('baseline',.001,.0005,.0005,100e-6,.01,.9885186956,1e-5,1e-6),
        ('target',.00005,.00005,.0001,50e-6,.1,.9885186956,1e-6,1e-7),
        ('stress',.00005,.00005,.0001,50e-6,.1,.90,1e-4,1e-5)]:
        f=bell(init,g1,g2,t,T2); r,a,n=joint_read(p,q,c,.99998)
        # conservative additive error budget (not process fidelity); read error uniform by symmetry
        print(name,*(f'{x:.9f}' for x in (f,r,a,r/a,n,max(0,f+r/a-1),r**50)))
    assert abs(bell(0,0,0,0,1)-1)<1e-12
    assert bell(.001,.001,.001,0,1)<1
    assert np.isclose(adaptive(.5,0,.99,5)[:,2].sum(),1)
    a=adaptive(.9,0,.8,5); assert np.isclose(a[1,0],.9)
    r,a,n=joint_read(.99,0,0,.98,5); assert np.isclose(r,.99**2) and np.isclose(a,1) and np.isclose(n,2)
    print('5 tests PASS')

if __name__=='__main__': report()
