"""GENESIS V50 ideal variational benchmark; synthetic samples only."""
import numpy as np
rng=np.random.default_rng(20261208)
J,h=1.,.7
X=np.array([[0.,1.],[1.,0.]])
Z=np.diag([1.,-1.]); I=np.eye(2)
H=-J*np.kron(Z,Z)-h*(np.kron(X,I)+np.kron(I,X))
Had=np.array([[1,1],[1,-1]])/np.sqrt(2)
CX=np.eye(4)[[0,1,3,2]]
def state(t):
    ry=np.array([[np.cos(t/2),-np.sin(t/2)],[np.sin(t/2),np.cos(t/2)]])
    return CX@np.kron(Had,ry)@np.array([1.,0,0,0])
def estimate(t,n):
    v=state(t)
    z=rng.multinomial(n,abs(v)**2)
    x=rng.multinomial(n,abs(np.kron(Had,Had)@v)**2)
    return -J*(z@np.array([1,-1,-1,1]))/n-h*(x@np.array([2,0,0,-2]))/n
lo,hi=0.,np.pi/2
for i in range(3):
    angles=np.linspace(lo,hi,50)
    estimates=np.array([estimate(t,1000) for t in angles])
    k=int(estimates.argmin()); t=angles[k]
    true=float(state(t)@H@state(t))
    print(f'round {i+1}: theta={t:.6f}, estimated E={estimates[k]:.6f}, exact E at theta={true:.6f}')
    span=(hi-lo)/4
    lo,hi=max(0,t-span),min(np.pi/2,t+span)
exact=float(np.linalg.eigvalsh(H)[0]); t_opt=np.arctan2(2*h,J)
assert np.isclose(state(t_opt)@H@state(t_opt),exact)
validation=estimate(t,100000)
print(f'exact ground={exact:.8f}; optimum angle={t_opt:.8f}; independent final estimate={validation:.8f}; true gap={true-exact:.8f}')
print('Search shots: 300000; independent validation: 200000; no speedup established.')
