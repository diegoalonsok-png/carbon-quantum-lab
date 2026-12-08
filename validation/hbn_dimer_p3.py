"""HBN-P3: conditional finite-pulse coherent echo and P2 Lindblad cross-check.
No device parameters measured. Frequencies in MHz, times in microseconds.
Echo simulation separate from dissipative P2; do not multiply fidelities.
"""
import numpy as np
from scipy.linalg import expm
from hbn_dimer_p2 import simulate, dipolar
I=np.eye(2); X=np.array([[0.,1.],[1.,0.]]); Y=np.array([[0.,-1j],[1j,0.]]); Z=np.diag([1.,-1.]); K=np.kron
XX,YY,ZZ=K(X,X),K(Y,Y),K(Z,Z)
ZI,IZ=K(Z,I),K(I,Z); XI,IX=K(X,I),K(I,X)
def fav(U,V): return (abs(np.trace(U.conj().T@V))**2+4)/20

def echo(r=3,beta=90,offsets=(0,0),rabi=20,flipflop=0.,split=0.):
    """Two global X pi pulses in symmetric sequence. Assumed independently resonant drives.
    split and offsets are residual static offsets in common frame; flipflop is a hypothetical residual XX+YY coefficient.
    A large actual spectral separation requires a time-dependent two-tone model, not included.
    """
    j=dipolar(r,beta)/1e6
    if abs(j)<1e-12: raise ValueError('zero coupling')
    t=1/(2*abs(j)); H0=2*np.pi*(j*ZZ/4+((offsets[0]+split/2)*ZI+(offsets[1]-split/2)*IZ)/2+flipflop*(XX+YY)/4)
    U=expm(-1j*2*np.pi*j*ZZ/4*t)
    bare=expm(-1j*H0*t)
    F=expm(-1j*H0*t/4); M=expm(-1j*H0*t/2)
    P=K(X,X)
    ideal=F@P@M@P@F
    tp=1/(2*rabi); free=t-2*tp
    if free<0: return fav(U,bare),fav(U,ideal),None
    F=expm(-1j*H0*free/4); M=expm(-1j*H0*free/2)
    P=expm(-1j*(H0+2*np.pi*rabi*(XI+IX)/2)*tp)
    finite=F@P@M@P@F
    return fav(U,bare),fav(U,ideal),fav(U,finite)

if __name__=='__main__':
    print('P2 full relaxation vs Meta pure dephasing proxy; inconsistent T2 explicitly excluded')
    for r in (3,5,7,10):
        for t1,t2 in ((18,36),(100,38)):
            t,f,a=simulate(r,90,t1,t2); meta=((1+np.exp(-t/t2))/2)**2
            print(r,t1,t2,round(100*meta,5),round(100*f,5),round(100*a,5))
    print('echo: coherent errors only; offsets +0.5,-0.5 MHz; residual flipflop=0')
    for r in (3,5,7,10):
        for R in (5,20,100): print(r,R,echo(r,90,(.5,-.5),R))
    print('echo residual flipflop sensitivity at 3 nm, 20 MHz drive')
    for x in (0,.05,.2): print(x,echo(3,90,(.5,-.5),20,x))
    assert np.isclose(echo(3,90,(.5,-.5),20)[1],1)
    assert np.isclose(echo(5,90,(.1,.2),100)[1],1)
    assert echo(3,90,(.5,-.5),100)[2]>echo(3,90,(.5,-.5),20)[2]
    assert np.isclose(echo(3,90,(0,0),20)[0],1)
    assert echo(3,90,(.5,-.5),2)[2] is None
    print('5 echo checks passed')
