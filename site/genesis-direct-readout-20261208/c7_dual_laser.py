"""C7 two-spin readout toy model. Python standard library only.
All parameters are hypothetical, not measured. Symmetric independent readout,
Markov spin flips between reads, and spectator flips during first-bit readout.
No physical laser Hamiltonian, photon statistics or charge dynamics modeled.
"""
import math

def read_curve(p, q, nmax=101):
    # initial bit 0; rows current true bit; column number of reported ones
    a,b=[1.0],[0.0]
    result={}
    for n in range(1,nmax+1):
        aa,bb=[0.]*(n+1),[0.]*(n+1)
        for k in range(n):
            aa[k]+=a[k]*p; aa[k+1]+=a[k]*(1-p)
            bb[k]+=b[k]*(1-p); bb[k+1]+=b[k]*p
        if n%2:
            result[n]=sum(aa[:n//2+1])+sum(bb[:n//2+1])
        a=[(1-q)*x+q*y for x,y in zip(aa,bb)]
        b=[q*x+(1-q)*y for x,y in zip(aa,bb)]
        assert abs(sum(a)+sum(b)-1)<1e-10
    return result

def joint(f,n,q_cross):
    # second bit may flip before its own readout, n first-bit optical cycles
    spectator=(1+(1-2*q_cross)**n)/2
    return f*(spectator*f+(1-spectator)*(1-f))

def bell(t,T2,g):
    # phenomenological coherence decay and two-qubit depolarizing channel
    c=math.exp(-t/T2)
    return (1-g)*(1+c)/2+g/4, (1-g)*c, 1-g

if __name__=='__main__':
    scenarios=[(.60,0.,0.),(.80,0.,0.),(.80,1e-4,1e-5),(.80,1e-3,1e-4),(.90,1e-5,1e-6),(.90,1e-4,1e-5)]
    print('p,q,q_cross,F2@33,best_n<=101,best_F2,first_n>=.999')
    for p,q,c in scenarios:
        r={n:joint(f,n,c) for n,f in read_curve(p,q).items()}
        best=max(r,key=r.get); first=next((n for n in r if r[n]>=.999),None)
        print(f'{p},{q},{c},{r[33]:.8f},{best},{r[best]:.8f},{first}')
    print('Bell F, XX, ZZ for t=100us,T2=10ms,g=.002:',bell(100e-6,.01,.002))
    assert abs(read_curve(.8,0,3)[3]-(.8**3+3*.8**2*.2))<1e-12
    assert abs(read_curve(.5,0,9)[9]-.5)<1e-12
    assert joint(1,1,0)==1
    assert bell(0,1,0)==(1,1,1)
    print('4 sanity tests PASS')
