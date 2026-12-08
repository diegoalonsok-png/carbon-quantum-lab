"""GENESIS R59: exact repeated measurement of one projected bit.
MODEL ONLY; symmetric binary emissions p, independent Markov flip q between reads.
Two-bit model includes spectator flip c=q/10 while first bit is read; assumes
independent, symmetric noise otherwise. No gate errors or measured parameters.
Python standard library. Run: python genesis_r59_readout.py > r59_results.csv
"""
import math, csv, sys

def curve(p,q,nmax=101):
    a,b=[1.],[0.]
    for n in range(1,nmax+1):
        A,B=[0.]*(n+1),[0.]*(n+1)
        for k in range(n):
            A[k]+=a[k]*p; A[k+1]+=a[k]*(1-p)
            B[k]+=b[k]*(1-p); B[k+1]+=b[k]*p
        assert abs(sum(A)+sum(B)-1)<1e-11
        if n%2: yield n,sum(A[:n//2+1])+sum(B[:n//2+1])
        a=[(1-q)*x+q*y for x,y in zip(A,B)]
        b=[q*x+(1-q)*y for x,y in zip(A,B)]

def two(f,n,c):
    s=(1+(1-2*c)**n)/2
    return f*(s*f+(1-s)*(1-f))

def map_curve(p,q,cap=15):
    # Exact likelihood for all binary sequences; infer initial projected bit.
    # Equal priors, no rejection. Time order is used by the MAP decoder.
    sums=[0.]*(cap+1)
    def walk(a,b,c,d,n):
        for y in (0,1):
            e=p if y==0 else 1-p
            A,B,C,D=a*e,b*(1-e),c*e,d*(1-e)
            sums[n]+=max(A+B,C+D)
            if n<cap:
                walk((1-q)*A+q*B,q*A+(1-q)*B,(1-q)*C+q*D,q*C+(1-q)*D,n+1)
    walk(.5,0,0,.5,1)
    return sums

def main():
    assert abs(dict(curve(.8,0,3))[3]-.896)<1e-12
    assert abs(dict(curve(.5,0,9))[9]-.5)<1e-12
    assert abs(dict(curve(.9,.5,9))[9]-.9)>0 # majority loses information
    assert abs(map_curve(.9,.5,9)[9]-.9)<1e-12 # MAP retains first read
    assert abs(two(1,1,0)-1)<1e-12
    w=csv.writer(sys.stdout);w.writerow(['p','q','reads_per_bit','single_majority','joint_majority','all50_majority','single_MAP','joint_MAP','all50_MAP'])
    for p in [.8,.9,.988518695609065]:
        for q in [0,1e-6,1e-5,1e-4,1e-3]:
            m=map_curve(p,q)
            for n,f in curve(p,q):
                j=two(f,n,q/10); k=two(m[n],n,q/10) if n<=15 else None
                if k is not None: assert m[n]+1e-11>=f
                w.writerow([p,q,n,f,j,j**50,m[n] if n<=15 else '',k if k is not None else '',k**50 if k is not None else ''])
if __name__=='__main__':main()
