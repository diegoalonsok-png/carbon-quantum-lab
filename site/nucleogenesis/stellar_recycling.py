#!/usr/bin/env python3
"""CQL stellar recycling v0.1: illustrative Markov tracer, NOT stellar yields.
States are composition labels of conserved baryonic tracer mass, not intact atoms.
No isotope reaction network, elapsed times, IMF, or fitted astrophysical rates.
Python 3.9+; standard library only.
"""
import argparse
import csv
import math
from pathlib import Path

STATES = ('H', 'He', 'C', 'O', 'Fe', 'U')
# Row stochastic, arbitrary teaching probabilities, not laboratory measurements.
K = ((.25,.55,.10,.05,.04,.01),
     (0,.45,.35,.12,.07,.01),
     (0,0,.45,.35,.18,.02),
     (0,0,0,.65,.32,.03),
     (0,0,0,0,.97,.03),
     (0,0,0,0,0,1))


def advance(v, q, kernel=K):
    return [(1-q)*v[j]+q*sum(v[i]*kernel[i][j] for i in range(len(v)))
            for j in range(len(v))]


def simulate(mu, q, kernel=K, tol=1e-13):
    if not (math.isfinite(mu) and 0 <= mu <= 50 and 0 <= q <= 1):
        raise ValueError('Require 0 <= mean visits <= 50 and 0 <= q <= 1')
    if len(kernel)!=len(STATES) or any(len(r)!=len(STATES) or any(x<0 or not math.isfinite(x) for x in r) or abs(sum(r)-1)>1e-12 for r in kernel):
        raise ValueError('Kernel must be row stochastic')
    v = [1.0]+[0.0]*(len(STATES)-1)
    w = math.exp(-mu); total = w; k = 0
    joint = [[w*x for x in v]]
    while k < mu or 1-total > tol:
        k += 1
        if k > 500:
            raise ArithmeticError('Poisson convergence failure')
        w *= mu/k
        v = advance(v,q,kernel)
        joint.append([w*x for x in v]); total += w
    marginal = [sum(r[j] for r in joint) for j in range(len(STATES))]
    expected = [sum(k*r[j] for k,r in enumerate(joint))/p if p>0 else None
                for j,p in enumerate(marginal)]
    return joint, marginal, expected, max(0,1-total)


def self_test():
    j,a,m,t=simulate(2,.75); _,b,n,_=simulate(6,.25)
    assert abs(sum(a)-1)<1e-12 and abs(sum(b)-1)<1e-12
    assert all(x>=0 for r in j for x in r)
    assert max(abs(x-y) for x,y in zip(a,b))<1e-11
    assert max(abs((y-x)-4) for x,y in zip(m,n))<1e-9
    assert abs(sum(x*y for x,y in zip(a,m))-2)<1e-10
    assert simulate(0,.5)[1]==[1,0,0,0,0,0]
    assert abs(simulate(4,0)[1][0]-1)<1e-12
    assert t<1e-12
    print('8 checks passed (numerical/model consistency only).')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path('recycling_results'))
    p.add_argument('--mu',type=float,default=2)
    p.add_argument('--q',type=float,default=.75)
    p.add_argument('--self-test',action='store_true')
    args=p.parse_args()
    if args.self_test: self_test()
    scenarios=[('A',args.mu,args.q),('B',6,.25)]
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'summary.csv').open('w',newline='') as f, (args.out/'posterior.csv').open('w',newline='') as g:
        s=csv.writer(f); d=csv.writer(g)
        s.writerow(['scenario','mean_visits','processing_probability','state','tracer_mass_fraction','conditional_mean_visits','omitted_probability_bound'])
        d.writerow(['scenario','state','visits','joint_probability','conditional_probability'])
        for label,mu,q in scenarios:
            joint,abundance,means,tail=simulate(mu,q)
            for i,state in enumerate(STATES):
                s.writerow([label,mu,q,state,abundance[i],means[i],tail])
                for k,r in enumerate(joint):
                    d.writerow([label,state,k,r[i],r[i]/abundance[i] if abundance[i]>0 else ''])
                print(label,state,f'{abundance[i]:.8f}',f'{means[i]:.6f}' if means[i] is not None else 'N/A')
    print('Synthetic tracer experiment only. No inferred cosmic recycling count.')

if __name__=='__main__': main()
