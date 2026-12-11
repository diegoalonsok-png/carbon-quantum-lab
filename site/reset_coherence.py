#!/usr/bin/env python3
"""GENESIS EN: independent fresh preparation versus uninterrupted dephasing.
Illustrative pure-dephasing qubit and deterministic iid classical decisions.
No physical measurements, no integrated two-spin or optical readout model.
"""
import math, csv, sys
T2_US=1000.0
WINDOW_US=30.459
P_CORRECT=0.95

def majority(n,p):
    # fair random tie, not an abstention rule
    return sum(math.comb(n,k)*p**k*(1-p)**(n-k)*(1 if 2*k>n else .5 if 2*k==n else 0) for k in range(n+1))

def rows():
    c=math.exp(-WINDOW_US/T2_US)
    for n in range(1,11):
        yield [n,c,math.exp(-n*WINDOW_US/T2_US),majority(n,P_CORRECT)]

if __name__=='__main__':
    data=list(rows())
    assert all(abs(r[1]-data[0][1])<1e-14 for r in data)
    assert all(r[2]<=r[1] for r in data)
    assert abs(data[0][3]-P_CORRECT)<1e-14
    assert data[8][3]>0.9999
    w=csv.writer(sys.stdout,lineterminator='\n');w.writerow(['runs','fresh_terminal_coherence','uninterrupted_coherence_equal_active_time','iid_majority_success_assumed_p95']);w.writerows(data)
