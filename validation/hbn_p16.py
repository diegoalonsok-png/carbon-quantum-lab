"""P16: exact classical distribution of Pauli errors in 3-spin phase repetition code.
One logical qubit. Ideal syndrome extraction except independent classical readout flips.
Final ideal syndrome correction and decoding; no gate timing, optical reset or hardware validation.
"""
import itertools, csv
import numpy as np
from pathlib import Path

def syndrome(e):
    return ((e>>2&1)^(e>>1&1), (e>>1&1)^(e&1))
DEC={syndrome(e):e for e in (0,4,2,1)}
def transition(p,s):
    M=np.zeros((8,8))
    for e,k,m in itertools.product(range(8),range(8),range(4)):
        w=k.bit_count(); a=m.bit_count()
        prob=p**w*(1-p)**(3-w)*s**a*(1-s)**(2-a)
        x=e^k; u,v=syndrome(x)
        r=x^DEC[(u^(m>>1&1),v^(m&1))]
        M[r,e]+=prob
    assert np.allclose(M.sum(0),1)
    return M

def result(p,q,s,n):
    M=transition(p,s)
    v=np.linalg.matrix_power(M,n)[:,0]
    # Ideal final syndrome correction, then decoding.
    L=sum(v[e] for e in range(8) if (e^DEC[syndrome(e)])==7)
    # Independent physical X faults commute with stabilizers and induce logical Z.
    z=(1-(1-2*q)**(3*n))/2
    bare_p=(1-(1-2*p)**n)/2; bare_q=(1-(1-2*q)**n)/2
    return dict(p=p,q=q,syndrome_bit_error=s,cycles=n,logical_phase_error=L,
                logical_other_error=z,Favg_encoded=(1+2*(1-L)*(1-z))/3,
                Favg_bare=(1+2*(1-bare_p)*(1-bare_q))/3)
def main():
    p=.01
    assert abs(result(p,0,0,1)['logical_phase_error']-(3*p*p-2*p**3))<1e-12
    assert all(abs(result(0,0,0,n)['Favg_encoded']-1)<1e-12 for n in (1,100,10000))
    assert abs(result(p,0,0,100)['logical_phase_error']-(1-(1-2*(3*p*p-2*p**3))**100)/2)<1e-12
    rows=[result(p,q,s,n) for q,s,n in itertools.product((0,.0001), (0,.001,.01), (1,10,100,1000,10000))]
    with Path(__file__).with_name('hbn_p16_results.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for r in rows:
        if (r['q'],r['syndrome_bit_error']) in ((0,0),(.0001,.001)): print(r)
if __name__=='__main__':main()
