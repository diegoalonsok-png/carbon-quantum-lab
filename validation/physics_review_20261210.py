#!/usr/bin/env python3
"""Final recalculation, 10 December 2026. MODEL ONLY; supersedes the gate and yield sections of
physics_review_20261209.py. (a) CZ gate with a simultaneous echo made of finite two-tone pulses on two
spin-1 NV centres, with and without nitrogen-15 polarisation; (b) number of implanted molecules for five
usable pairs; (c) repetitions for 99.99 % confidence in a machine of independent two-qubit modules.
Run: python3 validation/physics_review_20261210.py  (NumPy, SciPy; about 30 s)"""
import json
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import minimize
from scipy.stats import binom

s = 1/np.sqrt(2)
S = [np.array([[0,s,0],[s,0,s],[0,s,0]],complex), np.array([[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]]), np.diag([1.,0,-1]).astype(complex)]
AX = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3); BMW = np.array([1,-1,0])/np.sqrt(2); D0 = 52.04; J = .06619
def dot(n): return sum(n[k]*S[k] for k in range(3))
def levels(n, B):
    ns = dot(n); e, v = np.linalg.eigh(2870*ns@ns+28.025*dot(B)); m = v.conj().T@dot(BMW)@v
    return e-e[0], m, [(v[:, i].conj()@ns@v[:, i]).real for i in range(3)], v
E = [levels(AX[0], 2.5*AX[0]), levels(AX[1], 2.5*AX[0])]

def pulse(q, Om, det):
    """pi pulse on NV q; both tones are always on. det: shift (MHz) of the logical transition."""
    e, m, sz, _ = E[q]; f = [E[0][0][1], E[1][0][1]]; amp = [Om/abs(E[k][1][0, 1]) for k in (0, 1)]
    T = .5/Om; n = int(np.ceil(T*4000)); dt = T/n; U = np.eye(3, dtype=complex); d = np.diag([0, det, det*sz[2]/sz[1]]).astype(complex)
    for i in range(n):
        t = (i+.5)*dt; W = np.zeros((3, 3), complex)
        for k in (0, 1):
            for b in (1, 2): W[0, b] += amp[k]/2*m[0, b]*np.exp(2j*np.pi*(f[k]-e[b])*t)
        w, v = np.linalg.eigh(d+W+W.conj().T); U = (v*np.exp(-2j*np.pi*w*dt))@v.conj().T@U
    return U

def gate(Om, sigma, hyper, nodes=5):
    t = 1/(2*J); x, w = hermgauss(nodes); w = w/np.sqrt(np.pi); comp = [0, 1, 3, 4]; Us = []; Ws = []
    ideal = np.diag(np.exp(-1j*np.pi/4*np.array([1, -1, -1, 1])))
    for h1 in hyper:
        for h2 in hyper:
            P1 = [pulse(0, Om, h1+np.sqrt(2)*sigma*a) for a in x]; P2 = [pulse(1, Om, h2+np.sqrt(2)*sigma*a) for a in x]
            for i, a in enumerate(x):
                for k, b in enumerate(x):
                    d1 = h1+np.sqrt(2)*sigma*a; d2 = h2+np.sqrt(2)*sigma*b; P = np.kron(P1[i], P2[k])
                    g = [d1*(p == 1)+d2*(q == 1)+(J/4*(1 if p == q else -1) if p < 2 and q < 2 else 0) for p in range(3) for q in range(3)]
                    fr = np.diag(np.exp(-2j*np.pi*np.array(g)*t/2)); Us.append((P@fr@P@fr)[np.ix_(comp, comp)]); Ws.append(w[i]*w[k]/len(hyper)**2)
    Us = np.array(Us); Ws = np.array(Ws)
    def z(a, b): return np.kron(np.diag(np.exp([-1j*a, 1j*a])), np.diag(np.exp([-1j*b, 1j*b])))
    def f(p):
        M = ideal.conj().T@z(p[0], p[1])@Us@z(p[2], p[3]); return -float(np.sum(Ws*(abs(np.trace(M, axis1=1, axis2=2))**2+np.sum(abs(Us)**2, axis=(1, 2))))/20)
    return -min(minimize(f, x0, method='Nelder-Mead', options=dict(maxiter=800)).fun for x0 in ([0,0,0,0],[.8,.8,0,0],[1.5,0,0,0],[0,1.5,0,0]))

def dephase(T2): c = np.exp(-1/(2*J)/T2); return (4*((1+c)/2)**2+1)/5   # exponential T2 on both spins

def molecules():
    """Fraction of N2 molecules whose two NV centres have different axes and |J| >= 45 kHz, then sites for P(>=5) = 0.9."""
    rng = np.random.default_rng(3); N = 400000; out = {}
    mo = np.array([[(lambda v: np.array([(v[:, 1].conj()@o@v[:, 1]-v[:, 0].conj()@o@v[:, 0]).real for o in S]))(levels(AX[b], 2.5*AX[a])[3]) for b in range(4)] for a in range(4)])
    for sd in (2.5, 3.5, 5.):
        r = rng.normal(0, sd*np.sqrt(2), (N, 3)); d = np.linalg.norm(r, axis=1); u = r/d[:, None]; i = rng.integers(0, 4, N); k = rng.integers(0, 4, N)
        A = mo[i, i]; C = mo[i, k]; Jk = abs(D0/d**3*((A*C).sum(1)-3*(A*u).sum(1)*(C*u).sum(1)))*1e3; fr = float(np.mean((i != k)&(d > 2)&(Jk >= 45)))
        row = dict(median_separation_nm=float(np.median(d)), usable_fraction_of_pairs=fr)
        for Y in (.001, .01, .04):
            lo, hi = 5, 10**6
            while lo < hi:
                m = (lo+hi)//2
                if binom.sf(4, m, Y*fr) >= .9: hi = m
                else: lo = m+1
            row[f'molecules_at_pair_yield_{Y:g}'] = lo
        out[f'straggle_{sd}_nm'] = row
    return out

def confusion(c, q=.02, eps=.03):
    p0, p1 = .5+c/2, .5-c/2; M = np.array([[p0, 1-p0], [p1, 1-p1]])
    R = np.array([[M[x//2, y//2]*((1-q)*M[x%2, y%2]+q*M[1-x%2, y%2]) for y in range(4)] for x in range(4)]); K = ((1-eps)*np.eye(4)+eps/4)@R
    return K/K.sum(1, keepdims=True)
def machine(c, m, n=50000, seed=2, cap=20000):
    """Sequential test: each module stops at error bound 1e-4/m. Returns repetitions."""
    rng = np.random.default_rng(seed); K = confusion(c); lK = np.log(K); th = np.log(3*m/1e-4); tr = rng.integers(0, 4, n); cdf = K.cumsum(1)[tr]
    L = np.zeros((n, 4)); act = np.ones(n, bool); cnt = np.zeros(n, int)
    for _ in range(cap):
        i = np.flatnonzero(act)
        if len(i) == 0: break
        o = (rng.random(len(i))[:, None] > cdf[i]).sum(1).clip(0, 3); L[i] += lK[:, o].T; cnt[i] += 1; ss = np.sort(L[i], 1); act[i[ss[:, -1]-ss[:, -2] >= th]] = False
    last = cnt[:n//m*m].reshape(-1, m).max(1)
    return dict(mean_per_module=float(cnt.mean()), median_until_last_module=float(np.median(last)), p95_until_last_module=float(np.percentile(last, 95)), wrong=int(np.sum(L.argmax(1) != tr)), simulated_modules=n)
def curve(c, ks, n=2000000):
    rng = np.random.default_rng(5); K = confusion(c); lK = np.log(K)
    return [float(np.mean([np.mean((rng.multinomial(k, K[x], n//4)@lK.T).argmax(1) != x) for x in range(4)])) for k in ks]

def main():
    g = {}
    for Om in (2, 3, 5, 8, 12):
        a, b = gate(Om, .02, [-1.515, 1.515]), gate(Om, .02, [0.])
        g[f'{Om} MHz'] = dict(nitrogen_unpolarised=a, nitrogen_polarised=b)
    bu = max(v['nitrogen_unpolarised'] for v in g.values()); bp = max(v['nitrogen_polarised'] for v in g.values())
    ks = [1, 2, 4, 6, 8, 10, 15, 20, 30, 40, 60, 80, 100, 120, 140, 160]
    print(json.dumps(dict(status='MODEL ONLY', pulses=g, best_with_T2={f'{T} us': dict(nitrogen_unpolarised=bu*dephase(T), nitrogen_polarised=bp*dephase(T)) for T in (100, 300, 650)},
        fabrication=molecules(), machine={f'contrast {c}': {f'{m} modules': machine(c, m) for m in (1, 10, 50)} for c in (.6, .34, .15)},
        assumptions='circuit infidelity mixing 0.03, nuclear flip during first readout 0.02, deterministic answer, independent repetitions',
        error_vs_repetitions=dict(k=ks, **{f'contrast {c}': curve(c, ks) for c in (.6, .34)})), indent=1))
if __name__ == '__main__': main()
