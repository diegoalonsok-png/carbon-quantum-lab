#!/usr/bin/env python3
"""Independent recalculation of the C7-1 and GENESIS EN models (9 December 2026). MODEL ONLY.
Two NV spin-1 electrons with the full dipolar tensor; CZ gate with and without a simultaneous
spin echo; binomial site planning; shots needed as a function of readout contrast.
Run: python3 validation/physics_review_20261209.py  (NumPy, SciPy)"""
import json
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy import constants as c
from scipy.linalg import expm
from scipy.stats import binom, poisson

g = 2.0023
D0 = c.mu_0*(g*c.value('Bohr magneton'))**2/(4*np.pi*c.h)*1e21   # MHz nm^3
s = 1/np.sqrt(2)
S = [np.array([[0,s,0],[s,0,s],[0,s,0]],complex), np.array([[0,-1j*s,0],[1j*s,0,-1j*s],[0,1j*s,0]]), np.diag([1.,0,-1]).astype(complex)]
Z111 = np.array([1,1,1])/np.sqrt(3); MIX = np.array([1,-1,-1])/np.sqrt(3); I3 = np.eye(3)

def pair(n1, n2, r, B):
    """Jzz (kHz) from dressed levels, the two transition frequencies (MHz) and the resonant exchange (kHz)."""
    hs = [2870*sum(n[k]*S[k] for k in range(3))@sum(n[k]*S[k] for k in range(3)) + 28.025*sum(B[k]*S[k] for k in range(3)) for n in (n1, n2)]
    (e1, v1), (e2, v2) = [np.linalg.eigh(h) for h in hs]
    d = np.linalg.norm(r); u = r/d; T = np.eye(3)-3*np.outer(u, u)
    H = np.kron(hs[0], I3)+np.kron(I3, hs[1])
    for a in range(3):
        for b in range(3): H = H+D0/d**3*T[a, b]*np.kron(S[a], S[b])
    P = np.stack([np.kron(v1[:, i], v2[:, j]) for i in (0, 1) for j in (0, 1)], 1); Hp = P.conj().T@H@P
    J = (Hp[0, 0]+Hp[3, 3]-Hp[1, 1]-Hp[2, 2]).real*1e3
    if n1 is not n2:
        w, V = np.linalg.eigh(H); E = w[[int(np.argmax(o)) for o in abs(P.conj().T@V)**2]]; J = (E[0]+E[3]-E[1]-E[2])*1e3
    return J, e1[1]-e1[0], e2[1]-e2[0], abs(Hp[1, 2])*1e3

K = np.kron; I = np.eye(2); I4 = np.eye(4); X = np.array([[0,1],[1,0]], complex); Z = np.diag([1.,-1]).astype(complex); A = np.array([[0,1],[0,0]], complex)
def su(u): return K(u.conj(), u)
def diss(a): b = a.conj().T@a; return K(a.conj(), a)-.5*(K(I4, b)+K(b.T, I4))
def gate(J, T2, sigma, echo, T1=5000, eps=.02, n=15):
    """Same channel as c7_open_system_reference.py; echo adds simultaneous ideal pi pulses at t/2 and t."""
    t = 1/(2*J); z = [K(Z, I), K(I, Z)]; h0 = 2*np.pi*J*K(Z, Z)/4; gp = 1/T2-1/(2*T1)
    D = sum(gp/2*diss(v) for v in z)+sum(diss(v)/T1 for v in (K(A, I), K(I, A))); XX = su(K(X, X))
    x, w = hermgauss(n); w = w/np.sqrt(np.pi); C = np.zeros((16, 16), complex)
    for a, wa in zip(x, w):
        for b, wb in zip(x, w):
            h = h0+np.pi*np.sqrt(2)*sigma*(a*z[0]+b*z[1]); L = -1j*(K(I4, h)-K(h.T, I4))+D
            e = expm(L*t/2); C += wa*wb*(XX@e@XX@e if echo else e@e)
    C = su(expm(-1j*eps*(K(X, I)+K(I, X))/2))@C
    return float((np.trace(su(expm(-1j*h0*t)).conj().T@C).real+4)/20)

def shots(p0, p1, q=.001, eps=.008, n=20000, seed=1, cap=4000):
    rng = np.random.default_rng(seed); M = np.array([[p0, 1-p0], [p1, 1-p1]])
    R = np.array([[M[x//2, y//2]*((1-q)*M[x%2, y%2]+q*M[1-x%2, y%2]) for y in range(4)] for x in range(4)])
    Kc = ((1-eps)*np.eye(4)+eps/4)@R; Kc /= Kc.sum(1, keepdims=True); th = np.log(3/1e-5); lK = np.log(Kc)
    tr = rng.integers(0, 4, n); cdf = Kc.cumsum(1)[tr]; L = np.zeros((n, 4)); act = np.ones(n, bool); cnt = np.zeros(n, int)
    for _ in range(cap):
        i = np.flatnonzero(act)
        if len(i) == 0: break
        o = (rng.random(len(i))[:, None] > cdf[i]).sum(1).clip(0, 3); L[i] += lK[:, o].T; cnt[i] += 1
        ss = np.sort(L[i], 1); act[i[ss[:, -1]-ss[:, -2] >= th]] = False
    return float(cnt.mean())

def main():
    mixed = {B: pair(Z111, MIX, 7.5*Z111, B*Z111) for B in (2., 2.5, 3.)}; par = pair(Z111, Z111, 7.5*Z111, 2.5*Z111)
    rng = np.random.default_rng(1); U = rng.normal(size=(4000, 3)); U /= np.linalg.norm(U, axis=1)[:, None]
    Jr = np.abs([pair(Z111, MIX, 7.5*u, 2.5*Z111)[0] for u in U]); J25 = abs(mixed[2.5][0])
    k = np.arange(200); a, b = poisson.pmf(k, 10), poisson.pmf(k, 2); d = a >= b
    need = next(N for N in range(5, 5000) if binom.sf(4, N, .0081) >= .9)
    out = dict(status='MODEL ONLY', D0_MHz_nm3=D0,
        parallel_axes=dict(J_kHz=par[0], f1_MHz=par[1], f2_MHz=par[2], resonant_exchange_kHz=par[3], note='transitions coincide: not individually addressable'),
        mixed_axes={f'{B} mT': dict(J_kHz=v[0], separation_MHz=abs(v[1]-v[2])) for B, v in mixed.items()},
        mixed_threshold_45kHz_nm=7.5*(J25/45)**(1/3),
        mixed_random_direction=dict(median_abs_J_kHz=float(np.median(Jr)), fraction_above_45kHz=float(np.mean(Jr >= 45))),
        gate_sigma20kHz={f'T2={T}us': dict(no_echo=gate(.055, T, .02, False), simultaneous_echo=gate(.055, T, .02, True)) for T in (100, 300, 650)},
        planning=dict(P_at_least_5_of_529=float(binom.sf(4, 529, .0081)), sites_for_90_percent=need, p_site_assumed=.0081),
        genesis_mean_shots=dict(archived_readout_contrast=shots(a[d].sum(), b[d].sum()), **{f'contrast {x}': shots(.5+x/2, .5-x/2) for x in (.6, .45, .36)}))
    print(json.dumps(out, indent=2))
if __name__ == '__main__': main()
