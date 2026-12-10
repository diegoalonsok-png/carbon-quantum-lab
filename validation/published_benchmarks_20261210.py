"""Checks of the diamond-machine model against published experiments. Measured inputs are quoted with their DOI; everything else is calculated."""
import json
import numpy as np
out = {}
# A. Two-laser readout, 594 + 638 nm, room temperature. Shields 2015, 10.1103/PhysRevLett.114.136402
b0, b1 = .162, .504
out['two_laser_readout'] = dict(doi='10.1103/PhysRevLett.114.136402', measured=dict(beta0=b0, beta1=b1, noise=2.76, noise_error=.09),
    calculated=dict(noise=float(np.sqrt((b0+b1)*(2-b0-b1))/(b1-b0)), contrast=b1-b0, single_shot_fidelity=.5+(b1-b0)/2))
# B. Conditional-phase time 1/(2A). Wu 2019, 10.1038/s41534-019-0129-z
out['gate_time'] = dict(doi='10.1038/s41534-019-0129-z', measured_ns=231.5, calculated_ns=1e3/(2*2.16), genesis_15N_ns=1e3/(2*3.03))
# C. Charge readout with adaptive stopping. D'Anjou 2016, 10.1103/PhysRevX.6.011017 (rates in Hz)
gp, gm, ion, rec, dt = 720., 50., 3.6, .98, 1e-4
def charge(n=60000, steps=250, seed=11):
    rng = np.random.default_rng(seed); s0 = np.arange(n) % 2; s = s0.copy(); cnt = np.zeros(n)
    A = np.tile(np.eye(2)[None], (n, 1, 1)).astype(float)   # A[:, x, y] = p(data, state now y | initial x)
    T = np.array([[1-rec*dt, rec*dt], [ion*dt, 1-ion*dt]])
    lam = np.array([gm, gp])*dt; llr = np.zeros((steps, n)); ec = []
    for t in range(steps):
        k = rng.poisson(lam[s]); cnt += k
        A = A*(np.exp(-lam)[None]*lam[None]**k[:, None])[:, None, :]; A = A@T; A /= A.sum((1, 2))[:, None, None]
        w = A.sum(2); llr[t] = np.log(w[:, 1]/w[:, 0])
        ec.append(min(np.mean((cnt >= c) != s0) for c in range(1, 12)))
        s = np.where(s == 1, np.where(rng.random(n) < ion*dt, 0, 1), np.where(rng.random(n) < rec*dt, 1, 0))
    e = ((llr > 0) != s0[None]).mean(1); target = min(ec); tf = (np.argmax(e <= target)+1)*dt
    best = None
    for th in np.arange(1.5, 7, .05):
        hit = np.abs(llr) >= th; first = np.where(hit.any(0), hit.argmax(0), steps-1)
        er = np.mean((llr[first, np.arange(n)] > 0) != s0); T_ = (first.mean()+1)*dt
        if er <= target and (best is None or T_ < best): best = T_
    return dict(counting_min_error=float(target), mle_min_error=float(e.min()), fixed_mle_time_ms=float(tf*1e3), adaptive_time_ms=float(best*1e3), speedup=float(tf/best))
out['adaptive_charge_readout'] = dict(doi='10.1103/PhysRevX.6.011017', measured=dict(counting_error=.019, mle_error=.015, speedup=1.9), calculated=charge())
# D. Machine with published inputs only: readout of A, charge error of C, program success of Wu 2019 (worst 0.81)
def confusion(q, success, ce=.019):
    p = np.array([b0, b1])*(1-2*ce)+ce                 # P(bit 1 | spin state)
    M = np.array([[1-p[0], p[0]], [1-p[1], p[1]]])
    R = np.array([[M[x//2, y//2]*((1-q)*M[x%2, y%2]+q*M[1-x%2, y%2]) for y in range(4)] for x in range(4)])
    eps = (1-success)*4/3
    K = ((1-eps)*np.eye(4)+eps/4)@R
    return K/K.sum(1, keepdims=True)
def machine(K, m, n=50000, seed=2, cap=20000):
    rng = np.random.default_rng(seed); lK = np.log(K); th = np.log(3*m/1e-4); tr = rng.integers(0, 4, n); cdf = K.cumsum(1)[tr]
    L = np.zeros((n, 4)); act = np.ones(n, bool); c = np.zeros(n, int)
    for _ in range(cap):
        i = np.flatnonzero(act)
        if not len(i): break
        o = (rng.random(len(i))[:, None] > cdf[i]).sum(1).clip(0, 3); L[i] += lK[:, o].T; c[i] += 1
        ss = np.sort(L[i], 1); act[i[ss[:, -1]-ss[:, -2] >= th]] = False
    last = c[:n//m*m].reshape(-1, m).max(1)
    return dict(mean=float(c.mean()), median_last=float(np.median(last)), p95_last=float(np.percentile(last, 95)), wrong=int(np.sum(L.argmax(1) != tr)))
out['machine_published_inputs'] = {f'nuclear flip {q}, program success {s}': {m: machine(confusion(q, s), m) for m in (1, 10, 50)}
    for q, s in ((.02, .93), (.02, .81), (.1, .81), (.2, .81))}
# E. Magnetic cross-talk between neighbouring modules: worst-case dipolar coupling 2*D0/d^3
out['module_spacing'] = {f'{d} um': dict(coupling_Hz=2*52.04e6/(d*1e3)**3, phase_rad_in_1ms=2*np.pi*2*52.04e6/(d*1e3)**3*1e-3) for d in (.2, 1, 5)}
def curve(K, ks, n=2000000):
    rng = np.random.default_rng(5); lK = np.log(K)
    return [float(np.mean([np.mean((rng.multinomial(k, K[x], n//4)@lK.T).argmax(1) != x) for x in range(4)])) for k in ks]
ks = [1, 2, 4, 6, 8, 10, 15, 20, 30, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240]
out['error_vs_repetitions'] = dict(k=ks, **{f'success {s}': curve(confusion(.02, s), ks) for s in (.93, .81)})
print(json.dumps(out, indent=1))
