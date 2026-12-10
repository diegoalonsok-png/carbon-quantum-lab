"""Theoretical budgets of the electron-15N machine. CALCULATED from published inputs; s = circuit success."""
import json
import numpy as np
b0, b1 = .162, .504
def eff(F): return np.array([b0, b1])*(2*F-1)+(1-F)
def mats(p): return np.array([[1-p[0], p[0]], [1-p[1], p[1]]])
def alternating(p, s):
    M = mats(p); e = (1-s)*4/3; P = (1-e)*np.eye(4)+e/4; return [P@np.array([M[x//2] for x in range(4)]), P@np.array([M[x%2] for x in range(4)])]
def sim(Ks, m, eps=1e-4, n=20000, seed=8, cap=30000):
    rng = np.random.default_rng(seed); th = np.log(3*m/eps); tr = rng.integers(0, 4, n); lK = [np.log(k) for k in Ks]; cdf = [k.cumsum(1)[tr] for k in Ks]; L = np.zeros((n, 4)); act = np.ones(n, bool); c = np.zeros(n, int)
    for t in range(cap):
        i = np.flatnonzero(act)
        if not len(i): break
        j = t % len(Ks); o = (rng.random(len(i))[:, None] > cdf[j][i]).sum(1).clip(0, Ks[j].shape[1]-1); L[i] += lK[j][:, o].T; c[i] += 1; ss = np.sort(L[i], 1); act[i[ss[:, -1]-ss[:, -2] >= th]] = False
    return dict(mean=float(c.mean()), p95_last=float(np.percentile(c[:n//m*m].reshape(-1, m).max(1), 95)))
out = {}
# 1. Error budget: remove one imperfection at a time (alternating, 50 registers, s = 0.87)
base = sim(alternating(eff(.981), .87), 50)['p95_last']
out['error_budget'] = dict(reference=base, ideal_charge_assignment=sim(alternating(eff(1.), .87), 50)['p95_last'], ideal_circuit=sim(alternating(eff(.981), .999), 50)['p95_last'],
    contrast_doubled=sim(alternating(np.array([.5-.342, .5+.342])*1., .87), 50)['p95_last'], ideal_readout=sim(alternating(np.array([.001, .999]), .87), 50)['p95_last'], contrast_025=sim(alternating(np.array([.333-.125, .333+.125]), .87), 50)['p95_last'])
# 2. Time budget, us: initialisation 6.5 (Shields 2015, post-selected), circuit 5, conversion 0.1, charge readout. Three published operating points
pts = dict(fast_10us=dict(F=.90, t=6.5+5+.1+10), slow_7600us=dict(F=.981, t=6.5+5+.1+7600), camera_70ms=dict(F=.981, t=70000.))
out['time_budget'] = {k: {f's {s}': (lambda r: dict(runs_one=r(1), runs_fifty=r(50), seconds_fifty=r(50)*v['t']*1e-6))(lambda m: sim(alternating(eff(v['F']), s), m)['p95_last']) for s in (.93, .81)} | dict(run_us=v['t']) for k, v in pts.items()}
# 3. Verification budget: jobs with zero error to certify 1e-4 at 95 %
n = int(np.ceil(np.log(.05)/np.log(1-1e-4))); mr = sim(alternating(eff(.981), .81), 1)['mean']
out['verification'] = dict(jobs=n, mean_runs=mr, hours_at_7_6ms=n*mr*7.6116e-3/3600, hours_at_21_6us=n*sim(alternating(eff(.9), .81), 1)['mean']*21.6e-6/3600)
# 4. Circuit cutting: runs to estimate one expectation value to 0.05, factor 9 per cut CZ; weight-2 observable read jointly
C = (b1-b0)*(2*.981-1); out['cutting'] = {k: dict(runs=9**k/(C**4*.05**2), days_fifty_registers_10ms=9**k/(C**4*.05**2)/50*.01/86400) for k in range(0, 6)}
# 5. Two-qubit H2 energy (coefficients of O'Malley et al. 2016 at 0.75 A), chemical accuracy 1.6 mHa, joint readout
g1, g2 = [.3435, .4347], [.5716, .0910, .0910]
N = lambda c: ((sum(g1)/c+sum(g2)/c**2)/.0016)**2
out['H2'] = dict(ideal_runs=N(1.), runs=N(C), hours_fifty_registers_7_6ms=N(C)/50*7.6116e-3/3600)
# 6. Parallel sensing: gain of M independent sensors; random bits
out['sensing_gain_50'] = float(np.sqrt(50))
out['grover4'] = dict(quantum_queries=1, classical_mean_queries=2.25)
print(json.dumps(out, indent=1))
