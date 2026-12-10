"""If the optical readout of the electron erases the nucleus, can the machine still work? MODEL ONLY.
Joint: both spins read in one run, nuclear flip q. Alternating: one spin read per run, the other discarded; needs no nuclear survival
during the readout, but loses the correlation between the two bits. Deterministic two-bit answer, published inputs as in published_benchmarks."""
import json
import numpy as np
b0, b1, ce = .162, .504, .019
p = np.array([b0, b1])*(1-2*ce)+ce
M = np.array([[1-p[0], p[0]], [1-p[1], p[1]]])
def joint(q, s):
    R = np.array([[M[x//2, y//2]*((1-q)*M[x%2, y%2]+q*M[1-x%2, y%2]) for y in range(4)] for x in range(4)])
    e = (1-s)*4/3; return [((1-e)*np.eye(4)+e/4)@R]
def alternating(s):
    e = (1-s)*4/3; P = (1-e)*np.eye(4)+e/4
    A = np.array([M[x//2] for x in range(4)]); B = np.array([M[x%2] for x in range(4)])
    return [P@A, P@B]
def machine(Ks, m, n=20000, seed=4, cap=20000):
    rng = np.random.default_rng(seed); th = np.log(3*m/1e-4); tr = rng.integers(0, 4, n); lK = [np.log(k) for k in Ks]; cdf = [k.cumsum(1)[tr] for k in Ks]
    L = np.zeros((n, 4)); act = np.ones(n, bool); c = np.zeros(n, int)
    for t in range(cap):
        i = np.flatnonzero(act)
        if not len(i): break
        j = t % len(Ks); o = (rng.random(len(i))[:, None] > cdf[j][i]).sum(1).clip(0, Ks[j].shape[1]-1); L[i] += lK[j][:, o].T; c[i] += 1
        ss = np.sort(L[i], 1); act[i[ss[:, -1]-ss[:, -2] >= th]] = False
    last = c[:n//m*m].reshape(-1, m).max(1)
    return dict(mean=float(c.mean()), p95_last=float(np.percentile(last, 95)), unresolved=int(act.sum()), wrong=int(np.sum((L.argmax(1) != tr) & ~act)))
out = {}
for s in (.93, .81):
    out[f'success {s}'] = {**{f'joint, flip {q}': {m: machine(joint(q, s), m) for m in (1, 50)} for q in (.02, .2, .4)}, 'alternating': {m: machine(alternating(s), m) for m in (1, 50)}}
out['joint, flip 0.5'] = 'never resolves: the second bit carries no information'
if __name__ == '__main__': print(json.dumps(out, indent=1))
