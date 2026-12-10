"""Formal model of one electron-15N module. CALCULATED. Frequencies in MHz, time in us, field in mT.
Ground state: H/h = D Sz^2 + ge B Sz + gn B Iz + Apar Sz Iz + Aperp (Sx Ix + Sy Iy). Constants: Felton 2009 (10.1103/PhysRevB.79.075203)."""
import json
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
D, Ap, At, ge, gn = 2870., 3.03, 3.65, 28.03, 4.316e-3
Sz = np.diag([1., 0, -1]); Sx = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])/np.sqrt(2); Sy = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]])/np.sqrt(2)
Ix = np.array([[0, 1], [1, 0]])/2; Iy = np.array([[0, -1j], [1j, 0]])/2; Iz = np.diag([.5, -.5]); k = np.kron; E2, E3 = np.eye(2), np.eye(3)
def H(B, d=D, ap=Ap, at=At): return k(d*Sz@Sz+ge*B*Sz, E2)+gn*B*k(E3, Iz)+ap*k(Sz, Iz)+at*(k(Sx, Ix)+k(Sy, Iy)).real
def levels(B):
    w, v = np.linalg.eigh(H(B)); idx = {}
    for ms, e in (('0', 1), ('-1', 2)):
        for mi, n in (('+', 0), ('-', 1)): idx[ms, mi] = int(np.argmax(np.abs(v[2*e+n])**2))
    E = {q: w[i] for q, i in idx.items()}
    return dict(electron_lines_MHz=[float(abs(E['-1', '+']-E['0', '+'])), float(abs(E['-1', '-']-E['0', '-']))], nuclear_ms0_kHz=float(abs(E['0', '+']-E['0', '-'])*1e3), nuclear_msm1_kHz=float(abs(E['-1', '+']-E['-1', '-'])*1e3),
                min_label_purity=float(min(np.abs(v[2*e+n, idx[q]])**2 for q, (e, n) in {('0', '+'): (1, 0), ('0', '-'): (1, 1), ('-1', '+'): (2, 0), ('-1', '-'): (2, 1)}.items())))
# Conditional gate: selective pi rotation of the electron on one nuclear branch; the other branch makes a full turn (Omega = A/sqrt(3)).
sx = np.array([[0, 1], [1, 0]]); sz = np.diag([1, -1])
def gate(T2s, n=61):
    Om = Ap/np.sqrt(3); t = 1/(2*Om); sig = 1/(np.sqrt(2)*np.pi*T2s); x, w = np.polynomial.hermite_e.hermegauss(n); w = w/w.sum()
    def U(dl): return [expm(-2j*np.pi*t*(Om*sx/2+(dl+a)*sz/2)) for a in (0., Ap)]
    Us = [U(sig*a) for a in x]
    def F(p):
        pre = np.diag(np.exp(1j*np.array([p[0], -p[0]]))); post = np.diag(np.exp(1j*np.array([p[1], -p[1]])))
        T = [-1j*sx, np.exp(1j*p[2])*E2]; f = 0
        for wi, u in zip(w, Us):
            tr = sum(np.trace(T[j].conj().T@post@u[j]@pre) for j in (0, 1)); f += wi*(abs(tr)**2+4)/20
        return -f
    return dict(rabi_MHz=float(Om), time_ns=float(t*1e3), sigma_kHz=float(sig*1e3), fidelity=float(max(-minimize(F, s, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-10, maxiter=4000)).fun for s in ([0, 0, 0], [0, 1.57, 3.14], [.8, .8, 1.5]))))
# Back-action of light on the nucleus: excited state D=1420, isotropic hyperfine 40 MHz (14N, arXiv:1809.05237) scaled by the 15N/14N moment ratio 1.403
def flip(B, A, tau=.012, N=4000):
    w, v = np.linalg.eigh(H(B, 1420., A, A)); ts = np.linspace(0, 8*tau, N); wt = np.exp(-ts/tau); wt /= wt.sum(); out = []
    for e in (1, 2):
        for n in (0, 1):
            psi = v@(np.exp(-2j*np.pi*np.outer(w, ts))*v[2*e+n].conj()[:, None]); out.append(float((wt*sum(abs(psi[2*q+1-n])**2 for q in range(3))).sum()))
    return float(np.mean(out))
# Readout: instrument of one run, and Wald's bound on the number of runs
b0, b1, ce = .162, .504, .019; p = np.array([b0, b1])*(1-2*ce)+ce; M = np.array([[1-p[0], p[0]], [1-p[1], p[1]]])
def joint(q, s):
    R = np.array([[M[x//2, y//2]*((1-q)*M[x%2, y%2]+q*M[1-x%2, y%2]) for y in range(4)] for x in range(4)]); e = (1-s)*4/3; return [((1-e)*np.eye(4)+e/4)@R]
def alt(s):
    e = (1-s)*4/3; P = (1-e)*np.eye(4)+e/4; return [P@np.array([M[x//2] for x in range(4)]), P@np.array([M[x%2] for x in range(4)])]
def wald(Ks, m, eps=1e-4):
    A = np.log(3*m/eps); kl = lambda x, y: np.mean([np.sum(K[x]*np.log(K[x]/K[y])) for K in Ks]); return dict(log_threshold=float(A), information_nats_per_run=float(np.mean([min(kl(x, y) for y in range(4) if y != x) for x in range(4)])), mean_runs_estimate=float(np.mean([A/min(kl(x, y) for y in range(4) if y != x) for x in range(4)])))
out = dict(levels={f'{B} mT': levels(B) for B in (10, 50, 300)}, conditional_gate={f'T2* {T} us': gate(T) for T in (1., 2., 10., 100.)})
Bs = [2.8, 6.1, 10, 25, 40, 51, 60, 100, 250, 400, 500]; f = {a: [flip(B, a) for B in Bs] for a in (40., 56.)}
out['nuclear_flip_per_optical_cycle'] = dict(B_mT=Bs, **{f'A {a} MHz': f[a] for a in f})
out['wald'] = {f'{n}, success {s}': {m: wald(K, m) for m in (1, 50)} for s in (.93, .81) for n, K in (('joint', joint(.02, s)), ('alternating', alt(s)))}
base = wald(joint(.02, .87), 50)['mean_runs_estimate']; sens = {}
def with_contrast(c):
    global M; old = M; mid = p.mean(); q = np.array([mid-c/2, mid+c/2]); M = np.array([[1-q[0], q[0]], [1-q[1], q[1]]]); r = wald(joint(.02, .87), 50)['mean_runs_estimate']; M = old; return r
c0 = p[1]-p[0]; sens['readout contrast'] = float(np.log(with_contrast(c0*1.05)/with_contrast(c0*.95))/np.log(1.05/.95))
sens['program success'] = float(np.log(wald(joint(.02, .87*1.02), 50)['mean_runs_estimate']/wald(joint(.02, .87*.98), 50)['mean_runs_estimate'])/np.log(1.02/.98))
sens['nuclear preservation 1-q'] = float(np.log(wald(joint(.01, .87), 50)['mean_runs_estimate']/wald(joint(.03, .87), 50)['mean_runs_estimate'])/np.log(.99/.97))
sens['tolerated error'] = float(np.log(wald(joint(.02, .87), 50, 1e-5)['mean_runs_estimate']/base)/np.log(.1))
out['elasticity_of_runs'] = sens
if __name__ == '__main__': print(json.dumps(out, indent=1))
