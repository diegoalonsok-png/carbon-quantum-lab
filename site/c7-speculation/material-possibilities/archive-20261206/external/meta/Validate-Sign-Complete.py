"""Validator for sign_audit results.json (Alpha 03.4s). MODEL ONLY, TRL2.
Fixes vs validate.py in upload:
- validate.py expects phase_opt format (local_Z, phases_rad, shape) and imports
  torch via phase_opt, so it cannot run on sign_audit results.json (KeyError on
  local_Z, ModuleNotFoundError torch) and cannot validate negative-sign rows.
- This file reads sign_audit format (retuned.Favg, retuned.phase_rad) and
  re-propagates EVERY row at dt/2 with the reported phases, including
  negative-sign retuned rows and positive-calibration-on-negative rows.
- Also reports raw F (no local Z) and arbitrary-diagonal upper bound, which
  sign_audit does not report, to show how much fidelity comes from ideal Z.
Usage: python validate_sign_complete.py (reads results_sign_viewed.json in same dir
or results.json if present; writes validation_complete.json)
"""
import json, numpy as np
from pathlib import Path
from track_fixed import setup_phase_fixed, models
from dynamic_fixed import propagate_lab
Z = np.array([[1-2*((i>>b)&1) for b in (2,1,0)] for i in range(8)], float)
V = np.eye(8, dtype=complex); V[4:,4:] = -1j*np.kron([[0,1],[1,0]], np.eye(2))
def F_of(K, phases=None):
    if phases is not None:
        K = np.exp(-.5j*Z@np.array(phases))[:,None]*K
    s = np.sum(abs(K)**2)
    return float((abs(np.trace(V.conj().T@K))**2+s)/72), float(1-s/8)
def main():
    p = Path("/mnt/data/results_sign_viewed.json")
    if not p.exists():
        p = Path("results.json")
    r = json.loads(p.read_text())
    out = []
    for row in r["rows"]:
        name = row["material"]; sign = row["sign"]
        D,E,g1,g2,a1,a2 = models[name]
        e,M,_ = setup_phase_fixed((D,E,g1,g2,[sign*x for x in a1], a2))
        T = row["T_us"]; dt = row["dt_us"]/2
        U = propagate_lab(e,M,row["B1_mT"],row["carrier_MHz"],T,"sin2",dt)
        K = (np.exp(2j*np.pi*(e-e.mean())*T)[:,None]*U)[4:,4:]
        # Raw (no Z) and retuned
        c = np.diag(K@V.conj().T); s = np.sum(abs(K)**2)
        raw = float((abs(np.sum(c))**2+s)/72)
        upper = float((np.sum(abs(c))**2+s)/72)
        f, leak = F_of(K, row["retuned"]["phase_rad"])
        out.append(dict(material=name, sign=sign, kind="retuned",
                        reported=float(row["retuned"]["Favg"]), refined=float(f),
                        delta=float(abs(f-row["retuned"]["Favg"])),
                        raw=float(raw), arbitrary_diagonal_upper_bound=float(upper),
                        leakage=float(leak), refined_dt_us=float(dt)))
        print(out[-1], flush=True)
        if "positive_calibration_on_negative" in row:
            base = [x for x in r["rows"] if x["material"]==name and x["sign"]==1][0]
            f0, T0, p0 = base["carrier_MHz"], base["T_us"], base["retuned"]["phase_rad"]
            U2 = propagate_lab(e,M,row["B1_mT"],f0,T0,"sin2",dt)
            K2 = (np.exp(2j*np.pi*(e-e.mean())*T0)[:,None]*U2)[4:,4:]
            f2, leak2 = F_of(K2, p0)
            rep = row["positive_calibration_on_negative"]
            out.append(dict(material=name, sign=sign, kind="positive_calibration_on_negative",
                            reported=float(rep["Favg"]), refined=float(f2),
                            delta=float(abs(f2-rep["Favg"])), leakage=float(leak2),
                            refined_dt_us=float(dt)))
            print(out[-1], flush=True)
    Path("/mnt/data/validation_complete.json").write_text(json.dumps(out, indent=2))
if __name__ == "__main__":
    main()