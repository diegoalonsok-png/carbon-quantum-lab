"""C7-Angle-Notch independent numerical reference (MODEL, no experiments).
Historical engine v1.1 is unchanged. Requires NumPy, optional PyTorch.
Run: python validation/c7_angle_notch_reference.py
The random variables are synthetic distance/angle scenarios, not fabrication data.
"""
import json
import math
import numpy as np

D0 = 52.07  # MHz nm^3
SEED = 20261204
N = 200000

def main():
    rng = np.random.default_rng(SEED)
    magic = math.degrees(math.acos(1/math.sqrt(3)))
    try:
        import torch
    except ImportError:
        torch = None
    rows = []
    for d0, a, b in [(10,1,.5),(20,1,.8),(20,2,1),(30,2,1.5)]:
        t = rng.normal(magic,a,N)
        d = np.maximum(rng.normal(d0,b,N),2)
        j = 1000*D0*(1-3*np.cos(np.deg2rad(t))**2)/d**3
        if torch is not None:
            td, tt = torch.from_numpy(d), torch.from_numpy(t)
            jt = 1000*D0*(1-3*torch.cos(torch.deg2rad(tt))**2)/td**3
            assert np.allclose(j,jt.numpy(),rtol=1e-10,atol=1e-10)
            assert all(np.array_equal(np.abs(j)<k,(jt.abs()<k).numpy()) for k in [1,5])
        p = float(np.mean(np.abs(j)<1))
        rows.append(dict(d_nm=d0,sigma_theta_deg=a,sigma_d_nm=b,
                         p_abs_J_lt_1kHz=round(p,6),
                         p_abs_J_lt_5kHz=round(float(np.mean(np.abs(j)<5)),6),
                         p_signed_J_lt_1kHz_incorrect=round(float(np.mean(j<1)),6)))
    e = 20**3/(1000*D0)
    lo = math.degrees(math.acos(math.sqrt((1+e)/3)))
    hi = math.degrees(math.acos(math.sqrt((1-e)/3)))
    J = 2*D0/7.5**3
    t_cz = 1/(2*J)
    assert abs(2*math.pi*J*t_cz-math.pi)<1e-12
    out = dict(evidence="MODEL; synthetic geometry; no experimental validation",
               seed=SEED,samples_per_scenario=N,
               numpy_version=np.__version__,torch_version=str(torch.__version__) if torch else None,
               identical_backend_threshold_classifications=True if torch else None,
               magic_angle_deg=magic,window_20nm_deg=[lo,hi],
               abs_J_7p5nm_MHz=J,CZ_us_effective_diagonal_model=t_cz,
               nominal_notch_detuning_MHz=5*14/30*math.exp(-12/15),
               nominal_T2_us=1/(1/2000+.2375/12**2),scenarios=rows)
    print(json.dumps(out,indent=2))

if __name__ == "__main__":
    main()
