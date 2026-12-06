"""Small independent reference checks; not a physical C7 device simulation."""
import itertools
import json
import numpy as np
import scipy
from scipy.linalg import expm


def run():
    D0 = 52.07  # MHz nm^3, historical model input
    J = -2 * D0 / 7.5**3  # MHz
    t = 1 / (2 * abs(J))  # microseconds
    Z = np.diag([1., -1.])
    H = J * np.kron(Z, Z) / 4  # H/h, MHz
    U = expm(-2j * np.pi * t * H)
    ratio = U[0,0] * U[3,3] / (U[1,1] * U[2,2])
    assert abs(ratio + 1) < 1e-12
    rows = []
    for n in (2, 4):
        d = 2**n
        for Tphi in (100., 650., 1800.):
            duration = 1.0  # us, independent reference scenario
            p = (1 - np.exp(-duration/Tphi)) / 2
            # Kraus trace formula, for an independent Z error on each spin.
            traces = []
            for bits in itertools.product((0,1), repeat=n):
                K = np.ones((1,1))
                for b in bits:
                    K = np.kron(K, np.sqrt(p)*Z if b else np.sqrt(1-p)*np.eye(2))
                traces.append(abs(np.trace(K))**2)
            kraus = (sum(traces)+d)/(d*(d+1))
            closed = (d*(1-p)**n+1)/(d+1)
            assert abs(kraus-closed) < 1e-12
            rows.append(dict(n=n,Tphi_us=Tphi,duration_us=duration,Favg=float(closed),abs_error=float(abs(kraus-closed))))
    return dict(status='MODEL ONLY: analytical reference checks, not measured gates',numpy=np.__version__,scipy=scipy.__version__,signed_J_MHz=J,ideal_CZ_us=t,conditional_phase_error=float(abs(ratio+1)),dephasing=rows)


if __name__ == '__main__':
    print(json.dumps(run(),indent=2))
