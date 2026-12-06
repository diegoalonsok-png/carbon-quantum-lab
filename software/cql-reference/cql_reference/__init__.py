"""Reference calculations for solid-state spin models; not device validation."""
import math
import numpy as np
from scipy.linalg import expm

D0_MHZ_NM3 = 52.07  # historical model input, not a new measurement


def _unit(v):
    v = np.asarray(v, dtype=float)
    if v.shape != (3,) or not np.all(np.isfinite(v)) or np.linalg.norm(v) == 0:
        raise ValueError('Expected a finite nonzero three-vector')
    return v / np.linalg.norm(v)


def dipolar_tensor(displacement_nm, D0=D0_MHZ_NM3):
    """3 x 3 frequency tensor (MHz), in a common Cartesian frame."""
    u = _unit(displacement_nm)
    r = np.linalg.norm(displacement_nm)
    if not np.isfinite(D0) or D0 <= 0:
        raise ValueError('D0 must be positive and finite')
    return D0 / r**3 * (np.eye(3) - 3*np.outer(u, u))


def longitudinal_coupling(displacement_nm, axis1, axis2):
    """Signed longitudinal coefficient in MHz; not total exchange."""
    return float(_unit(axis1) @ dipolar_tensor(displacement_nm) @ _unit(axis2))


def spin1_operators():
    """Dimensionless spin-1 matrices, basis (+1, 0, -1)."""
    x = np.array([[0,1,0],[1,0,1],[0,1,0]], complex)/np.sqrt(2)
    y = np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]], complex)/np.sqrt(2)
    z = np.diag([1.,0.,-1.]).astype(complex)
    return x,y,z


def dipolar_spin1(displacement_nm):
    """Full dipolar H/h (MHz), both spins in the same Cartesian frame."""
    A = dipolar_tensor(displacement_nm)
    S = spin1_operators()
    return sum(A[i,j]*np.kron(S[i],S[j]) for i in range(3) for j in range(3))


def ideal_cz_time_us(J_MHz):
    """Interaction time for H/h=J ZZ/4, up to local phases."""
    if not np.isfinite(J_MHz) or J_MHz == 0:
        raise ValueError('J must be finite and nonzero')
    return 1/(2*abs(J_MHz))


def evolve_frequency(H_MHz, t_us):
    """Unitary propagation with H/h in MHz and t in microseconds."""
    H = np.asarray(H_MHz, dtype=complex)
    if H.ndim != 2 or H.shape[0] != H.shape[1] or not np.all(np.isfinite(H)) or not np.allclose(H,H.conj().T,rtol=0,atol=1e-12):
        raise ValueError('Expected a finite Hermitian matrix')
    if not np.isfinite(t_us) or t_us < 0:
        raise ValueError('Time must be nonnegative and finite')
    return expm(-2j*np.pi*t_us*H)


def pure_dephasing_favg(n, t_us, Tphi_us):
    """Average identity-channel fidelity for independent identical Z noise."""
    if not isinstance(n, int) or not 1 <= n <= 1000:
        raise ValueError('n must be an integer in [1,1000]')
    if not np.isfinite(t_us) or t_us < 0 or not np.isfinite(Tphi_us) or Tphi_us <= 0:
        raise ValueError('Invalid time or Tphi')
    p = -0.5*math.expm1(-t_us/Tphi_us)
    return (math.exp(n*math.log1p(-p))+2.0**(-n))/(1+2.0**(-n))
