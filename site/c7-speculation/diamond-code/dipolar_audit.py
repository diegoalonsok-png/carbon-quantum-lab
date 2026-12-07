"""Secular point dipole screening, not full gate simulation."""
import math,json
C=52.04e6 # Hz nm^3, approximate electron g=2
def row(r,theta,delta_m=1):
    j=C/r**3*(1-3*math.cos(math.radians(theta))**2)*delta_m**2
    return dict(r_nm=r,theta_deg=theta,delta_m=delta_m,J_Hz=j,t_phase_us=None if abs(j)<1e-8 else 5e5/abs(j))
if __name__=='__main__':
    print(json.dumps([row(r,t,m) for r in (3,4,5,10,20) for t in (0,90) for m in (1,2)],indent=2))
