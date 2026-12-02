"""CQ-DD01: conditional Gaussian pure-dephasing benchmark, not a device prediction."""
import torch, math, json
from scipy.optimize import brentq
torch.set_num_threads(1)
D=torch.float64

def kernel(t,n,tc):
    # Exact half double integral of exp(-|t-s|/tc) times toggling signs.
    # Times in microseconds; ideal instantaneous pi pulses.
    t=torch.as_tensor(t,dtype=D); tc=torch.as_tensor(tc,dtype=D)
    m=torch.zeros_like(t); q=torch.zeros_like(t)
    for j in range(n+1):
        dt=t/n*(.5 if j in (0,n) else 1.)
        y=(-1.)**j
        a=-torch.expm1(-dt/tc)
        q=q+y*m*tc*a+tc*(dt-tc*a)
        m=m*(1-a)+y*tc*a
    return q

def run():
    rows=[]
    for tc in [1.,20.,200.,2000.]:
        base=float(kernel(186,1,tc)); vals=[]
        for n in [1,4,8,16,32]:
            t=brentq(lambda t:float(kernel(t,n,tc))/base-1,1,100000,xtol=1e-9)
            assert abs(float(kernel(t,n,tc))/base-1)<1e-9
            vals.append(round(t,6))
        rows.append(dict(correlation_us=tc,T2_us=vals))
    return dict(id='CQ-DD01',torch=str(torch.__version__),pulse_counts=[1,4,8,16,32],assumed_hahn_us=186,rows=rows,sil_geometry=dict(radius_um=5,outer_nv_radius_um=math.hypot(4,4),channel_corner_radius_um=math.hypot(6,6),sites_within_projected_disk=sum(x*x+y*y<=25 for x in range(-4,5,2) for y in range(-4,5,2))),thermal_scale=dict(gap_meV=88.3,temperature_K=300,gap_over_kBT=88.3/(.08617333262*300),ideal_activation_factor=math.exp(-88.3/(2*.08617333262*300))),limitations='Stationary Gaussian exponential covariance; amplitude normalised separately to assumed Hahn 186 us for each correlation time. Instantaneous pi pulses, pure dephasing only, no T1, pulse errors, transverse noise or experimental calibration. CPMG and XY8 phase differences are not resolved in this scalar model. SIL disk containment is geometry only, not optical efficiency. Activation factor is not a conductance prediction.')
if __name__=='__main__': print(json.dumps(run(),indent=2))
