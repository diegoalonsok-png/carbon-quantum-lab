"""Conditional coherence sensitivity; no experimental calibration or hardware control."""
import json, math
BASE_US=168.2
PITCH_UM=2.0
# Electron spin dipolar frequency scale (Hz nm^3), before angular factor.
DIPOLAR_HZ_NM3=52e6

def run():
    results=[]
    for nx,ny in [(1,1),(5,2),(5,4),(5,5)]:
        pts=[((i-(nx-1)/2)*PITCH_UM,(j-(ny-1)/2)*PITCH_UM) for i in range(nx) for j in range(ny)]
        margin=[6-max(abs(p[a]) for p in pts) for a in (0,1)]
        assert min(margin)>=1
        scale=max(sum(2*DIPOLAR_HZ_NM3/(1000*math.dist(p,q))**3 for q in pts if q!=p) for p in pts)
        scenarios=[]
        for fraction in (0.25,0.5,0.75):
            for factor in (0.5,0.75,1,1.25,1.5):
                # Illustrative exponential rates; fraction is assumed, not measured.
                rate=(1-fraction+fraction*factor)/(BASE_US*1e-6)
                scenarios.append({'assumed_surface_rate_fraction':fraction,'assumed_surface_rate_multiplier':factor,'conditional_T2_us':round(1e6/rate,3)})
        results.append({'matrix':[nx,ny],'target_sites':len(pts),'channel_um':[12,12],'pitch_um':PITCH_UM,'depth_nm':10,'edge_margin_um':margin,'sites_per_channel_um2':len(pts)/144,'max_pairwise_absolute_dipolar_frequency_sum_Hz':round(scale,9),'coordinates_um':pts,'conditional_surface_scenarios':scenarios})
    return {'id':'CQ-NV02','version':'v1.1-dev','temperature_target_K':300,'historical_T2_reference_us':BASE_US,'evidence':'conditional sensitivity only; historical synthetic baseline not calibrated at 300 K','limitations':['No measured surface noise spectrum, pulse sequence, NV occupancy, charge stability, bath density, strain or readout cross-talk.','Dipolar sum is a frequency-scale bound for target electron spins with angular factor <=2; not a T2 prediction.','Exponential additive-rate toy model, same assumed noise rates for each geometry; does not rank matrices by real coherence.'],'matrices':results}
if __name__=='__main__': print(json.dumps(run(),indent=2,allow_nan=False))
