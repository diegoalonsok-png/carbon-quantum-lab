"""Engineering sensitivity supplement, MODEL ONLY. Python 3 stdlib.
All costs, drift budgets, duty factors and loads are design scenarios, not quotes or measurements.
Reference nominal CZ and readout are prior numerical model results, not a hardware channel.
"""
import json, math
def main():
    n=50; t=27e-6; cycle=.025527; p=.9999828276262839; goal=.999; f=2591.361576288989e6
    h=6.62607015e-34; k=1.380649e-23; c=299792458
    rabi_peak=1/(t*.15*math.sqrt(2*math.pi)*math.erf(.5/(.15*math.sqrt(2))))
    drift=[dict(detuning_Hz=d,field_nT=d/28.024,temperature_mK=d/74.2,oscillator_ppm=d/f*1e6) for d in [100,1000,5000]]
    terms=[28.024*10,74.2*5,f*0.05e-6,100.]; rms=math.sqrt(sum(x*x for x in terms))
    optics=[dict(wavelength_nm=w,photons_s_at_1uW=1e-6*w*1e-9/(h*c),incident_photons_in_750us=1e-6*w*1e-9/(h*c)*.00075) for w in [532,594,638]]
    bom={'selected_die_mount_and_thermal_fixture':2500,'local_optics_and_alignment':3500,'detector_and_front_end':3500,'microwave_RF_and_local_bias':4000,'local_timing_FPGA_and_interface':3000,'harness_enclosure_and_interlocks':1500}
    assert sum(bom.values())==18000
    cases=[]
    for extra_ms in [0,5,25,100]:
        for avail in [.5,.8,.95]:
            rate=n*avail/(cycle+extra_ms/1000)
            cases.append(dict(extra_ms=extra_ms,availability=avail,shots_s=rate,one_million_s=1e6/rate,wire_Mbps=rate*130*8/1e6))
    energy=[]
    for W in [250,500,1000,2000]:
        rate=n*.8/(cycle+.005)
        energy.append(dict(wall_power_W=W,assumed_availability=.8,extra_ms=5,joules_per_delivered_shot=W/rate,annual_kWh=W/1000*8760,annual_electricity_USD_at_0_2_per_kWh=W/1000*8760*.2))
    availability=[dict(per_node=a,expected_active=n*a,all_active=a**n) for a in [.95,.99,.999]]
    lam_b=3; lam_d=.0375; threshold=math.ceil((lam_b-lam_d)/math.log(lam_b/lam_d)); assert threshold==1
    e=.001+.01-2*.001*.01; fp=1-math.exp(-lam_d); tp=1-math.exp(-lam_b)
    p01=(1-e)*fp+e*tp; p11=e*fp+(1-e)*tp
    margin=1-goal/p**n
    pol=math.tanh(h*f/(2*k*300))
    n_samples=math.ceil((1.96*.5/.001)**2)
    out=dict(status='MODEL ONLY / TRL 2',peak_effective_Rabi_Hz=rabi_peak,thermal_two_level_polarization_300K=pol,detuning_equivalents=drift,illustrative_independent_rms_detuning_Hz=rms,illustrative_rms_contributions_Hz=terms,optical_budget=optics,threshold_photons=threshold,emission_p_one_given_zero=p01,emission_p_one_given_one=p11,reference_BOM_USD=bom,throughput=cases,energy=energy,availability=availability,common_outage_margin_readout=margin,zero_common_failures_required_95=math.ceil(math.log(.05)/math.log1p(-margin)),worst_case_approx_95pct_samples_for_abs_0_001=n_samples,benchmark_ground=-math.sqrt(2.96))
    assert 0<pol<.001 and p01<p11 and abs(p**n-.9991417424557234)<1e-12
    assert n_samples==960400 and abs(rabi_peak*t*.15*math.sqrt(2*math.pi)*math.erf(.5/(.15*math.sqrt(2)))-1)<1e-12
    return out
if __name__=='__main__':print(json.dumps(main(),indent=2))
