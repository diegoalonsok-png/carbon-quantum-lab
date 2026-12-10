"""Operating tolerances of the register at 51 mT and scheduler budget. CALCULATED."""
import json, runpy, pathlib
import numpy as np
m = runpy.run_path(str(pathlib.Path(__file__).with_name('machine_theory_20261210.py')))
def out():
    g = {f'{s} kHz': m['gate'](1e3/(np.sqrt(2)*np.pi*s))['fidelity'] for s in (10, 25, 50, 60, 112.5)}
    lv = m['levels'](51); slot = 10+6.5+5+.1
    sched = dict(slot_us=slot, round_ms=dict(fast=50*(slot+10)/1e3, accurate=(50*slot+7600)/1e3, camera=(50*slot+62000)/1e3))
    runs = dict(fast=(622, 934), accurate=(409, 596), camera=(409, 596))
    sched['total_s'] = {k: [r*sched['round_ms'][k]/1e3 for r in v] for k, v in runs.items()}
    return dict(levels_51mT=lv, gate_fidelity_vs_detuning_sigma=g, kHz_per_uT=28.03, kHz_per_K=75., photons_7_6ms=dict(nv_minus=720*.0076, nv0=50*.0076), offresonant_excitation_detuning_MHz_for_1e_3=1.75*np.sqrt(1e3), scheduler=sched)
if __name__ == '__main__': print(json.dumps(out(), indent=1))
