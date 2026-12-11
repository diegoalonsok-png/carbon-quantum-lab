"""Conditional GENESIS timing/survival sensitivity, not readout fidelity."""
import csv,math,sys
T2=1000.; CMIN=.97; GATE=25.; MAP=5.; INIT=5.; RESET=5.
window=-T2*math.log(CMIN)
def rows():
 for r in (10.,25.,50.,100.,200.):
  for hazard in (1e-5,1e-4,1e-3):
   # illustrative exposure of spectator during first optical read + second mapping
   exposure=r+MAP
   yield (r,hazard,INIT+GATE+2*(MAP+r)+RESET, math.exp(-GATE/T2), math.exp(-(GATE+MAP)/T2), window-GATE-MAP, -math.expm1(-hazard*exposure))
if __name__=='__main__':
 assert window>GATE+MAP
 w=csv.writer(sys.stdout,lineterminator='\n');w.writerow(('read_per_bit_us','assumed_hazard_per_us','sequential_cycle_us','gate_coherence','gate_first_mapping_coherence','qsw_margin_us','spectator_at_least_one_event_probability'));w.writerows(rows())
