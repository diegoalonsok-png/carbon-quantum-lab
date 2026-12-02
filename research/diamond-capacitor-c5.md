# C5 — Diamond capacitive architecture / Arquitectura capacitiva de diamante
2026-12-02 · Research proposal v1.9 · Conceptual discussion archived from the design conversation.

## Origin / Origen
The proposed alternative is to avoid conductive boron doping by modifying selected regions of the diamond lattice into conductive sp²-rich carbon, while using the remaining intrinsic sp³ diamond as the dielectric, structure and NV host. Electromagnetic excitation could modify electronic and spin states reversibly. This is distinct from changing sp³ into sp² reversibly by ordinary magnetic waves, which is not established or assumed. The whole crystal may be engineered as a distributed capacitor, but needs distinct conductive terminals and insulating regions; intrinsic diamond alone is not a two-terminal capacitor.

La hipótesis consiste en modificar localmente enlaces sp³ a carbono rico en sp² para construir electrodos, conservando diamante intrínseco como dieléctrico y medio NV. Se estudiará control eléctrico, magnético y eventualmente electromecánico de los estados electrónicos, no una transformación reversible diamante-grafito por una onda magnética ordinaria. No se presupone una capacitancia dependiente del campo magnético medible.

## Candidate concepts / Variantes
| ID | Concept | Intended test |
|---|---|---|
| C5-A | Two induced carbon plates | Capacitance, leakage, losses |
| C5-B | Alternating multilayer electrodes | Capacitance matrix, parasitics, dielectric integrity |
| C5-C | Capacitor with NV in dielectric | Electric Stark response and magnetic spin control, charge stability |
| C5-D | Integrated LC resonator | Impedance, resonance and quality factor, including inductance and conductor losses |
| C5-E | Coupled capacitor/resonator network | Crosstalk and coupling; no qubit interaction assumed |

## Ideal reference
C = epsilon0 epsilon_r A/d, I_peak = 2 pi f C V_peak, Xc = 1/(2 pi f C), U_peak = C V_peak²/2. For alternating connected N plates, (N-1) gaps add in parallel; floating electrodes require a different calculation. At 2 x 0.2 um, 20 nm gap, epsilon_r=5.7, 10 mV peak and 100 MHz, two plates give 1.0094 fF and 6.342 nA peak displacement current. This is classical geometrical capacitance, not demonstrated quantum capacitance. An AC displacement current cannot be equated to the DC current in the C4 channel, nor to the magnetic field at an NV without solving the closed electromagnetic geometry.
 
[CQ-C5-IDEAL01](results/cq-c5-ideal01.json) contains 48 arithmetic scenarios. No new PyTorch execution or physical prototype. Frequency values are exploration inputs, not resonator frequencies or NV drive performance.

## Next numerical work
Capacitance matrix and electrostatic field with boundary conditions; frequency-dependent sp² conductivity and dielectric loss; leakage and breakdown; impedance and external parasitics; closed current path and local field; NV charge and coherence; resonator Q and actual coupling. Compare at 0.3, 77 and 300 K with calibrated inputs when available. External control, wiring and readout remain outside the all-diamond material proposal. Preserve ABC and C3/C4; Zenodo unchanged.
