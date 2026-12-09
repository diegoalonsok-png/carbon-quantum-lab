# GENESIS-2 EN — Construction engineering annex, revision 1.3
Diego Alonso Kurilo | Carbon Quantum Lab | 2026-12-09
MODEL ONLY — TRL 2. Planning assumptions, not quotations, measured device performance or a certified construction design.

## 1. Scope and material specification
One addressable NV− electron (S=1) and intrinsic nitrogen nucleus; first reproduce the 14N precedent (I=1, select two levels), then qualify 15N (I=1/2) separately. Target electronic-grade single-crystal MPCVD diamond, 12C enrichment as optional target, nominal 3 x 3 x 0.5 mm subject to optical/mechanical design. [100] cut and [111] NV axis are distinct. Specify orientation, surface roughness, strain, nitrogen isotope and concentration, NV depth, optical charge stability and acceptance yield in RFQ. Do not impose unverified irradiation doses or annealing recipes: qualified facility selects implantation/irradiation, annealing, cleaning and polishing with material witness samples. Characterize PL, g2, ODMR, hyperfine, T1, T2*, Hahn echo and driven-sequence coherence. Reject unqualified nodes.
Mechanical stack: vibration-isolated optical table, nonmagnetic mounts (aluminium or titanium subject to magnetic survey), copper/gold CPW on low-loss dielectric, dielectric isolation, thermal sensor, strain-free sample holder, high-NA objective, dichroic and emission filter, shielded light-tight enclosure and cable strain relief. Verify magnetic cleanliness, thermal drift, focus stability and RF impedance; no final tolerances or drawings are claimed.
Optical chain: 532 nm source, AOM, power monitor, shutter, objective, NV fluorescence, collection filters, APD/SPAD, TDC. Optional SCC wavelengths subject to protocol. Nuclear information mapped onto electron by calibrated MW/RF, never direct nuclear fluorescence. FPGA triggers AOM/IQ/TDC, checks buffer credit and detector ready; host receives counts and rejection flags via DMA, classifies, updates likelihood and commands next shot. Independent physical interlock disables emission and closes shutter; trained safety officer validates hazard assessment. Reset both spins after measurement and measure carryover.

## 2. Physics and mathematics
In frequency units H/h = D Sz² + gamma_e B·S - gamma_n B·I + S·A·I + P Iz² + Hdrive/h. Signed gyromagnetic conventions must be declared consistently; P applies to 14N, not spin-1/2 15N. Full Hilbert dimensions 9 and 6, respectively; effective computational dimension 4 only after leakage characterization. Propagator U = time-ordered exp(-i 2π integral H/h dt). Open system: dρ/dt = -i[H,ρ]/ℏ + Σk (LkρLk† - {Lk†Lk,ρ}/2). Fit T1, dephasing and optical charge transitions separately, never infer them from a single echo.
QSW admission t_gate+t_map <= T2[-ln(Cmin)]^(1/beta) for a fitted stretched exponential; beta=1, T2=1000 us and Cmin=.97 gives 30.459207 us. It is a policy threshold, not a discontinuity. Nuclear survival q=1-exp(-integral lambda(t,P,B)dt) is a hypothesis requiring data. Poisson count likelihood p(k|s)=exp(-mu_s)mu_s^k/k! is only a provisional model; include rejection and measured dead time/afterpulse. K is a measured 4x5 row-stochastic conditional matrix. For independent calibrated outcomes, L_j=Σlog K[j,y]; accept when best exceeds all rivals by ln(3N/epsilon); for N=50 and epsilon=1e-5 threshold 16.523561. Conditional model guarantee is not hardware reliability. Reject drift, never force an outcome. Bell fidelity (1+<XX>-<YY>+<ZZ>)/4; lower confidence bound >.5 witnesses target-state entanglement. LATE identity circuit is not Bell tomography.
Cycle = preparation + gates + mapping/readout + reset + unhidden control/transport latency. Archived 245 us and 240 us are model scenarios; at 245 us, 50 nodes and 64 bytes/shot yield 204081.63 shots/s and 13.061 MB/s. 320 MiB ideal balanced buffer lasts 25.690 s. For 240 us: 208333.33 shots/s, 13.333 MB/s, 25.165824 s. Calibration, stalls and fault recovery reduce throughput. Minimize expected end-to-end completion time, including monitoring, subject to measured quality and safety; optimize on training, freeze and test held-out.
Zero failures in n independent jobs: upper 95% error = 1-0.05^(1/n); n=299572 for 1e-5. This does not address correlated faults. Compare deterministic four-state classification to direct classical calculation; no quantum advantage asserted.

## 3. Critical path (weeks, illustrative deterministic CPM)
|ID|Work package|Duration|Predecessors|Earliest start|Earliest finish|
|---|---|---:|---|---:|---:|
|A|Requirements, safety and laboratory agreement|3|—|0|3|
|B|Reference diamond procurement|6|A|3|9|
|C|Optics, MW/RF and DAQ procurement|8|A|3|11|
|D|Mechanical and safety integration|4|C|11|15|
|E|Diamond qualification and ODMR|3|B, D|15|18|
|F|Pulse control and coherence|4|E|18|22|
|G|Bell tomography and gate characterization|3|F|22|25|
|H|Readout, reset and drift calibration|5|F|22|27|
|I|Integrated replay and latency|3|G, H|27|30|
|J|Held-out validation and go/no-go|4|I|30|34|
Critical path A-C-D-E-F-H-I-J = 34 weeks. G has two weeks float; B has six weeks float. Resource availability, external lab queues, shipping, failed samples and repeated calibration can increase duration. Add 8–16 weeks planning contingency, not a guaranteed delivery window. No 50-node procurement before local acceptance and pilot common-mode test. This schedule assumes access to an existing qualified facility, not building a cleanroom.

## 4. One-node budget (USD thousands; unquoted planning allowances)
|Work package|Low|High|
|---|---:|---:|
|Reference diamonds and qualification|5|15|
|Optics and detectors|12|32|
|MW/RF and magnetic controls|8|22|
|FPGA/DAQ and host|5|15|
|Mounts, enclosure and interlocks|5|16|
|Integration and external lab time|10|35|
|Direct subtotal|45|135|
|20% contingency|9|27|
|Planning total|54|162|
No taxes, import duty, new building, full cleanroom or long-term salaries beyond stated integration allowance. Obtain itemized RFQs before committing funds. Prior $45–135k was a preliminary allowance; this expanded scenario explicitly adds contingency. Full 50-node $2.5M remains an unquoted allocation, not a price. Facility access alternative: 200–500 billed hours × assumed $100–200/hour = $20–100k before sample fabrication, specialist quantum engineering and overhead; do not add to dedicated bench budget without removing overlapping work. Public microscopy rate examples are not quantum-lab quotes: GW external confocal up to $96/h and consultation up to $90/h (https://nic.gwu.edu/usage-fees). Fraunhofer IAF offers diamond epitaxy and application lab access; prices and exact pulse access require inquiry: https://www.iaf.fraunhofer.de/en/customers/measurement-services/diamant-synthesis.html and https://www.iaf.fraunhofer.de/en/customers/measurement-services/applab-quantum-computing.html.
## 5. Acceptance and reproducibility
G1 material/ODMR/Rabi/coherence; G2 gates, leakage and Bell tomography; G3 held-out readout, reset, drift and complete cycle trace. G4 pilot 5–10 nodes, crosstalk/common-mode and safety; G5 50-node stress only if justified. Capture timestamped raw data, calibration versions, firmware commits, rejection reasons, instrument settings and uncertainty. Archive original LATE and sequential runs separately. No new physical experiment or full replay claimed in this annex. Stop if any gate fails.
## 6. Verified evidence anchors
Wu et al., npj Quantum Information 5, 9 (2019), https://doi.org/10.1038/s41534-019-0129-z — demonstrated ambient electron/14N two-qubit processor, not GENESIS.
Cambria et al., Physical Review X 15, 031015 (2025), https://doi.org/10.1103/jdzq-jbfz — publisher confirms this DOI; 108 electronic spins measured in parallel, not 108 two-qubit processors.
Zhang et al., Nature Communications 12, 1529 (2021), https://doi.org/10.1038/s41467-021-21781-5 — SCC readout precedent, not GENESIS calibration.
