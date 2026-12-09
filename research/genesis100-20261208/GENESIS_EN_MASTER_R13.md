# C7–GENESIS DIAMOND 100
## A room-temperature modular spin-qubit architecture: physical implementation, optical readout, statistical validation and engineering limits

**Diego Alonso Kurilo — Carbon Quantum Lab | Technical design report, revision 1.3 | 9 December 2026**

**Status:** independent research proposal; not peer reviewed, not affiliated with Cambridge, Harvard or Yale. MODEL ONLY — TRL 2. Numerical results are simulations, not hardware measurements. This report adopts the conventions of experimental physics technical design reports; it is not a CERN document and no institutional endorsement is implied.

### Abstract
We propose fifty independently controlled two-qubit registers, each based on the electronic and nuclear spin of one negatively charged nitrogen–vacancy (NV−) defect in single-crystal diamond. A classical scheduler allocates circuits, triggers local optical measurements, resets the register and accumulates classical outcomes. This avoids requiring global quantum coherence for separable workloads. A five-bank optical architecture and distributed FPGA readout are assessed through analytical throughput models and a reproducible PyTorch implementation. A target error probability of 10⁻⁵ for deterministic binary tasks is conditional on calibrated, independent errors; persistent errors invalidate this guarantee. The proposed USD 2.5 million budget is a planning allocation, not a quotation. No quantum advantage or integrated hardware demonstration is claimed.

### 1. Evidence and architecture
Wu et al. [1] demonstrated a programmable two-qubit processor at ambient conditions using an NV electron and its intrinsic ¹⁴N nuclear spin. Thus a pair of spatially separated defects is unnecessary. Reproduce ¹⁴N as the experimental control; the project's preferred enriched ¹²C, NV axis [111], ¹⁵N register remains a distinct design to validate. Optional ¹³C is an experimental memory, not part of the baseline two-qubit count. For independent registers the state is a tensor product of fifty 4×4 density matrices; shared noise can introduce classical correlations. The machine has fifty two-qubit processors, not a universal coherent 100-qubit register. Arbitrary two-qubit circuits are efficiently classically simulable, so throughput alone cannot demonstrate quantum advantage.

### 2. Physical bill of materials and fabrication
| Subsystem | Industrial designation and acceptance requirement |
|---|---|
| Diamond | Microwave-plasma chemical vapour deposition (MPCVD), electronic-grade single-crystal diamond (SCD), nominal 3 × 3 × 0.5 mm; target ¹²C ≥99.99%, supplier to quote |
| Defect | Single addressable NV− centre, electron S=1 and ¹⁵N I=1/2 (¹⁴N I=1 control); specify isotope, NV axis, depth and charge stability |
| Fabrication | CVD nitrogen incorporation or low-dose ion implantation, vacancy creation, vacuum annealing, surface cleaning and optical polishing; recipe and yield to be established by supplier |
| Metrology | Confocal photoluminescence microscope; Hanbury Brown–Twiss photon correlation; optically detected magnetic resonance (ODMR); pulsed Ramsey, Hahn echo and T1 relaxation; hyperfine spectroscopy |
| Optical excitation | Single-mode continuous-wave 532 nm diode-pumped solid-state (DPSS) laser; initial RFQ 100 mW per bank, subject to optical budget |
| Switching | Acousto-optic modulator (AOM) or electro-optic modulator (EOM), visible single-mode fibre, 1×10 splitter, per-branch gating and power monitoring |
| Collection | High-NA objective, dichroic beamsplitter, long-pass filter, silicon avalanche photodiode (APD) or single-photon avalanche diode (SPAD) with TTL photon output |
| Control | Microwave synthesizer, IQ modulator, power amplifier, coplanar waveguide (CPW), RF generator and nuclear-spin coil; field-aligned permanent magnet or electromagnet |
| Timing | FPGA pulse sequencer, common reference clock, time-to-digital converter (TDC) and photon counter |
| Host | ECC DDR5 server, PCIe DMA, NVMe SSD, Linux, C++/FPGA firmware; Python/PyTorch for offline modelling |

Fraunhofer IAF explicitly offers customised diamond epitaxy and NV-centre generation [5]. Element Six is a candidate for substrate procurement; laser candidates include Coherent OBIS and HÜBNER Cobolt; detector and FPGA candidates include Excelitas and AMD/Xilinx. These are RFQ candidates, not confirmed suppliers or product selections. Qualify individual centres by g²(0)<0.5 where appropriate, isotope-resolved hyperfine spectrum, measured T1/T2, charge stability, two-qubit gate benchmarking, and a four-outcome readout confusion matrix. Additional inaccessible defects need not be excluded if they do not degrade operation. No deterministic yield is assumed.

### 3. Optical design and control chain
A 532 nm source excites the NV, with red fluorescence collected separately. One source per ten nodes is a proposed compromise, not a demonstrated optimum. Each node requires independently triggered excitation and distinguishable collected photons; five shared sources create five common-mode failure domains. For branch power P and end-to-end efficiency η, source power ≥10P/η; a 1 mW branch at η=0.5 implies 20 mW before margin. Measure switching latency, extinction ratio, detector dead time, crosstalk and heating. The target of 10–100 ns trigger latency is not a proven optical settling time. Laser safety interlocks and IEC 60825-1 compliance must be evaluated by the integrator.

The optical signal primarily discriminates electronic spin. Nuclear information must be mapped through hyperfine-selective control; sequential mapped measurements may disturb the nuclear state. A four-outcome joint-readout protocol must be experimentally characterized, including back-action. Spin-to-charge conversion (SCC) is an alternative [2]; 594 nm and red excitation may be needed depending on protocol. Parallel NV measurement of 108 individual centres [3] used patterned illumination and EMCCD charge readout, not fifty independent two-qubit processors with APDs. It supports a parallel-readout precedent but does not validate the GENESIS topology.

### 4. Logical instruction and compute–read–reset cycle
Host job descriptor: job_id, node_mask, circuit_id, gate parameters, measurement basis, calibration_id, confidence target, shot budget. A compiler converts a local gate list to timestamped IQ/RF/laser commands, uploaded to FPGA waveform memory. FPGA checks detector readiness and buffer credit before state preparation. Sequence: initialise both spins → apply gates → final basis rotation → trigger optical acquisition → map nuclear information as required → classify outcomes → store classical packet → reset both spins → repeat or return result. Deactivation means stopping control/excitation, not physically switching off diamond. Reset fidelity and memory effects must be measured. No state is retained between independent shots.

The secular Hamiltonian in frequency units includes D S_z², electron and nuclear Zeeman terms, hyperfine S·A·I and control terms; the ¹⁴N reference also requires a quadrupole term. D≈2.87 GHz is the zero-field splitting, not necessarily the driven transition at applied field. A physical pulse-level Hamiltonian calibration is outstanding. The archived model implements effective two-qubit gates and phenomenological channels, not a full spin-1 Hamiltonian.

### 5. Readout, statistics and data reduction
A photon count k can be modelled provisionally by Poisson means μbright and μdark. The equal-prior maximum-likelihood classifier selects the larger likelihood; the theoretical accuracy is half the sum of their pointwise maxima. Low photon counts can make fast readout nearly random. The four-state measurement requires a measured 4×4 confusion matrix; classical matrix correction may estimate ensemble probabilities but cannot recover an unknown individual quantum state. Bit packing, LZ4 and Zstandard apply only after measurement. A 64-byte record is a planning assumption; raw time-tagged photons may require substantially more bandwidth.

For a known symmetric single-shot correctness p>0.5, the deterministic binary log-likelihood ratio increments by ±log(p/(1−p)). Stop at |LLR|≥log(1/α), or report inconclusive after 50 shots. Under the assumed independent calibrated likelihood, the per-hypothesis error is bounded by α. Allocate α=10⁻⁵/50 per node for a union-bound job-level error target; complex tasks may require a different allocation. The exact fixed-shot binomial calculation yields 11 and 9 shots locally for p=.95 and .97; for fifty nodes it yields 15 and 13 respectively. These counts are not guarantees under drift. Known-answer calibration, independent readout validation, cross-node reruns and drift detection are required before acceptance. Stochastic algorithms instead need confidence sequences for observables or distribution estimates.

### 6. Numerical experiment (executed PyTorch 2.10.0 CPU)
Seed 20261208. The model prepares an ideal Bell state using H and CNOT, then applies independent phase damping and 2% depolarisation. Assumed T2=1 ms, evolution=20 μs. Ideal probabilities [0.5,0,0,0.5]; noisy probabilities [0.495,0.005,0.005,0.495]. Z-basis populations alone do not certify entanglement. The optical surrogate and binary decision simulation are separate sensitivity models, not a calibrated end-to-end physical simulation.

| Hypothetical photon means bright/dark | Binary classifier accuracy |
|---|---:|
| 0.08 / 0.05 | 51.4057% |
| 1 / 0.6 | 59.0466% |
| 10 / 2 | 95.9047% |
| 30 / 5 | 99.9447% |

| Persistent wrong-node probability | Wrong local outputs / 1,000,000 | Jobs with error / 20,000 | Mean shots |
|---|---:|---:|---:|
| 0 | 0 | 0 | 6.666 |
| 0.001 | 1,000 | 972 | 6.668 |
| 0.01 | 10,080 | 7,941 | 6.667 |

Zero failed jobs in 20,000 independent simulated jobs gives a one-sided 95% upper failure bound of approximately 1.50×10⁻⁴, not 10⁻⁵. At least 299,572 independent zero-failure jobs would be required for that empirical bound. Persistent faults cause confident false answers and are not repaired by repetition. The attached CPU microbenchmark is a batch matrix update, not an algorithm or hardware throughput benchmark.

### 7. Classical infrastructure and maximum throughput
For N nodes, total cycle τ, record S bytes and r shots per accepted local output, ideal shot rate N/τ, payload N S/τ, accepted local rate ≤N/(rτ). τ must include preparation, gates, both readouts, reset and any blocking. With 50 nodes and S=64 bytes:
| Cycle | Shots/s | Payload MB/s | Storage TB/day | Local outputs/s at r=15 |
|---|---:|---:|---:|---:|
| 10 μs | 5,000,000 | 320 | 27.648 | 333,333 |
| 100 μs | 500,000 | 32 | 2.7648 | 33,333 |
| 1 ms | 50,000 | 3.2 | 0.27648 | 3,333 |

Five 64 MiB buffers provide 320 MiB. At 320 MB/s the total ideal stall tolerance is 1.049 s, assuming balanced banks; each bank must enforce independent credits. Assumed aggregate effective DMA bandwidth 6 GB/s must be measured. Specify a 64-core-class server with 512 GB ECC initially, benchmark before upgrading. Keep raw samples in a finite retention ring, stream aggregated statistics to host, preserve calibration and rejected samples for audit. At 320 MB/s continuous logging requires 27.648 TB/day before compression; SSD endurance and sustained write speed must be tested. No physical full-cycle rate is known. At 500 nodes, 10 μs and 64 bytes, payload is 3.2 GB/s, but actual acquisition and processing may dominate.

### 8. Cost and procurement (USD; unquoted)
| Category | Planning ceiling |
|---|---:|
| 50 accepted crystal nodes and rejected material | 650,000 |
| Optical excitation and distribution | 250,000 |
| Detection and acquisition | 200,000 |
| Microwave/RF and magnets | 200,000 |
| FPGA control | 150,000 |
| Host and storage | 150,000 |
| Mechanical, environmental and safety systems | 150,000 |
| Engineering and validation | 450,000 |
| Contingency | 300,000 |
| Total | 2,500,000 |
A processed crystal allowance of $4,000–15,000 is hypothetical, not market evidence. At $8,000/attempt and 70% yield, expected direct cost of 50 accepted crystals is about $571,429 (50/yield × cost); the chance of obtaining fifty accepted units from a fixed lot requires a binomial procurement calculation. Require quotations for substrate, implant, anneal, metrology and packaging separately; avoid double-counting engineering. No cost superiority claim is justified.

### 9. Validation gates and falsification
G1: reproduce one NV electron–nuclear two-qubit register at ambient temperature, then validate target ¹⁵N configuration. G2: characterize all four basis states, Bell-state tomography, gate benchmarking, full-cycle latency and reset carryover. G3: calibrate readout using held-out data, quantify systematic and cross-node errors; reject false confidence. G4: ten-node simultaneous excitation and acquisition; test correlated laser noise and RF interference. G5: fifty-node 24-hour stress, measured DMA/SSD throughput, data integrity, overload recovery and sustained throughput. G6: compare representative end-to-end workloads against optimized classical CPU and GPU, equal accuracy and total energy/cost. Stop scale-up if the local register, readout or reset fails, or if the use case offers no defensible benefit. No physical gate has yet been passed by GENESIS itself.

### References
[1] Wu, Y. et al. (2019). A programmable two-qubit solid-state quantum processor under ambient conditions. npj Quantum Information 5, 9. https://doi.org/10.1038/s41534-019-0129-z

[2] Shields, B. J. et al. (2015). Efficient Readout of a Single Spin State in Diamond via Spin-to-Charge Conversion. Physical Review Letters 114, 136402. https://doi.org/10.1103/PhysRevLett.114.136402

[3] Cambria, M., Chand, S., Reiter, C. M. & Kolkowitz, S. (2025). Scalable Parallel Measurement of Individual Nitrogen-Vacancy Centers. Physical Review X 15, 031015. https://doi.org/10.1103/jdzq-jbfz

[4] Neumann, P. et al. (2010). Single-shot readout of a single nuclear spin. Science 329, 542–544. https://doi.org/10.1126/science.1189075

[5] Fraunhofer IAF. Epitaxy and processing of NV diamond. https://www.iaf.fraunhofer.de/en/customers/measurement-services/diamant-synthesis.html (supplier capability, not a quotation).

[6] Zhang, Q., Guo, Y., Ji, W., Wang, M., Yin, J., Kong, F., Lin, Y., Yin, C., Shi, F., Wang, Y. & Du, J. (2021). High-fidelity single-shot readout of single electron spin in diamond with spin-to-charge conversion (2021). Nature Communications 12, 1529. https://doi.org/10.1038/s41467-021-21781-5

### Data and code availability
The accompanying model.py and results.json provide reproducible numerical sensitivity tests; run `python model.py` with PyTorch 2.10 CPU. No experimental dataset is supplied. Optical counts, noise parameters, cycle times and costs must be replaced by measured or quoted values before design freeze.


### 10. Configuration control and requirements traceability
The reference design is a single EN module. Requirements shall be assigned identifiers, responsible subsystem, verification method, acceptance threshold and evidence artifact. R-01: isotope-resolved ODMR; R-02: independently controllable computational subspace; R-03: Bell fidelity lower confidence limit above 0.5; R-04: held-out four-input five-output readout; R-05: measured reset transition matrix; R-06: timestamped complete shot; R-07: independent hardware safety chain; R-08: no silent buffer loss; R-09: fail-closed admission; R-10: measured common-mode correlations before scale. Operational thresholds beyond the entanglement witness remain provisional and must be preregistered. Maintain requirements-to-test matrix, interface control document, versioned BOM, calibration database, failure log and change control. No design freeze without signed laboratory acceptance.

### 11. Numerical evidence and limitations
The archived LATE circuit H–CNOT–CNOT–H is identity in the ideal limit. It estimates a noisy deterministic classification channel; it does not measure entanglement fidelity. Basis encoding is idealized. Seed 20261209 yields sampled gate 25 us and cycle 245 us; seed 20261210 yields 20 us and 240 us. Different screening selections establish sensitivity, not an optimum. The original Bell circuit is distinct. QSW covers gate plus first mapping only. The optical spectator hazard is not measured. The likelihood stopping bound is conditional on the model and does not cover abstention. Preserve original outputs rather than overwriting them.
The optical-monitor supplement is a separate simulated diagnostic. Thirty-two reference probes at 100 us imply at least 3.2 ms overhead with parallel acquisition. A monitor can reject low photon flux before a job, but cannot recover rejected data or guarantee absence of drift after the check. Persistent state inversion is not cured by photon-count monitoring. Archived monitor results are supplied in r13/monitor_results.json; no new replay is claimed in this revision.

### 12. Experimental uncertainty and independent review
Report units, instrument calibration certificates, traceability chain, measurement bandwidth, systematic and statistical uncertainties separately, raw counts and rejected observations. Fit coherence envelopes with confidence intervals; compare models using reserved data. For tomography publish measurement settings, counts, estimator and bootstrap or other justified interval. For sequential decisions preserve time order, calibration identity and stopping rule; test conditional dependence before applying iid bounds. Record environmental temperature, magnetic field, laser power and charge-state indicators. Report failures and deviations from preregistration. Compare optimized classical baseline at equal task, accuracy and latency including overhead; report energy at the wall. No certification, peer review or collaboration is asserted.

### 13. Engineering safety and review gates
Use independent hardware emission inhibit and shutter, enclosure interlock, emergency stop, electrical protection and authorized laser-safety assessment. Document failure modes including loss of power, stuck shutter, FPGA lockup, detector saturation, DMA stall, reset carryover and shared-source drift. Fail safe on missing readiness; record the cause. Review applicable laser and electrical safety standards with the facility, not as a declaration of compliance. Preliminary design review before procurement; critical design review before fabrication; test readiness review before energization; acceptance review before replication. No purchase of fifty nodes is authorized by a numerical simulation.

### 14. Data availability, authorship and publication
This report is independent research. Code, archived outputs, seeds and audit corrections reside in the accompanying repository. Archive exact release commit, dependency lock, checksums and reproducibility logs; reserve separate DOI for EN and NN only upon deposit. Licenses and funding declarations require author confirmation. AI-assisted critiques are not peer review and are not relied upon as evidence. No fabricated GENESIS device or measured integrated error rate is reported.


## Part II — Construction engineering and critical path
Diego Alonso Kurilo | Carbon Quantum Lab | 2026-12-09
MODEL ONLY — TRL 2. Planning assumptions, not quotations, measured device performance or a certified construction design.

## 1. Scope and material specification
One addressable NV− electron (S=1) and intrinsic nitrogen nucleus; first reproduce the 14N precedent (I=1, select two levels), then qualify 15N (I=1/2) separately. Target electronic-grade single-crystal MPCVD diamond, 12C enrichment as optional target, nominal 3 x 3 x 0.5 mm subject to optical/mechanical design. [100] cut and [111] NV axis are distinct. Specify orientation, surface roughness, strain, nitrogen isotope and concentration, NV depth, optical charge stability and acceptance yield in RFQ. Do not impose unverified irradiation doses or annealing recipes: qualified facility selects implantation/irradiation, annealing, cleaning and polishing with material witness samples. Characterize PL, g2, ODMR, hyperfine, T1, T2*, Hahn echo and driven-sequence coherence. Reject unqualified nodes.
Mechanical stack: vibration-isolated optical table, nonmagnetic mounts (aluminium or titanium subject to magnetic survey), copper/gold CPW on low-loss dielectric, dielectric isolation, thermal sensor, strain-free sample holder, high-NA objective, dichroic and emission filter, shielded light-tight enclosure and cable strain relief. Verify magnetic cleanliness, thermal drift, focus stability and RF impedance; no final tolerances or drawings are claimed.
Optical chain: 532 nm source, AOM, power monitor, shutter, objective, NV fluorescence, collection filters, APD/SPAD, TDC. Optional SCC wavelengths subject to protocol. Nuclear information mapped onto electron by calibrated MW/RF, never direct nuclear fluorescence. FPGA triggers AOM/IQ/TDC, checks buffer credit and detector ready; host receives counts and rejection flags via DMA, classifies, updates likelihood and commands next shot. Independent physical interlock disables emission and closes shutter; trained safety officer validates hazard assessment. Reset both spins after measurement and measure carryover.

## 2. Physics and mathematics
In frequency units H/h = D Sz² + gamma_e B·S - gamma_n B·I + S·A·I + P Iz² + Hdrive/h. Signed gyromagnetic conventions must be declared consistently; P applies to 14N, not spin-1/2 15N. Full Hilbert dimensions 9 and 6, respectively; effective computational dimension 4 only after leakage characterization. Propagator U = time-ordered exp(-i 2π integral H/h dt). Open system: dρ/dt = -i[H,ρ]/ℏ + Σk (LkρLk† - {Lk†Lk,ρ}/2). Fit T1, dephasing and optical charge transitions separately, never infer them from a single echo.
QSW admission t_gate+t_map <= T2[-ln(Cmin)]^(1/beta) for a fitted stretched exponential; beta=1, T2=1000 us and Cmin=.97 gives 30.459207 us. It is a policy threshold, not a discontinuity. Nuclear survival q=1-exp(-integral lambda(t,P,B)dt) is a hypothesis requiring data. Poisson count likelihood p(k|s)=exp(-mu_s)mu_s^k/k! is only a provisional model; include rejection and measured dead time/afterpulse. K shall be estimated as a 4x5 row-stochastic conditional matrix; the archived simulations use 4x4. For independent calibrated outcomes, L_j=Σlog K[j,y]; accept when best exceeds all rivals by ln(3N/epsilon); for N=50 and epsilon=1e-5 threshold 16.523561. Conditional model guarantee is not hardware reliability. Reject drift, never force an outcome. Bell fidelity (1+<XX>-<YY>+<ZZ>)/4; lower confidence bound >.5 witnesses target-state entanglement. LATE identity circuit is not Bell tomography.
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
No taxes, import duty, new building, full cleanroom or long-term salaries beyond stated integration allowance. Obtain itemized RFQs before committing funds. Prior $45–135k was a preliminary allowance; this expanded scenario explicitly adds contingency. Full 50-node $2.5M remains an unquoted allocation, not a price. Facility access alternative: 200–500 billed hours × assumed $100–200/hour = $20–100k before sample fabrication, specialist quantum engineering and overhead; do not add to dedicated bench budget without removing overlapping work. Fraunhofer IAF offers diamond epitaxy and application lab access; prices and exact pulse access require inquiry: https://www.iaf.fraunhofer.de/en/customers/measurement-services/diamant-synthesis.html and https://www.iaf.fraunhofer.de/en/customers/measurement-services/applab-quantum-computing.html.
## 5. Acceptance and reproducibility
G1 material/ODMR/Rabi/coherence; G2 gates, leakage and Bell tomography; G3 held-out readout, reset, drift and complete cycle trace. G4 pilot 5–10 nodes, crosstalk/common-mode and safety; G5 50-node stress only if justified. Capture timestamped raw data, calibration versions, firmware commits, rejection reasons, instrument settings and uncertainty. Archive original LATE and sequential runs separately. No new physical experiment or full replay claimed in this annex. Stop if any gate fails.
## 6. Verified evidence anchors
Wu et al., npj Quantum Information 5, 9 (2019), https://doi.org/10.1038/s41534-019-0129-z — demonstrated ambient electron/14N two-qubit processor, not GENESIS.
Cambria et al., Physical Review X 15, 031015 (2025), https://doi.org/10.1103/jdzq-jbfz — publisher confirms this DOI; parallel interrogation of individual NV centres, not 108 two-qubit processors.
Zhang et al., Nature Communications 12, 1529 (2021), https://doi.org/10.1038/s41467-021-21781-5 — SCC readout precedent, not GENESIS calibration.


## Part III — Prospective experimental protocol
MODEL ONLY — TRL 2. Proposed acceptance criteria, not executed experiments. Qualified laboratory and independent laser/RF safety assessment required. No purchase or operating authorization.

## G1 — identify and control one register
Start with intrinsic 14N reference (Wu et al., doi:10.1038/s41534-019-0129-z); repeat separately for 15N. Record sample provenance, temperature, NV orientation, field vector, objective, measured optical power and detector model. Identify NV charge and single-emitter behavior using PL, background-corrected g2 and ODMR. Fit hyperfine-resolved spectra with uncertainties; include electron spin 1, nitrogen spin 1 (14N quadrupole) or 1/2 (15N). Measure electron and nuclear Rabi oscillations and calibrate pulse duration, frequency, amplitude and phase; quantify leakage. Ramsey, Hahn echo, T1 and actual circuit-sequence coherence are separate measurements. Acquire randomized, interleaved reference shots and report raw timestamps, pulse files and fit residuals. Stop if stable addressability or control is not established.

## G2 — gates, mapping, readout and reset
Prepare basis inputs 00,01,10,11 in randomized order. Map nuclear state onto electron before optical discrimination. Record photons, charge flags, detector saturation and explicit rejection. Estimate K[i,j]=n[i,j]/sum_j n[i,j] for five outcomes including reject; report multinomial uncertainty. Separate training and held-out acquisitions by time block. Sweep probe duration and power, measure nuclear flips conditioned on initial state and charge trajectory; fit candidate q(t,P) with uncertainty and compare held-out predictions. Characterize detector dead time and afterpulsing. Measure reset after every preceding basis state, using randomized transitions and readout-corrected uncertainty; report conditional error and dependence, not only average fidelity. Proposed carryover target <1e-3, not sufficient to certify iid errors at 1e-5. For Bell Phi+, measure XX, YY, ZZ; F=(1+XX-YY+ZZ)/4, with validated measurement corrections and confidence interval. Require lower confidence limit >0.5 and separately preregister operational fidelity threshold. Gate RB/interleaved RB requires appropriate assumptions; separately measure leakage. Timestamp preparation through DMA and durable storage; include calibration, abstention and reset overhead. Stop on failed mapping, unstable charge or reset.

## G3 — frozen held-out validation
Freeze candidate timings, likelihood matrix, monitor thresholds, calibration expiry and shot cap before held-out runs. Log calibration IDs; randomize known answers; record correct, incorrect and rejected jobs separately. Use independent time blocks to investigate drift and serial correlations. For iid zero failures the exact upper one-sided 95% bound is -expm1(log(.05)/n); 299572 jobs are required for 1e-5. Rejections must not be counted as successes. A per-node target of 2e-7 for 50-node joint error requires a separate reliability budget, including calibration uncertainty. Evaluate known-answer checks and optical monitors before acceptance. Recalibration invalidates old likelihood accumulation unless a justified conditional model is supplied. Stop on drift, persistent false confidence or unbounded carryover; no scale-up until results pass preregistered thresholds. Independent safety interlocks must disable emission physically, regardless of host software.

Data record: sample_id, isotope, calibration_id, sequence_id, previous state, prepared state, photon timestamps, outcome/reject reason, pulse timing, optical power, temperature, charge flag, reset test, hardware timestamps, software commit, raw data checksum. Publish failed runs and uncertainty along with successful runs. No NN performance transfer.

## Supplementary numerical archive
- [Optical monitor code](r13/monitor.py)
- [Optical monitor results](r13/monitor_results.json)
- [LATE source](late-qsw/late.py)
- [Sequential replay](sequential/replay.py)
- [Technical errata](ERRATA_20261209.md)
