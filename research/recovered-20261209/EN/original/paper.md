# C7–GENESIS DIAMOND 100
## A room-temperature modular spin-qubit architecture: physical implementation, optical readout, statistical validation and engineering limits

**Diego Alonso Kurilo — Carbon Lab | Technical preprint, revision 1.1 | 8 December 2026**

**Status:** independent research proposal; not peer reviewed, not affiliated with Cambridge, Harvard or Yale. Numerical results are simulations, not hardware measurements.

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

The secular Hamiltonian in frequency units includes D S_z², electron and nuclear Zeeman terms, hyperfine S·A·I and control terms; the ¹⁴N reference also requires a quadrupole term. D≈2.87 GHz is the zero-field splitting, not necessarily the driven transition at applied field. A physical pulse-level Hamiltonian calibration is outstanding. The attached model implements effective two-qubit gates and phenomenological channels, not a full spin-1 Hamiltonian.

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

[6] High-fidelity single-shot readout of single electron spin in diamond with spin-to-charge conversion (2021). Nature Communications. https://doi.org/10.1038/s41467-021-21781-5

### Data and code availability
The accompanying model.py and results.json provide reproducible numerical sensitivity tests; run `python model.py` with PyTorch 2.10 CPU. No experimental dataset is supplied. Optical counts, noise parameters, cycle times and costs must be replaced by measured or quoted values before design freeze.
