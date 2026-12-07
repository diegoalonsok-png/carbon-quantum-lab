# R14.0 external audit response — 2026-12-07

MODEL ONLY · TRL 2. No device fabricated or measured.

User-supplied external audit assigns global 3.5/10, reproducibility 2/10, manufacturing 2/10. Not peer review. Main blockers: selectivity, electronic coherence assumptions, two-NV gate fidelity, shared physical state and deterministic fabrication. Retain four-NV research as exploratory; prioritize one NV with local nuclear register. Optical inter-module links remain a proposal.

A new Python/SciPy local run evaluated a six-dimensional spin-1 electron + spin-1/2 nucleus density matrix (72 rows), and a separate 64-coset five-qubit Pauli model (270 rows). Electronic T2 1/2/5 ms, nuclear sensitivity 10 ms/1 s, ideal SWAP, hypothetical optical reset Z channel; no actual optical levels, ancilla circuits or measured device parameters. Five-qubit model uses 20 us cycle, 8 us syndrome idle, 1% syndrome bit error, assumed 1/10/20 us decode latency, correlated pair fault .0001, fixed noise-matched vs standard decoder. No physical QEC or temporal adaptive decoder.

At assumed 10 us decoding, best strict identity + zero syndrome by horizon for noise-matched fixed decoder:
| Electronic T2 | 100 | 1000 | 10000 |
|---|---:|---:|---:|
| 1 ms | .76417282 | .28330990 | .24014900 |
| 2 ms | .82010885 | .32814649 | .24014901 |
| 5 ms | .87603755 | .44510993 | .24023061 |

Best interval chosen retrospectively per horizon; no prospective performance claim. Separate memory model, T2n=1 s, T2e=2 ms, mean six-state fidelity at 1000/10000 resets: no extra reset Z .993400/.939577; Z=.0001 .934168/.703594; Z=.005 .666681/.666667. These are model outputs only. CPU lookup median ~180 ns, not total feedforward latency. Exact deterministic calculation, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. Source and full JSON generated locally; repository upload pending.

Historical R2–R13 results require independent execution and provenance checks. Do not interpret earlier execution assertions as independent reproducibility. No claims of hardware performance. Do not double count dephasing already included in QEC channels.

Minimum lab protocol: characterize one [111] NV in enriched 12C CVD and identified 15N or 13C separately; calibrate ODMR, hyperfine, T1/T2, charge and SPAM; prepare six nuclear cardinal states; randomized idle/MW-only/reset arms with matched elapsed times; compare 0/1/10/100/1000 resets, check electronic reset and nuclear tomography jointly, report unconditional survival, errors, erasures and confidence intervals. Initial 99% process fidelity screen is not sufficient for persistent computation. No post-selection as substitute for memory.

Verified component references: Fuchs DOI 10.1038/nphys2026 (88±6% storage, 120 ns); Maurer DOI 10.1126/science.1220513 (nuclear memory >1 s); PRX DOI 10.1103/PhysRevX.15.021069 (96±2.5% ambient two-electron gate). No integrated C7 validation.
