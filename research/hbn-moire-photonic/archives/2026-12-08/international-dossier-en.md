# GENESIS hBN — International technical dossier

Checkpoint CQL-HBN-P20-20261208T140255Z · 8 December 2026, 14:02:55 UTC (11:02:55 ART). English editorial record 14:08:10 UTC. Frozen source commit 2e567deb0d898af179b92135a3133b92eaf1b4cd. TRL 2; no device or calibrated interface.

## Abstract
GENESIS investigates a hypothetical room-temperature hybrid quantum architecture: carbon-related electron-spin defects in twisted hexagonal boron nitride (hBN) for processing, and nuclear spins of carbon-13 in isotopically purified carbon-12 diamond for storage. The moiré superlattice is a candidate electrostatic tuning environment, not itself a qubit register. The proposed three-layer geometry (+θ/0/−θ) and selective spin addressing are unverified. The control baseline is optical initialization/readout and microwave rotations; all-optical control remains exploratory. A coherent intermaterial interface has not been demonstrated.

## Methods
The historical numerical models use density matrices, Lindblad evolution, finite-pulse control, continuously correlated Ornstein–Uhlenbeck trajectories, and Pauli channels. P20 compares bare transmission, encoding after arrival, and encoding before transmission. The phase repetition code α|+++⟩ + β|---⟩ protects one logical qubit against a single physical Z error; it cannot correct general errors. Classical XOR syndromes identify parity discrepancies without revealing the unknown logical amplitudes. Encoding is not cloning. Three parallel quantum carriers are assumed, not constructed.

## Selected results
| Stage | Cases | Result | Conditions |
|---|---|---|---|
| P18 | 105 | Grover, no pause: 94.7285% success | Effective T2e=38 µs; 1% readout bit error; not acquisition timing |
| P18 | same suite | Grover, 44 µs pause: 36.7772% idle / 72.0174% local / 91.9761% hypothetical diamond | Diamond access fidelity 99.5% each direction |
| P19-M | 360 | At 1 s: 96.001% encoded vs 78.191% bare average memory-channel fidelity | Assumed T1=100 s, T2=1 s; selected cadence, ideal terminal recovery |
| P20 | 864 | At 44 µs: 99.636% encoded vs 98.028% bare average channel fidelity | Assumed 99% Z-biased faults, link Favg=.99, three carriers; mixed noise worsens to 95.979% |

## Required experiments
- M0: Identify defect, spin, charge, optical contrast, T1, Ramsey and echo.
- M1: Measure moiré tuning of spin and optical frequencies against untwisted controls.
- M2: Characterize single-defect gates, spectator errors, linewidth and detuning.
- M3: Identify paired defects and measure signed interaction tensor and entangling gate.
- M4: Measure nuclear coherence under matched optical reset, RF control and idle exposure.
- P21: Compare candidate physical hBN–diamond interfaces, derive a microscopic Hamiltonian, account for loss, heralding, finite transfer times and syndrome gates; test arbitrary-input channels before integrating P18 circuits.

## References
- Twisted hBN electrostatic potential. Nature Materials 23, 65–70 (2024). https://doi.org/10.1038/s41563-023-01637-7. Electrostatic moiré potential, not ESR addressing.
- Individual nuclear spin control in hBN. Nature 643, 943–949 (2025). https://doi.org/10.1038/s41586-025-09258-7. Local carbon-related defect, not a hybrid interface.
- Room-temperature quantum bit memory exceeding one second. Science (2012). https://doi.org/10.1126/science.1220513. Protected diamond nuclear memory, not T1=100 s.
- Repeated quantum error correction on a continuously encoded qubit. Nature Communications 7, 11526 (2016). https://doi.org/10.1038/ncomms11526. Active diamond QEC, not a 300 K hybrid link.

Full catalogue: https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/2e567deb0d898af179b92135a3133b92eaf1b4cd/research/hbn-moire-photonic/archives/2026-12-08/checkpoint-110255-art.json. Download frozen sources: https://github.com/diegoalonsok-png/carbon-quantum-lab/archive/2e567deb0d898af179b92135a3133b92eaf1b4cd.zip. Historical records and original Spanish text are retained. No new numerical execution. Distinct metrics must not be conflated. No institutional endorsement.
