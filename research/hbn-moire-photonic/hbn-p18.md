# GENESIS HBN-P18 | Timed algorithm and memory benchmark
8 December 2026 — Carbon Quantum Lab — TRL 2; conditional numerical model only.

## Reproduce
Python 3, PyTorch 2.10 CPU. All three scripts in the same directory:
`python hbn_p18.py` regenerates CSV, JSON and console output. `hbn_p8.py` and `hbn_p11_repeat.py` are dependencies from earlier stages.

## Scope
105 scenarios: two-qubit Grover (marked 11, one iteration); Deutsch–Jozsa with balanced f(x)=x and constant f(x)=0 (measure query); mirror circuits of 10,40,100 layers. Each mirror layer has two sequential finite MW rotations and one effective echo CZ; inverse blocks undo the ideal forward circuit. The mirrors are synthetic error-accumulation tests, not useful algorithms or Willow circuits. Initial ideal targets checked. All circuit channels checked for Choi PSD and trace preservation; six paired 32/64-step refinements meet absolute .002 tolerance in Favg, success and state overlap. Exact virtual Z, calibrated nominal spectator phase, finite selective MW and effective echo CZ from P8; cross-tone/flip-flop during echo not included. No claim of full physical Hamiltonian. Negative rotations via target Z conjugation. T1e=100us, effective T2e=.2/1/38/100us; 38us under DD in precedent does not establish gate-compatible T2. Additional independent MW Pauli fault .001 (or .0001 at T2=100us). Fixed nominal 3nm, ESR 160MHz, Rabi16MHz, echo50MHz. Init independent X error .001. Readout independent bit errors 1% or 10%, not measured photon statistics. No prep/readout wall-time, RF protection, QEC, measured hyperfine or actual concurrent electron control.

Matched pause budgets 11/44/110us; no pause case and electron idle control. Local memory uses explicit four-spin P11 finite exchange, ideal reset 1us with nuclear phase-flip probability .0001, Aeff5MHz, transfer error .001, fresh ideal nuclear ancillas per access (reset/preparation overhead not modeled beyond electron reset), T1n=1000us/T2n=162us, exponential idle and no RF. Diamond scenario uses independent one-qubit depolarizing access (F=.95 or .995 per direction) and effective T1/T2=1s, latency 1us/direction, transit error included in F. No hardware interface. Access counts one or five in depth tests, evenly distributed by elementary gate index. Idle control matches duration and schedule for each comparison. Favg relative to ideal unitary excludes SPAM; success includes init and optional independent readout. All quantities are not interchangeable.

## Results (T2e=38us, no pause)
|Circuit|Gate duration us|MW|CZ|Favg %|Success before read %|Success after 1% read %|
|---|---:|---:|---:|---:|---:|---:|
|Grover|.7388|10|2|95.3427|96.6220|94.7285|
|DJ balanced|.3694|6|1|96.9974|97.4753|96.5258|
|DJ constant|.0781|4|0|98.7146|99.0743|98.0928|
|Mirror10|2.9127|20|10|81.3107|83.0900|81.5655|
|Mirror40|11.6506|80|40|36.3253|39.7660|39.3399|
|Mirror100|29.1265|200|100|26.8340|33.5300|33.3383|

44us pause Grover: electron idle 36.7772% success after 1% read; local memory 72.0174%; hypothetical diamond .95 70.7513%; hypothetical diamond .995 91.9761%. At T2e=.2us Grover no pause drops to 26.352%, balanced DJ 58.320%. At 100us effective T2e and reduced additional MW error, mirror10/40/100 success after 1% read 86.630/44.458/41.710%. Memory helps during pauses, cannot restore errors accumulated during computation. Next isolate coherent echo/selective errors and optimize actual two-tone controls; compare full microscopic hyperfine and reset/readout models when data exist. No TRL advancement. Separate from GENESIS DIAMOND R14.
