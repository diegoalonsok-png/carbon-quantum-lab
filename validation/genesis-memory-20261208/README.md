# GENESIS memory R14–R17 — 2026-12-08
MODEL ONLY / TRL 2. Four physical spins, one protected logical qubit. No in-house measurements, no prototype, no validated moiré interface.
Original R14–R16 scripts and outputs retrieved from the conversation, preserving text and terminal newlines. R17 code and all 140 measured-in-simulation values are archived as CSV (transcribed from actual local execution; not experimental observations).
Install Python 3, NumPy, SciPy, CPU PyTorch. From this folder run:
```sh
python genesis_memory_test.py
python genesis_adaptive_r15.py
python genesis_r16.py
python genesis_r16_audit.py
python genesis_r16_robust.py
python genesis_r17_spacing.py
```
The R16 optimization regenerates stored pulse controls; numerical reproducibility may vary slightly with library versions. For a fast R17 replay use the archived R16 JSON controls directly, before regenerating earlier stages. R17 writes genesis_r17_spacing.json. CSV spacing=0 means no correction; otherwise readings=100/spacing. F is logical entanglement fidelity with ideal decoder. Total modeled phase time=50*148 us; physical optical, nuclear control and reset latencies are not fully accounted. No 99% robust result across all tested perturbations. R14/15/16 metrics are conditional and not directly interchangeable.
See ../../site/genesis-memory-r14-r17-20261208.html for bilingual scope and limitations. No change to canonical papers or Zenodo records.
