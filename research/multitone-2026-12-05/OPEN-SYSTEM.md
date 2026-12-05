# Four-qubit open-system reference models

Supplementary numerical studies, 5 December 2026. MODEL ONLY, no measured device, no new DOI. Downward-only model is the zero-temperature relaxation reference, not room-temperature NV physics. The thermal model applies local detailed balance to a projected two-level transition at a hypothetical gap of 2870 MHz and temperature of 300 K. T1 = 5000 us, T2 is residual Markovian coherence, not T2*. Thermal equilibrium is for the local dissipator, not a full interacting or driven Gibbs state. Both assume perfectly selective finite rectangular pulses, synthetic projected ZZ couplings and offsets. No hyperfine, spin-1 leakage, charge loss, exchange, correlated noise or driven-bath calibration. The global-drive RWA study is a separate coherent model; fidelities must not be combined as if one integrated channel.

15 cases per model. Local rerun: exact fidelity agreement with previous archived values. User-reported Gemini reproductions of both models are AI cross-checks, not independent human peer review. Trace and Choi checks are numerical tests within floating-point tolerance.

Run with the requirements in this directory:
```
OPENBLAS_NUM_THREADS=1 python c7_four_qubit_lindblad.py
OPENBLAS_NUM_THREADS=1 python c7_four_qubit_thermal.py
```

Published JSON reserializes the archived numerical records; byte identity with original JSON formatting is not claimed.
