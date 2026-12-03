# C7 v7 engines (corrected versions of the author's v6 engines)

The v6 engines in `../v6/` are kept unchanged. Run each script with `python3 <script>`; it writes a CSV next to itself. Seed 20261203. All results are MODEL outputs.

| Engine | v6 → v7 change |
|---|---|
| `Simulaciones-C7-V7-Vertical.py` | General dipolar coupling with NV axes; measured δ-layer width (scenarios 0.5/1.0 nm); aligned vs random-axis routes; windows 150–400 and 45–400 kHz; addressable fraction |
| `Simulaciones-C7-V7-Orientacion.py` | Closest-line separation from the exact ground-state Hamiltonian (≈17 MHz/mT, not 37.3); field noise, 1° misalignment, strain |
| `Simulaciones-C7-V7-Carga.py` | Intrinsic calibrated to 75 % at 0 V; lever arm 0.05–0.25 eV/V; single-shot pre-selection (F = 0.90–0.99) |
| `Simulaciones-C7-V7-Rendimiento.py` | Integrated yield with compatible factors (orientation counted once); routes V1 and M |
