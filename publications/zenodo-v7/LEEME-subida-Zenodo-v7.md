# Zenodo v7.1 — paquete listo para subir (lo sube el autor)

Zenodo → registro v6 (10.5281/zenodo.24779842) → **New version**. Subir estos archivos **sueltos, no en ZIP**:

1. `C7-vertical-pairs.pdf` — manuscrito B (marcar como archivo principal / preview)
2. `hybrid-NV-graphene-sensor.pdf` — manuscrito A
3. `CQL-TN-2026-01-validation.pdf` — nota técnica de validación
4. `c7-v7-engines.zip` — los seis motores v7 con sus CSV (solo código y datos van en ZIP)

## Metadatos

- **Resource type:** Publication / Preprint
- **Title:** C7 v2.3 — Vertical nitrogen-vacancy pairs from δ-doped diamond for a room-temperature dipolar two-qubit gate: a constructive yield analysis (with a hybrid NV/graphene sensor note)
- **Publication date:** fecha de subida
- **Creators:** Kurilo, Diego A. — Carbon Quantum Lab (independent researcher, Buenos Aires)
- **License:** CC BY 4.0
- **Keywords:** nitrogen-vacancy centre; diamond; dipolar coupling; delta doping; two-qubit gate; orientation addressing; charge state; graphene; hBN; quantum sensing
- **Version:** v7.1 (C7 v2.3)
- **Related identifiers:**
  - is new version of → 10.5281/zenodo.24779842
  - is supplemented by → https://github.com/diegoalonsok-png/carbon-quantum-lab

## Description (copy into Zenodo)

Theoretical design study; no device has been fabricated or measured. All device values are model outputs, and literature values are published measurements by other groups.

This version contains two manuscripts in REVTeX format and the corrected simulation engines.

(1) Vertical NV pairs from two nitrogen δ-doped layers 7.5 nm apart along [111]. The general secular dipolar coupling, with explicit NV axes, the measured δ-layer width and the exact NV ground-state Hamiltonian, gives these results:
- The yield is limited by the relative lateral offset of the two NVs.
- A coupling window J ≥ 45 kHz (supported by a measured pair at 55 kHz with T2 = 0.65 ms) admits 80% of aligned pairs at 2.5 nm lateral offset.
- Orientation addressing reaches 30 MHz from about 2 mT. Pairs with one aligned and one misaligned NV are coupled (J = 63–69 kHz at 2–3 mT from the full spin Hamiltonian) and individually addressable; a full two-spin calculation gives a modelled CZ fidelity of about 0.99 for such pairs.
- Phosphorus doping with single-shot charge pre-selection gives NV⁻ > 99% at 0.90–0.93 acceptance.
- The yield is 0.29–0.33 per occupied site and about 0.04 per written site; molecular implantation (route M) on a 23 × 23 array at 1 µm pitch (about 500 sites) gives about ten pairs with J > 45 kHz.
- The measured δ-layer width (σ = 1.51 nm per layer, 2.13 nm for the pair separation) is used, not an assumed sub-nanometre spread.
- The first falsifiable prediction is the 2.5 nm lateral offset.

(2) Feasibility bounds for the hybrid NV/ABC-trilayer graphene sensor of v1.1: field at the NV, integration time, gate-field margin, cryogenic requirement, shallow-NV coherence, optical quenching, fabrication order and synchronised AC readout.

The v7 engines correct the v6 engines as follows:
- angular factor and layer width added to the vertical-pair engine;
- closest-line separation added to the orientation engine;
- calibration, lever-arm range and post-selection added to the charge engine;
- a new integrated-yield engine that counts orientation once.

The v6 engines are kept unchanged in the repository.

AI-assistance disclosure: computations, figures and text were prepared with the assistance of an AI system (Claude, Anthropic) and reviewed by the author.
