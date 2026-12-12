# Carbon Quantum Lab
### Design studies of NV-diamond quantum devices — hybrid diamond–graphene sensor and all-diamond NV-pair grid (C7)

**Diego A. Kurilo · Independent researcher · Buenos Aires, Argentina**

> **Theoretical design study.** The project has no laboratory: no device has been fabricated or measured. Device numbers are model outputs; component values are published measurements by other groups, cited on the site.

**Academic site:** [English](https://diegoalonsok-png.github.io/carbon-quantum-lab/site/index.html) (reference edition) · [Español](https://diegoalonsok-png.github.io/carbon-quantum-lab/site/index-es.html) (translation)

## 🔒 Mandatory continuity reference — 11 December 2026

Before modifying Carbon Quantum Lab, read the [master continuity guide](site/CARBON-MEMORIA-MAESTRA.md) ([web edition](site/carbon-memoria-maestra.html)). The author requests preservation of R14/LATE-QSW and all research tracks, not substitution by later readout comparators. [New integrity manifest](research/CARBON-CONTINUITY-LOCK.json); [pinned reference](https://github.com/diegoalonsok-png/carbon-quantum-lab/blob/d4270224ec1c13a301f6e062bfa3ad7975e97277/site/CARBON-MEMORIA-MAESTRA.md). Add dated research notes without modifying frozen files.

**Continuity addendum — 11 December:** [GENESIS Q→B, variable active modules and dual-wavelength optical acquisition](site/genesis-qb-20261211/index.html). Author specifies 1–50 active modules, two readout wavelengths per pair, classical CPU storage and independent reset. [Pinned addendum](https://github.com/diegoalonsok-png/carbon-quantum-lab/tree/db70c927593780684f4123363bef24e429b4e5cb/site/genesis-qb-20261211). No change to the frozen master guide.

**Optical validation addendum:** [Dual-channel spin readout and capture window — author proposal, external DOI evidence and executed timing engine](site/genesis-optical-validation-20261211/index.html). Two independently selective readout channels per EN pair are a hypothesis, not demonstrated simultaneous readout. Compare against SCC sequential mapping; preserve R14.

**Permanent research programme — periodic table and Cosmic Nucleogenesis:** [Public module](site/nucleogenesis/index.html) · [Preservation instruction](site/nucleogenesis/PRESERVATION.md). Keep the full atlas, pyramids, mathematical developments and code accessible independently of GENESIS updates.

## Current research reference — GENESIS DIAMOND EN (9 December 2026)

**Start here for new modular-computing work:** [EN research centre](site/genesis-en-research.html) · [Original motors and results](research/genesis100-20261208/README.md) · [Published engineering preprint V1, DOI 10.5281/zenodo.24992785](https://doi.org/10.5281/zenodo.24992785).

The EN prototype programme uses one NV electron and its intrinsic nitrogen nucleus, terminal optical measurement, classical CPU storage, active reset and adaptive stopping. The author requests optimisation within the first ten executions; the archived LATE study used a 50-shot cap. Do not substitute earlier NN parameters for EN. Start with one experimentally characterized module; fifty independent modules are not an entangled 100-qubit processor. MODEL ONLY / TRL 2.

The [NN numerical report v2](https://doi.org/10.5281/zenodo.24990329) and [C7-1 Route M](site/object-c7-1.html) remain separate research programmes. Both recent publication statuses were evidenced by author screenshots; exact deposited-file concordance remains pending. Preserve original papers, archived outputs and version identifiers.

**Historical C7 design state: v7.1** (site Sections 5.5–5.6). Window J ≥ 45 kHz; orientation addressing at about 17–18 MHz/mT with B = 3–5 mT along [111]; phosphorus doping with single-shot charge pre-selection; yield 0.29–0.33 per occupied site; first demonstration by molecular ¹⁵N₂⁺ implantation, with about ten coupled pairs expected from about 500 sites.

| Preprint / report (not peer reviewed) | PDF |
|---|---|
| Vertical NV pairs from δ-doped diamond for a room-temperature dipolar two-qubit gate (C7 v7.1) | [C7-vertical-pairs.pdf](publications/manuscripts/B-c7-vertical-pairs/C7-vertical-pairs.pdf) |
| Feasibility bounds for a hybrid NV-diamond sensor of a gate-tunable ABC-trilayer graphene channel | [hybrid-NV-graphene-sensor.pdf](publications/manuscripts/A-hybrid-sensor/hybrid-NV-graphene-sensor.pdf) |
| Technical note CQL-TN-2026-01: independent quantitative validation | [CQL-TN-2026-01-validation.pdf](publications/2026-12-03-validation-note/CQL-TN-2026-01-validation.pdf) |

| Version | Content | DOI |
|---|---|---|
| v1.1 | Hybrid NV / ABC-trilayer graphene chip (canonical design reference) | [10.5281/zenodo.24736372](https://doi.org/10.5281/zenodo.24736372) |
| v4 · C7 v2 | NV-pair grid with geometric confinement | [10.5281/zenodo.24767587](https://doi.org/10.5281/zenodo.24767587) |
| v5 · C7 v2.1 | Uncertainty, benchmarks, falsifiable predictions | [10.5281/zenodo.24776619](https://doi.org/10.5281/zenodo.24776619) |
| v6 · C7 v2.2 | Corrected: vertical pairs, n-type charge, orientation addressing | [10.5281/zenodo.24779842](https://doi.org/10.5281/zenodo.24779842) |

All versions: concept DOI [10.5281/zenodo.24736371](https://doi.org/10.5281/zenodo.24736371). Constructive route, process and cost: Section 5 of the site; `python3 validation/c7_v22_vertical_pairs.py`.

## Independent validation (3 December 2026)

Every quantitative claim is recomputed from physical constants and the deposited data, and compared with published measurements:

```bash
python3 validation/c7_validation.py       # C7: dipolar coupling, CZ time, error budget, J post-selection Monte Carlo, Stark, charge
python3 validation/hybrid_validation.py   # hybrid chip: stack, gate field, band gap vs kT, T2 vs literature, current field at the NV, drawings
python3 validation/c7_v22_vertical_pairs.py  # C7 v2.2 routes V1/V2/M, figures
python3 validation/c7_v6_engines_check.py   # check of the author's v6 engines
for m in Vertical Orientacion Carga Rendimiento; do python3 research/c7/v7/Simulaciones-C7-V7-$m.py; done  # corrected v7 engines
```

Results: `validation/results/` (JSON and SVG). The C7 CSV files in `research/c7/today/` are byte-identical to the Zenodo v4/v5 files (MD5 checked by the script). Citation metadata: [`CITATION.cff`](CITATION.cff).

---

## Historical README (web edition B.7)

# Carbon Quantum Lab
### Computational Research on Diamond–Graphene Hybrid Quantum Devices

**Diego A. Kurilo · Buenos Aires, Argentina · Diciembre 2026**

> **Investigación científica abierta.** Proyecto independiente, sin afiliación institucional. Publicación autorizada por el autor el 1 de diciembre de 2026. Resultados computacionales, no mediciones de un chip fabricado.

## Publicación científica · Zenodo v1.1

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24736372.svg)](https://doi.org/10.5281/zenodo.24736372)

Kurilo, D. A. (2026). *Diseño y simulación de un chip cuántico híbrido: diamante con centros NV y tricapa de grafeno ABC en arquitectura de tres placas*, v1.1. Zenodo. [10.5281/zenodo.24736372](https://doi.org/10.5281/zenodo.24736372).

[Registro Zenodo](https://zenodo.org/records/24736372) · Diciembre 2026 · Licencia del depósito: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Metadatos comunicados por el autor; el registro es la fuente autorizada. Diseño y simulación, sin prototipo fabricado. Eg, Isd y T₂ son resultados de modelo sintético, no mediciones. La licencia del sitio es independiente. La rama dev conserva el desarrollo v1.0.

**[Revisión científica B.1: correcciones, antecedentes y validación](research/scientific-audit-revB1.md)**

**[Portada académica HTML](site/index.html) · [Bitácora completa de la tarde](research/journal/2026-12-01.md) · [Historial de cambios](../../commits/main/)**

---


## Actualización — material recuperado de la tarde

**[Expediente reintegrado y auditoría científica](research/journal/2026-12-01-reintegration.md)** · [Paper final PDF transcrito](archive/2026-12-01/manuscripts/paper-final-pdf-extracted.txt) · [Dataset completo (2.000 filas sintéticas)](ai/chip/chip_dataset.csv) · [Código original y configuración](ai/chip/)

Se conserva el archivo integral binario local; los originales PDF/DOCX e imágenes todavía no están en GitHub. No confundir borradores y métricas sintéticas con resultados experimentales. El motor recursivo original está archivado, no en ejecución autónoma verificada.

**[Current cryogenic scope / Alcance criogénico actual](research/v14-cryogenic-scope.md)** · 0.3 K nominal target; no validated prototype.

## Research programme

Del modelo atómico al sensor híbrido criogénico: objetivo nominal propuesto 0,3 K. Funcionamiento integrado a temperatura ambiente no demostrado. La configuración de tres electrodos es una hipótesis de partida; se comparan alternativas sin imponer un resultado. La meta es un paper riguroso, un diseño abierto y un expediente constructivo reproducible.

## 01 — Fundamentos y programa de investigación

Diamante NV, grafeno y heteroestructuras; comparación de diseños y criterios de falsación.

- [Revisión bibliográfica](research/literature/2026-12-01.md)
- [Hoja de ruta de viabilidad](research/literature/feasibility-roadmap-2026-12-01.md)

## 02 — Física computacional y resultados

Ensayos documentados: 45 escenarios electrostáticos, 7 configuraciones electrónicas, 3 condiciones Hartree y 45 casos magnéticos. No son mediciones experimentales.

- [CQ-ES02 · electrostática — código](research/electrostatic.py)
- [CQ-ES02 · datos](research/results/cq-es02.json)
- [CQ-TB01 · bandas ABC — código](research/abc_bands.py)
- [CQ-TB01 · datos](research/results/cq-tb01.json)
- [CQ-H01 · apantallamiento — código](research/hartree_screening.py)
- [CQ-H01 · datos](research/results/cq-h01.json)
- [CQ-NV01 · campo magnético — código](research/nv_strip.js)
- [CQ-NV01 · datos](research/results/cq-nv01.json)

## 03 — Arquitectura, litografía y fabricación

Revisión dimensional; ningún plano ha sido liberado para fabricación.

- [Plano CQ-006 revisión D](engineering/CQ-006-revD-review.svg)
- [Auditoría constructiva](engineering/CQ-006-revD-review.md)
- [Documento de litografía · transcripción](archive/2026-12-01/manuscripts/lithography-pdf-extracted.txt)

## 04 — IA, PyTorch y modelos originales

Copias recuperadas y conservadas; el modelo sintético no valida el chip.

- [Configuración original](archive/2026-12-01/original/Chip-Config.json)
- [Configuración alternativa A](archive/2026-12-01/original/Chip-Config%20(1).json)
- [Configuración alternativa B](archive/2026-12-01/original/Chip-Config(1).json)
- [PyTorch original](archive/2026-12-01/original/Chip-Pytorch.py)
- [PyTorch copia A](archive/2026-12-01/original/Chip-Pytorch%20(1).py)
- [PyTorch copia B](archive/2026-12-01/original/Chip-Pytorch(1).py)
- [Motor recursivo original](archive/2026-12-01/original/Chip-Recursive.py)
- [Guía de integración](archive/2026-12-01/original/README-GITHUB.md)

## 05 — Manuscritos académicos

Versiones aportadas por el autor, sin correcciones silenciosas. Las transcripciones no sustituyen los originales binarios.

- [Paper completo · PDF transcrito](archive/2026-12-01/manuscripts/paper-pdf-extracted.txt)
- [Paper v01 · Word transcrito](archive/2026-12-01/manuscripts/paper-v01-docx-extracted.txt)
- [Paper v02 bilingüe · Word transcrito](archive/2026-12-01/manuscripts/paper-v02-docx-extracted.txt)

## 06 — Archivo de visores

Conservación histórica de interfaces; no evidencia de cómputo continuo.

- [Visor inicial](site/archive/carbon-quantum-lab-preview.html)
- [V02](site/archive/carbon-quantum-lab-v02.html)
- [V03](site/archive/carbon-quantum-lab-v03.html)
- [V04](site/archive/carbon-quantum-lab-v04.html)
- [V05 · interrogación científica](site/archive/carbon-quantum-lab-v05-inquiry.html)

## 07 — Propiedad intelectual y próximos pasos

Publicación científica abierta y defensiva elegida por el autor; no equivale a patente ni garantiza libertad de explotación. No hay solicitud de patente, prototipo físico ni validación experimental. Priorizar búsqueda de anterioridades, simulación independiente, compatibilidad litográfica, controles de ruido y carga NV, y revisión de especialistas.

**[Inventario de pendientes y decisiones](research/journal/2026-12-01.md)**. Se preservan los originales sin afirmar que la recuperación sea completa. Los binarios y datos no recuperados siguen pendientes.


## GENESIS-100 R54
[English machine article](site/genesis-100-article-20261208/index.html) · [Direct laser capture](site/genesis-direct-readout-20261208/index.html) · [DOI evidence](site/academic-evidence-20261208/index.html). MODEL ONLY / TRL 2.

**Prospective validation addendum — 12 December:** [EN timing sensitivity, exact statistical validation and common-mode failures](site/validation-bounds-20261212/index.html) · [Python](site/validation-bounds-20261212/audit.py) · [JSON](site/validation-bounds-20261212/results.json). Analytic bounds only; R14/LATE-QSW unchanged.
