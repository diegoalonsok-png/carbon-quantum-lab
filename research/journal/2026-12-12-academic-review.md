# Academic review and evidence-readiness register

12 December 2026 · Carbon Quantum Lab · Independent research.

This is an internal editorial and methodology assessment, not independent peer review. It supplements, never replaces, the frozen scientific edition at `c49360a3fa913d9b88fdc36cfe68c6250a39ebf1`. No hardware was fabricated or measured by CQL in the studies assessed. The device design status is TRL 2. Nuclear astrophysics remains a distinct research programme.

## Audit evidence

The consolidated revision passed five GitHub workflows: GENESIS research lock, numerical reproducibility, homepage design lock, Carbon continuity integrity and CQL site audit. The site audit static job passed both check_site.py and maintain_site.py; the live HTTP job was skipped. These checks establish the scope tested, not experimental validity, complete archive recovery, DOI resolution or successful live deployment. The indexed public copy available during this review was an older C.2 edition; direct priority-page and Zenodo retrieval could not be confirmed.

## Scientific dossier structure

For every research programme retain the full manuscript, figures, equations, units, data and original version history. Add a concise structured abstract, testable hypothesis, experimental precedent, explicit model assumptions, uncertainty analysis, negative controls, acceptance and stopping criteria, limitations, references, and reproducibility statement. DOI assignment must distinguish CQL deposits, external published studies and unpublished variants; do not attribute the same DOI to an unrelated investigation. Verify publisher metadata, scope, exact record version and deposited file hashes before marking concordance complete.

## Evidence matrix

| Research | Scientific antecedent (DOI) | Scope and next evidence |
|---|---|---|
| Diamond–Graphene | [NV graphene current imaging](https://doi.org/10.1126/sciadv.1602429); [ABC trilayer gap](https://doi.org/10.1038/nphys2102) | Component precedents; measure optical response and magnetic current signal in the proposed stack. |
| C7-1 | [Molecular implantation](https://doi.org/10.1103/PhysRevB.88.201201); [NV pair entanglement](https://doi.org/10.1038/nphys2545) | Run 0: characterize yield, charge and Hahn coherence; suspend gate stage if median T2 <100 µs. |
| C7-Ring / C7-64 | Same component literature as C7-1 | Distinct proposals for independent sensors/pairs; no coherent large register established. |
| C7 Angle-Notch | [Spin-strain interaction](https://doi.org/10.1038/ncomms5429) | Test actual dipolar geometry and strain; no shielding or thermal barrier claim. |
| GENESIS EN | [Ambient two-qubit NV processor](https://doi.org/10.1038/s41534-019-0129-z); [spin-to-charge readout](https://doi.org/10.1103/PhysRevLett.114.136402) | Priority: two-spin computation, terminal laser readout, classical CPU recording, reset and repeat. Characterize coherence during each run and decision error separately. |
| GENESIS NN | [Nuclear spin register](https://doi.org/10.1103/PhysRevX.9.031045) | Two nuclei mediated by electron; characterize control, spectator disturbance and optical survival. |
| Sequential readout | [Adaptive readout](https://doi.org/10.1103/PhysRevX.6.011017) | Calibrate readout distributions, charge kinetics, dependence and stopping rule. |
| hBN–Moiré | [hBN coherent spin control](https://doi.org/10.1038/s41563-024-01887-z); [hBN nuclear spins](https://doi.org/10.1038/s41586-025-09258-7) | Separate exploratory interface; coherent transfer to diamond remains unverified. |
| Cosmic Nucleogenesis | [AME2020 evaluation](https://doi.org/10.1088/1674-1137/abddb0); [mass tables](https://doi.org/10.1088/1674-1137/abddaf) | Independent analysis against evaluated nuclear data; preserve all original research. |

These are literature precedents cited in the programme dossiers, not experimental confirmation of the proposed integrated systems. Direct record/file concordance for every CQL deposit remains open, notably GENESIS EN reference 24992785. C7 v8 (24788459) and erratum v14 (24832293) apply to C7; NN and sequential studies have separate deposit references.

## Priority statistical validation

The target is 99.99% decision correctness for a specified reproducible outcome, not physical coherence restoration or generic quantum-state fidelity. For zero observed failures in independent, identically distributed representative trials, the one-sided 95% exact binomial upper limit is 1 − 0.05^(1/n). To bound error at 10^-4 requires at least 29,956 trials with zero failures. This is an illustrative validation bound, not an achieved result; common-mode error, selection and dependence must be handled separately. Measure T2, gate fidelity, readout confusion matrix, initialization and reset errors separately. A repeat limit and inconclusive outcome must be preregistered.

## Outstanding release gates

1. Compare all recovered original PDF, TeX, ZIP, SVG and numerical files with repository and version-specific deposit manifests using cryptographic hashes. Do not declare completeness based on filenames.
2. Verify DOI metadata and exact file concordance. Preserve the original and cite corrections; do not invent a DOI for an unpublished variant.
3. Re-execute recovered engines in isolated environments, record dependencies, seeds and numerical tolerances; preserve failures, assumptions and negative results.
4. Independently review physics, mathematical derivation, numerical convergence and experimental protocols. Seek specialist external review and laboratory collaboration; no claim of institutional endorsement.
5. Verify the public desktop/mobile deployment, link targets, accessibility and indexability without rewriting the frozen design. Reassess academic quality after evidence gates pass.

Editorial quality target 9.75/10 is an aspiration, not a validated score. This register is an additive academic supplement; no site content is removed or modified.
