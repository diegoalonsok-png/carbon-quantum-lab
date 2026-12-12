# Independent selected numerical and physical audit — 12 December 2026

Audited revision: `0464a5b6815ca1a163677eb89a377de39c9ebe06`. Internal computational audit, not independent human peer review, not experimental validation, not complete replay. Seven push workflows for the revision passed; the live HTTP audit job was skipped. Preserve all original scientific and Zenodo files and the site lock.

## GENESIS EN: exact independent multinomial enumeration
Used the archived four-by-four synthetic channel in site/genesis-qb-20261211/quantum_to_bits.py (blob 482a26820824654163da46dbf6ec1a49fe1ba2b0). Enumerated count vectors independently using probability masses and uniform priors, with fixed n, posterior threshold .9999. The original aggregate results reproduce.
| cycles | forced mean error (%) | coverage (%) | error among accepted (%) | unconditional failure to deliver correctly (%) |
|---:|---:|---:|---:|---:|
|7|0.1013179618|93.6896967321|0.0003860414|6.3106649488|
|8|0.0445698570|96.9145464803|0.0002235880|3.0856702090|
|9|0.0222766054|98.6999872894|0.0000961166|1.3001075776|
|10|0.0086561555|99.3404311797|0.0000633535|0.6596317560|

At n=10 forced per-input errors: 00 0.0111256934%, 01 0.0100350835%, 10 0.0069950991%, 11 0.0064687459%. Thus the pooled mean meets the .01% target under the synthetic model, but 00 and 01 do not. With rejection allowed, report conditional error and coverage together; unconditional failure includes rejection. The existing text already cautions that posterior confidence is not uniform by hypothesis. This is an additional quantitative clarification, not a new experimental claim or a retraction of the original aggregate arithmetic.

## Statistical and physical reference checks
- Exact zero-failure one-sided 95% limits for independent representative decisions: n=299, 2995, 29956, 299572, 2995731 for targets .01, .001, .0001, .00001, .000001. Four per-input bounds with simultaneous 95% Bonferroni confidence: 43819 per class. Zero errors in 20000 trials: upper bound .0001497753962. Synthetic trials do not certify hardware.
- Fifty independent modules at individual p=.0001: any-error probability .004987769577; with common failure .001: .005982781807. No independence extrapolation without data.
- GENESIS EN exponential envelope: T2 minimum 984.923853159 us for 30 us and amplitude .97. Nominal 1000 us leaves .459207485 us. Not gate fidelity.
- GENESIS NN R65.1 independent dictionary-state Markov recursion, 15 reads/bit, 0.75 ms, Poisson bright/dark, assumed map and conversion flips: worst-node .999982827626; 50-node .99914174245575 at q=1e-6. Illumination-dependent q=1.499999625e-6 gives .99874885168007 at same point. Partial cycle 25.527 ms. No full pulse optimization replay or physical calibration.
- C7 exact binomial yield: P(X>=64) at N=7901, p=.0081 = .516731637626; at 4624 and .0081 = .0000460266464; at 4624 and .014 = .553620083701. Exactly one aligned orientation .375, at least one .4375. These are different events under equiprobable independent assumptions.
- C7 physical constant: D0=52.040012366 MHz nm^3 for g=2.0023, vs historical 52.07. At 7.5 nm parallel collinear with historical D0: |J|=246.850370370 kHz, tCZ=2.025518533 us, ideal 45 kHz distance limit 13.227213185 nm; magic angle 54.735610317 deg. Not mixed-axis C7-1. Gaussian independent layers: FWHM 1.6/3.55 nm implies distance sigma .960897927/2.131992276 nm, acceptance 6–9 nm .881485662/.518297704 under mean 7.5 nm.
- C3/C4: 135+6075+324+189=6723 model evaluations, not samples. From rounded 85.76 nA and 10 mV R<=116.6045 kohm; 12 independent equal sensors for 11.77s to 1s ideal scaling. Rounded 8.64 nT/sqrtHz implies 43.2 nT for SNR=5 in 1s, consistent with the unrounded source 43.22 within rounding. No transport or noise calibration.
- C5: epsilon_r=5.7, 1 um², 50 nm, 100 MHz, 10 mV: C=1.009377411 fF, Ipk=6.34210532 nA, Xc=1576.76347 kohm. Classical ideal geometry only.
- C6: 419.5/2.1=199.7619 ratio of assumed times, not measured coherence improvement.
- hBN P20: 864 grid combinations; ideal three-bit independent phase error p=.015 gives 3p²-2p³=.00066825; common triple-Z error not corrected by that code. No fresh full 864-channel rerun, no demonstrated interface.

## Cosmic Nucleogenesis: full derived-observable table comparison
The OpenMC copy of AME2020 mass_1.mas20.txt fetched at blob ce12b2c4a574ecbe64344d03d7e5183f8dcab143, identical to the blob named by the original benchmark. Independent JavaScript fixed-width parse extracted 2550 finite, non-extrapolated mass entries. For all nonempty fields in archived ame2020_observables.csv (2548 rows), recomputed from atomic mass excess in keV:
| quantity | matched values | max absolute difference (MeV) |
|---|---:|---:|
| Sn |2393|4.9999995255e-9|
| S2n |2301|4.9999986373e-9|
| Qalpha |2377|4.9999997476e-9|
Total 7071 fields; agreement at eight-decimal MeV CSV rounding. This is reproduction against the named evaluated mass input, not independent measurement or fresh AME2026 comparison.
The archived official-comparison CSV also contains 7071 rows. Stored residual maxima .00096/.00102/.00097 keV and counts agree with its summary. **Export precision issue:** source ame2020_official_comparison.py formats columns with six significant digits. For Fe-67 S2n displayed 10633.2 versus 10633.1 keV, stored residual .00012 keV; difference between subtraction of rounded columns and stored residual .09988 keV. 7049 rows differ by more than 1e-5 keV using the rounded columns. This is not evidence of a wrong underlying mass computation. To resolve, regenerate from full-precision official reaction tables, preserve existing CSV, add a versioned high-precision export and test residual equality at declared tolerance. Official reaction table bytes and full covariance have not been re-fetched here. Diagonal uncertainty is only an approximation; archive summary shows ratios up to 141.427 for Qalpha. AME2026 comparison remains pending. Original annex unchanged.

## Method references and outstanding work
NIST exact binomial confidence limits: https://www.itl.nist.gov/div898/software/dataplot/refman2/auxillar/exacbici.htm. Nielsen average gate fidelity relation (CPTP scope): https://doi.org/10.1016/S0375-9601(02)01272-0. NV pair precedent: https://doi.org/10.1038/nphys2545. AME2020 I/II: https://doi.org/10.1088/1674-1137/abddb0 and https://doi.org/10.1088/1674-1137/abddaf. These references support methodology/components, not integrated Carbon hardware.

No complete audit of every equation, 264 historical engine inventory entries, numerical result, figure, manuscript or experimental reference has been completed. Prioritize full reruns with original data, physical constants and uncertainty, independent solvers, dimensional audit, per-claim source concordance, all translated tables, and external specialist review. Keep frozen site tree unchanged during this initial audit. No target academic score claimed.
