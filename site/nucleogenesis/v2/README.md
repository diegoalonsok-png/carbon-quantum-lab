# Cosmic Nucleogenesis — v2.0 research annex (2026-12-11)
Author: Diego A. Kurilo. Status: exploratory numerical benchmark; no new physical law established.
This annex leaves v1.9 and main unchanged.

## Provenance
AME2020 mass_1.mas20.txt, source copy from OpenMC: https://github.com/openmc-dev/openmc/blob/develop/openmc/data/mass_1.mas20.txt
Git blob ce12b2c4a574ecbe64344d03d7e5183f8dcab143, 472648 ASCII bytes. Official source: https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt. Official data should be used for the independent reproduction and hash comparison.
- Huang et al., Chinese Physics C 45 030002 (2021), https://doi.org/10.1088/1674-1137/abddb0
- Wang et al., Chinese Physics C 45 030003 (2021), https://doi.org/10.1088/1674-1137/abddaf

## Methods
3558 nuclide records; 1008 extrapolated (# in mass or its uncertainty) excluded; 66 other records excluded (including A<16 or N/Z<1); 2484 evaluated masses used, maximum Z=110. Evaluated does not mean each nuclide was directly weighed.
Nuclear binding target in MeV = (Z*7288.971064 + N*8071.31806 - atomic mass excess in keV)/1000 - B_e(Z) + Z*13.598434e-6.
B_e(Z)=(14.4381 Z^2.39 + 1.55468e-6 Z^5.35)/1e6 MeV (AME2020 II, eq. 2).
Five liquid-drop terms: A, -A^(2/3), -Z(Z-1)/A^(1/3), -(N-Z)^2/A, pairing (+/-/0)/sqrt(A).
Nuclear magic proximity features exp(-distance/3) for N and Z with centers 2,8,20,28,50,82,126; phenomenological, not microscopic nuclear shell corrections.
Electronic proxies: period index and exp(-distance to nearest noble gas Z/3), not calculated orbital energies.
Equal-parameter control: replace both electronic proxies with Z/100 and (Z/100)^2.
Unweighted least squares; train on four contiguous Z blocks and hold out the fifth; pooled out-of-fold RMSE in MeV.

## Executed numerical results
The full table was processed in a JavaScript numerical runtime with scaled normal equations and pivoted elimination; the accompanying Python/NumPy reproduction uses a more stable least-squares solver and is provided but has not yet been independently executed against the full file.

| Model | Pooled RMSE (MeV) |
|---|---:|
| Liquid drop | 4.401547 |
| + Nuclear shell proxies | 3.818736 |
| + Electronic indicators | 3.706485 |
| + Smooth Z control (instead of electronic indicators) | 2.799489 |

| Held-out Z | n | Liquid drop | Nuclear shell | Electronic proxies | Smooth Z |
|---|---:|---:|---:|---:|---:|
|1–22|279|5.701121|6.541259|6.098611|4.582670|
|23–44|546|3.530748|2.630685|3.060297|1.338083|
|45–66|691|3.751960|2.952844|3.426107|1.998556|
|67–88|710|3.776673|3.059899|2.321661|2.629266|
|89–110|258|6.931274|5.510500|5.094765|4.385646|

The electronic proxies improve the nuclear-proxy benchmark by 2.94% but lose to the equal-complexity smooth-Z control, whose RMSE is about 24.47% lower than the electronic model. Therefore no independent electronic effect has been identified. The comparison is exploratory and uses simplified nuclear models, not modern microscopic state-of-the-art mass predictions. No causal inference or measured charge-state effect follows from this experiment.

## Energy-scale comparison
The AME approximation yields total electronic binding of neutral uranium 762.670 keV and a U–Pa electronic binding difference of 21.210 keV. This is an atomic-mass contribution, not a direct alteration of nuclear binding or an ionization-dependent measurement. Along an isotope chain at fixed Z, the model electronic correction is constant; it cannot create an N-dependent shift. Isotope shifts, ionization-dependent decay channels and nuclear-electronic interactions require separate data and models.

## Reproduce
Download the official source above, install numpy, and run:
`python ame2020_benchmark.py mass_1.mas20.txt > results.json`
Verify source hash, selected record count and all fold scores. Next: compare against modern nuclear mass models; use charge-state experiments and isotope-shift data for causal tests; separate stellar abundance inference from mass-systematics inference. Main remains untouched pending review.


## Update 11 December 2026 — Python reproduction executed (CNL-R02)
The Python engines in this folder were executed on the full mass table (same Git blob) and reproduce the JavaScript results above exactly (fold RMSE differences below 5e-7 MeV). The derived observables were validated against the evaluated AME2020 tables rct1/rct2: see `technical-note-R02/` and `ame2020_official_comparison_summary.json`. The text above is kept as the original record.
