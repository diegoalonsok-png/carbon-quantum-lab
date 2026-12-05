# C7 v0.5: conditional reaction-diffusion and sensor robustness

MODEL ONLY — Track B all diamond, TRL 2, zero fabricated or measured C7 devices. No new DOI or changed historical documents. Extends, rather than replaces, the six v0.4 modules. No exact C7 CAD available; the v0.4 finite-void geometry remains illustrative. The notch is between active regions in the proposed design, not a 14 nm void between the two centers of a 7.5 nm pair.

## Reproduce

From this directory, Python 3.12, install ../c7-chain-v04/requirements.txt. Then:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=../c7-chain-v04
    python ../c7-chain-v04/c7_chain.py > chain-results.json
    python c7_reaction.py > reaction-results.json
    python -c 'import json,c7_reaction as r; print(json.dumps(r.run(1.,24.,0.,1.,1.),indent=2))' > reaction-fine-reflect.json
    python c7_v05_checks.py

The workflow archives full generated JSON; selected-results.json contains selected locally reproduced fields.

## Physical assumptions

V diffuses; substitutional nitrogen N, structural NV complexes and divacancies V2 remain immobile. N+V->NV; 2V->V2. The latter consumes two vacancies. NV formation does not establish NV- charge. Common unknown concentration scale c_ref, L=8 nm, time in units of L²/D. Da_capture=k_cap c_ref L²/D, Da_divacancy=k_div c_ref L²/D. Dt=64 nm². Gaussian nitrogen fields at candidate sites (sigma=2 nm) and v0.4 conditional vacancy source are hypotheses, not a calibrated beam profile or implantation distribution. Exact local pair reaction splitting and conservative explicit diffusion with positivity CFL bound. Outer reflecting faces, notch reflecting or hypothetical discrete Dirichlet face (sink=2). Balances checked at each step: N+NV; V+NV+2V2+boundary loss. No pair yield. 18 parameter cases, 3 spatial and 3 temporal refinements, one finer 1 nm reflective case. The latter does not establish convergence of all geometries. No transport, EBIE etch kinetics or measured capture rate.

## Sensor and mechanics audit

16 tensor records, six components, principal values/axes, and free-DOF FEM equilibrium residual. Four candidate sites, two geometries and two mesh levels (4/2 nm); no new fine mechanical solve. Principal axes may not be unique at degeneracy. Independent NumPy spin-1 forward versus existing Torch/SciPy inverse, with fine-grid (2 nm) versus coarse-grid (4 nm) strain, extra synthetic symmetric strain and noisy lines. 100 trials per condition (800 total). Labelled lines and known local field branch; temperature sampled independently [-3,3] K and fitted. Same underlying spin Hamiltonian, not experimental validation or measured sensitivity. No linewidth/line-assignment errors or photon-count model. Unknown strain degrades inversion. FEM convergence, actual CAD, calibrated EBIE, beam transport, capture and surface rates, charge readout, optical lineshapes, and simultaneous 4-qubit dynamics remain outstanding.

No graphite or new fabrication assumptions. Results are conditional, not proof of viability.