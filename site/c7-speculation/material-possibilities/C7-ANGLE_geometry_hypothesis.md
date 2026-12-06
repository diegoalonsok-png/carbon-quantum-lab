# C7-ANGLE — angular geometry study plan

## Angles are physical variables, not magic constants
- 109.471°: ideal tetrahedral sp3 bond angle. Use as a crystallographic starting geometry where relevant.
- 54.7356°: magic angle satisfying 3cos²(theta)-1=0. It can cancel the secular component of a rank-2 dipolar interaction for a specified vector relative to a specified quantization axis. It is not a universal optimum for hyperfine coupling or defect orientation.
- Defect-axis / magnetic-field angle: controls Zeeman projections, state mixing and transition strengths.
- Defect-axis / nuclear-site vector angle: affects anisotropic hyperfine tensor projections.
- Bond angle / local coordination: affects orbital symmetry, strain and defect formation energy.

## Required sweeps
1. Relax the unconstrained structure first.
2. Sweep constrained local distortions around the relaxed structure; report energy cost.
3. Rotate external field relative to defect axis over the irreducible angular domain.
4. Calculate full hyperfine tensors for each candidate memory nucleus.
5. Calculate dipolar tensors separately; do not substitute a magic-angle argument for a hyperfine calculation.
6. Recompute electronic states and charge stability at each geometry.
7. Track eigenstates by overlap along a continuous path, including near-degenerate subspaces.
8. Optimize processor and vector sensor separately.

## Acceptance criteria
A geometry is only a candidate if it is structurally stable (or metastable with quantified barrier), has a stable charge state, an addressable electron spin, selected nuclear memories with calculated tensors, and survives finite-temperature spin/phonon/noise analysis. A high hyperfine value alone is insufficient.
