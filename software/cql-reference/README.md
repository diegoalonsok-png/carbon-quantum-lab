# CQL Reference 0.1.0

Small research-software reference component, not a full quantum simulator or validated device. Historical engines are not replaced. No blanket software licence is assigned by this release; consult the rights holder before redistribution.

## Reproduction

From this directory, in an isolated Python environment:

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0
python -m unittest discover -s tests -v
```

The optional local installation command is `python -m pip install .`.

## Example

```python
from cql_reference import longitudinal_coupling, ideal_cz_time_us, pure_dephasing_favg
J = longitudinal_coupling([0,0,7.5], [0,0,1], [0,0,1])
print(J, ideal_cz_time_us(J))
print(pure_dephasing_favg(4,1,1800))
```

The distance unit is nm, the frequency Hamiltonian H/h is in MHz, time is in microseconds and spin matrices are dimensionless. The dipolar tensor uses a common Cartesian frame; the full spin-1 term is not a complete NV Hamiltonian. The ideal CZ duration excludes pulse overhead and does not suppress exchange. The dephasing channel assumes independent Markovian pure dephasing, without T1, leakage or control errors. Tphi is not interchangeable with measured Hahn-echo T2.

External experimental context: Balasubramanian et al., *Ultralong spin coherence time in isotopically engineered diamond*, DOI 10.1038/nmat2420; Dolde et al., *Room-temperature entanglement between single defect spins in diamond*, DOI 10.1038/nphys2545. Neither validates this particular C7 architecture or calibrates its noise model. The 52.07 MHz nm^3 prefactor is retained as a historical model input.
