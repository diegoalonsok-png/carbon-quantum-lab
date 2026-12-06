import numpy as np
from c7_rt_spin12 import hamiltonian,spectrum,transitions,finite_gaussian_rwa,SOPS,N15,N13

def test_hamiltonian_is_12x12_hermitian():
    H=hamiltonian()
    assert H.shape==(12,12)
    assert np.linalg.norm(H-H.conj().T)<1e-12

def test_eigenpairs_and_orthogonality():
    H=hamiltonian(); e,v=spectrum(H)
    assert np.linalg.norm(H@v-v@np.diag(e))<1e-9
    assert np.linalg.norm(v.conj().T@v-np.eye(12))<1e-10

def test_zero_field_zfs_span():
    H=hamiltonian(B_mT=(0,0,0),A15_MHz=np.zeros((3,3)))
    e,_=spectrum(H)
    assert np.isclose(e[-1]-e[0],2870.0,atol=1e-7)

def test_transition_strengths_are_physical():
    H=hamiltonian()
    for op in (SOPS[0],N15[0],N13[0]):
        assert all(x["frequency_MHz"]>0 and x["strength"]>=0 for x in transitions(H,op))

def test_finite_pulse_is_unitary_when_coherent():
    U=finite_gaussian_rwa(np.zeros((12,12)),SOPS[0],.2,.1,steps=40)
    assert np.linalg.norm(U.conj().T@U-np.eye(12))<1e-10
