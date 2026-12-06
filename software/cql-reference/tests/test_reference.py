import itertools
import unittest
import numpy as np
from cql_reference import (dipolar_tensor, longitudinal_coupling, spin1_operators,
    dipolar_spin1, ideal_cz_time_us, evolve_frequency, pure_dephasing_favg)


class ReferenceTests(unittest.TestCase):
    def test_spin_algebra(self):
        x,y,z = spin1_operators()
        np.testing.assert_allclose(x@y-y@x,1j*z,atol=1e-14)
        np.testing.assert_allclose(x@x+y@y+z@z,2*np.eye(3),atol=1e-14)

    def test_tensor(self):
        A=dipolar_tensor([0,0,7.5])
        np.testing.assert_allclose(A,np.diag([1,1,-2])*52.07/7.5**3,atol=1e-14)
        np.testing.assert_allclose(np.trace(A),0,atol=1e-14)
        np.testing.assert_allclose(dipolar_tensor([0,0,15]),A/8,atol=1e-14)

    def test_magic_and_mixed(self):
        self.assertAlmostEqual(longitudinal_coupling([20,0,0],[1,1,1],[1,1,1]),0,places=14)
        self.assertAlmostEqual(longitudinal_coupling([20,0,0],[1,1,1],[1,-1,-1]),-4/3*52.07/20**3,places=14)

    def test_spin1_projection(self):
        H=dipolar_spin1([0,0,7.5])
        np.testing.assert_allclose(H,H.conj().T,atol=1e-14)
        # Logical basis |0,0>, |0,-1>, |-1,0>, |-1,-1>.
        energies=np.diag(H)[[4,5,7,8]]
        self.assertAlmostEqual(float((energies[0]+energies[3]-energies[1]-energies[2]).real),-2*52.07/7.5**3)
        # Nonzero exchange remains in this logical subspace.
        self.assertGreater(abs(H[5,7]),0)

    def test_ideal_gate(self):
        J=longitudinal_coupling([0,0,7.5],[0,0,1],[0,0,1]); z=np.diag([1,-1])
        U=evolve_frequency(J*np.kron(z,z)/4,ideal_cz_time_us(J))
        np.testing.assert_allclose(U.conj().T@U,np.eye(4),atol=1e-14)
        self.assertAlmostEqual(abs(U[0,0]*U[3,3]/(U[1,1]*U[2,2])+1),0,places=14)

    def test_kraus_reference(self):
        for n,T in itertools.product((1,2,4),(100.,650.,1800.)):
            p=(1-np.exp(-1/T))/2; d=2**n; traces=[]
            for bits in itertools.product((0,1),repeat=n):
                K=np.ones((1,1))
                for b in bits:
                    K=np.kron(K,np.sqrt(p)*np.diag([1,-1]) if b else np.sqrt(1-p)*np.eye(2))
                traces.append(abs(np.trace(K))**2)
            self.assertAlmostEqual(pure_dephasing_favg(n,1,T),(sum(traces)+d)/(d*(d+1)),places=14)
        self.assertEqual(pure_dephasing_favg(4,0,650),1)

    def test_invalid_inputs(self):
        for f,args in [(dipolar_tensor,([0,0,0],)),(ideal_cz_time_us,(0,)),(pure_dephasing_favg,(4,1,0)),(evolve_frequency,([[0,1],[0,0]],1))]:
            with self.assertRaises(ValueError): f(*args)


if __name__ == '__main__':
    unittest.main()
