"""Independent SciPy eigensolver validation of the committed SPIN12 Hamiltonian."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from c7_rt_spin12 import hamiltonian
H=hamiltonian(B_mT=(0,0,2.0))
w,v=eigh(H,driver="evd")
res={"validator":"SciPy eigh(driver=evd), independent eigensolve",
"dimension":12,"hermiticity_error":float(np.linalg.norm(H-H.conj().T)),
"eigen_residual":float(np.linalg.norm(H@v-v@np.diag(w))),
"orthogonality_error":float(np.linalg.norm(v.conj().T@v-np.eye(12))),
"trace_H_MHz":float(np.trace(H).real),"sum_eigenvalues_MHz":float(w.sum()),
"spectrum_MHz":w.tolist(),"status":"PASS" if np.linalg.norm(H@v-v@np.diag(w))<1e-9 else "FAIL"}
Path(__file__).with_name("c7_rt_spin12_scipy_validation.json").write_text(json.dumps(res,indent=2)+"\n")
print(json.dumps(res,indent=2))
