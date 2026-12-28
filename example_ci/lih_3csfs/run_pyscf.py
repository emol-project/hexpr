"""
Example: LiH / STO-3G CASCI(2,2) from three explicit CSFs, carried through
to numerical matrix elements.  This is the script of Section 6.2 of the
paper describing hexpr 1.0.

The three singlet CSFs over the RHF orbitals 1 sigma (Li 1s), 2 sigma and
3 sigma are (f,f,e), (f,u,d) and (f,e,f): 1 sigma is doubly occupied in
every CSF and is kept explicit, so the only constant energy is the nuclear
repulsion.  Storing the integrals in the order of the index pqrs (see
docs/PQRS_INDEX_SPEC.md) makes the assembly one matrix product.

Requires PySCF.  Expected eigenvalues (hartree):
    -7.86226408  -7.70758320  -7.16552872
which are the singlet CASCI(2,2) energies of PySCF.  The signs of the
off-diagonal elements depend on the arbitrary signs of the orbitals.
molcas_lih.ci.txt has the OpenMolcas input and reference values.
"""

import numpy as np
import hexpr
from pyscf import gto, scf, ao2mo

# RHF orbitals 1 sigma, 2 sigma, 3 sigma of LiH / STO-3G
mol = gto.M(atom="Li 0 0 0; H 0 0 1.5957", basis="sto-3g")
mf  = scf.RHF(mol).run(conv_tol=1e-12)
mo  = mf.mo_coeff[:, :3]
h1  = mo.T @ mf.get_hcore() @ mo
eri = ao2mo.restore(8, ao2mo.kernel(mol, mo), 3)
# one- and two-electron integrals in the order of pqrs
v   = np.concatenate([h1[np.tril_indices(3)], eri])

hexpr.init()
csfs = np.array([[3, 3, 0],                    # (f,f,e)
                 [3, 1, 2],                    # (f,u,d)
                 [3, 0, 3]], dtype=np.uint8)   # (f,e,f)
ij, pqrs, coef, bra, ket = hexpr.csf_subspace_eval(csfs, which="full")

# A term returned for both (bra, ket) and (ket, bra) is stored once.
c = np.zeros((3, 3, len(v)))
c[bra, ket, pqrs] = coef
c[ket, bra, pqrs] = coef
H = c @ v
print(H)
print(mol.energy_nuc() + np.linalg.eigvalsh(H))
