"""Exact AO integrals over the GFN2 basis via PySCF, in tblite AO order.

Two things the identity-metric proxy could not do:

* **Overlap between geometries.** <a_i(R1)|b_j(R2)> = C_a^T S(R1,R2) C_b with the true
  cross-geometry AO overlap. This replaces `orbitals.overlap_matrix`'s identity proxy for
  tracking along a path, and is exact for any step size.
* **Populations and localisation.** Lowdin/Mulliken shares and IBOs need S.

The basis is the one tblite uses (contracted Gaussians from xtb's Molden output, see
`basis.shells_for`); PySCF only evaluates integrals over it. AO order conversion: tblite p is
(y, z, x), PySCF p is (x, y, z); d order is identical (m = -2..2).
"""

from __future__ import annotations

from functools import cache

import numpy as np
from pyscf import gto

from lobile import basis
from lobile.elements import symbol_of

_L = {0: 0, 1: 1, 2: 2}


def _pyscf_basis(z: int):
    return _pyscf_basis_level(z, basis.current())


@cache
def _pyscf_basis_level(z: int, level: int):
    out = []
    for sh in basis.shells_for(z, level):
        out.append([sh.l] + [[float(e), float(c)] for e, c in zip(sh.exps, sh.coefs)])
    return out


def pyscf_mol(numbers, coords_ang, charge: int = 0, spin: int = 0) -> gto.Mole:
    numbers = [int(z) for z in numbers]
    atoms = [(f"{symbol_of(z)}{k}", tuple(map(float, c))) for k, (z, c) in enumerate(zip(numbers, coords_ang))]
    bas = {f"{symbol_of(z)}{k}": _pyscf_basis(z) for k, z in enumerate(numbers)}
    m = gto.Mole()
    m.atom = atoms
    m.basis = bas
    m.unit = "Angstrom"
    m.cart = False
    m.charge = charge
    m.spin = spin
    # electron count is irrelevant for integrals; avoid parity errors on odd counts
    try:
        m.build(verbose=0)
    except RuntimeError:
        m.spin = (sum(numbers) - charge) % 2
        m.build(verbose=0)
    return m


def tblite_to_pyscf_perm(numbers) -> np.ndarray:
    """perm such that C_pyscf = C_tblite[perm]."""
    perm, pos = [], 0
    for z in numbers:
        for sh in basis.shells_for(int(z)):
            if sh.l == 0:
                perm += [pos]
            elif sh.l == 1:
                perm += [pos + 2, pos, pos + 1]
            else:
                perm += list(range(pos, pos + 2 * sh.l + 1))
            pos += 2 * sh.l + 1
    return np.array(perm)


def overlap(numbers, coords_ang) -> np.ndarray:
    """AO overlap S in tblite AO order."""
    m = pyscf_mol(numbers, coords_ang)
    S = m.intor("int1e_ovlp")
    p = tblite_to_pyscf_perm(numbers)
    inv = np.argsort(p)
    return S[np.ix_(inv, inv)]


def cross_overlap(numbers, coords_a, coords_b) -> np.ndarray:
    """<AO(R_a)|AO(R_b)> in tblite order, same composition."""
    ma = pyscf_mol(numbers, coords_a)
    mb = pyscf_mol(numbers, coords_b)
    S = gto.intor_cross("int1e_ovlp", ma, mb)
    p = tblite_to_pyscf_perm(numbers)
    inv = np.argsort(p)
    return S[np.ix_(inv, inv)]


def ao_atom(numbers) -> np.ndarray:
    """Atom index of each AO (tblite order)."""
    out = []
    for k, z in enumerate(numbers):
        for sh in basis.shells_for(int(z)):
            out += [k] * (2 * sh.l + 1)
    return np.array(out)


def lowdin_shares(numbers, coords_ang, c: np.ndarray) -> np.ndarray:
    """Per-atom Lowdin share of one MO (sums to 1)."""
    S = overlap(numbers, coords_ang)
    w, v = np.linalg.eigh(S)
    s_half = v @ np.diag(np.sqrt(w)) @ v.T
    x = s_half @ c
    q = np.bincount(ao_atom(numbers), weights=x * x, minlength=len(numbers))
    return q / q.sum()


def ibos(numbers, coords_ang, c_occ: np.ndarray, exponent: int = 4, max_iter: int = 300):
    """Intrinsic bond orbitals (Knizia, JCTC 2013) for a minimal-basis wavefunction.

    GFN2's basis is already a minimal valence basis, so the IAOs are the symmetrically
    orthogonalised AOs themselves (the IAO construction is the identity up to orthogonalisation
    when the reference minimal basis is the working basis). IBOs then maximise
    sum_A sum_i (q_i^A)^p with q the IAO (Lowdin) charges, p = 4, by 2x2 Jacobi sweeps.
    Returns (coefficients in tblite AO basis, per-orbital per-atom charges).
    """
    S = overlap(numbers, coords_ang)
    w, v = np.linalg.eigh(S)
    s_half = v @ np.diag(np.sqrt(w)) @ v.T
    s_mhalf = v @ np.diag(1 / np.sqrt(w)) @ v.T
    X = s_half @ c_occ  # occupied orbitals in the orthogonal (IAO) basis
    atom = ao_atom(numbers)
    nat = len(numbers)
    # AOs are contiguous per atom, so per-atom sums are one reduceat (vectorised over atoms)
    starts = np.searchsorted(atom, np.arange(nat))
    n = X.shape[1]

    def per_atom(v):
        return np.add.reduceat(v, starts, axis=0)

    def charges(Y):
        return per_atom(Y * Y).T

    for _ in range(max_iter):
        changed = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                # Knizia's closed-form 2x2 rotation for p = 4 (as in his reference code)
                xi, xj = X[:, i], X[:, j]
                Qii, Qjj, Qij = per_atom(np.stack([xi * xi, xj * xj, xi * xj], axis=1)).T
                Aij = float(np.sum(-Qii**4 - Qjj**4 + 6 * (Qii**2 + Qjj**2) * Qij**2 + Qii**3 * Qjj + Qii * Qjj**3))
                Bij = float(np.sum(4 * Qij * (Qii**3 - Qjj**3)))
                if Aij**2 + Bij**2 < 1e-20:
                    continue
                phi = 0.25 * np.arctan2(Bij, -Aij)
                if abs(phi) < 1e-10:
                    continue
                cs, sn = np.cos(phi), np.sin(phi)
                xi, xj = xi.copy(), xj.copy()
                X[:, i] = cs * xi + sn * xj
                X[:, j] = -sn * xi + cs * xj
                changed = max(changed, abs(phi))
        if changed < 1e-8:
            break
    C_ibo = s_mhalf @ X
    return C_ibo, charges(X)


def ibo_label(q: np.ndarray, symbols, cutoff: float = 0.15) -> str:
    """'N3 lone pair', 'C1-N8 bond', or a 3-centre label, from IAO charges of one IBO."""
    idx = [int(a) for a in np.argsort(-q) if q[a] > cutoff][:3]
    names = [f"{symbols[a]}{a + 1}" for a in idx]
    if len(idx) == 1:
        return f"{names[0]} lone pair" if q[idx[0]] > 0.8 else f"{names[0]} (diffuse)"
    if len(idx) == 2:
        return f"{names[0]}–{names[1]} bond"
    return "–".join(names) + " 3c"


# ---- bond-centred orbitals and donor -> acceptor couplings ----------------------------------
#
# A two-centre IBO in the orthogonalised minimal basis is, to good approximation,
#   sigma = a h_A + b h_B        (h_A, h_B normalised hybrids on atoms A and B, a^2 + b^2 = 1)
# and its antibond is the orthogonal combination of the same two hybrids,
#   sigma* = b h_A - a h_B.
# This is the NBO construction (Reed, Curtiss, Weinhold, Chem. Rev. 1988) applied to IBOs on
# a GFN2 wavefunction. The donor -> acceptor stabilisation uses the NBO second-order formula
#   E(2) = 2 F_da^2 / (F_aa - F_dd)
# with F the GFN2 Fock matrix in the same orthogonal basis. It is a PROXY for NBO E(2): real
# NBO uses NAOs from a full-basis SCF; here the basis is GFN2's minimal valence set and the
# antibond has no delocalisation tails. Trends (anti vs syn, which bond donates) are the use.


def orth_basis(numbers, coords_ang):
    """S^(1/2), S^(-1/2) and the AO->atom map for the GFN2 basis at this geometry."""
    S = overlap(numbers, coords_ang)
    w, v = np.linalg.eigh(S)
    return v @ np.diag(np.sqrt(w)) @ v.T, v @ np.diag(1 / np.sqrt(w)) @ v.T, ao_atom(numbers)


def ao_l(numbers) -> np.ndarray:
    """Angular momentum of each AO (tblite order)."""
    out = []
    for z in numbers:
        for sh in basis.shells_for(int(z)):
            out += [sh.l] * (2 * sh.l + 1)
    return np.array(out)


def fock_orth(s_half: np.ndarray, C: np.ndarray, eps: np.ndarray) -> np.ndarray:
    """Fock matrix in the Lowdin-orthogonalised AO basis from the canonical MOs (C^T S C = 1)."""
    U = s_half @ C
    return U @ np.diag(eps) @ U.T


def bond_orbitals(numbers, coords_ang, C_ibo: np.ndarray, q: np.ndarray, atoms, *,
                  s_half=None, aoatom=None) -> list[dict]:
    """Bonds (sigma/pi) and their antibonds on a selected pair, or lone pairs and bonds of one atom.

    Returns dicts with kind ('sigma', 'pi', 'n'), ibo index, atoms, polarisation (a^2, b^2),
    and orthogonal-basis vectors 'x' (bond) and 'xs' (antibond, None for lone pairs).
    """
    if s_half is None or aoatom is None:
        s_half, _, aoatom = orth_basis(numbers, coords_ang)
    lmask = ao_l(numbers)
    atoms = [int(a) for a in atoms]
    out = []
    for k in range(q.shape[0]):
        top = [int(a) for a in np.argsort(-q[k])[:2]]
        x = s_half @ C_ibo[:, k]
        if q[k, top[0]] > 0.8:  # one-centre: lone pair
            if top[0] in atoms and len(atoms) == 1:
                out.append({"kind": "n", "ibo": k, "atoms": [top[0]], "pol": [1.0], "x": x, "xs": None})
            continue
        if q[k, top[0]] + q[k, top[1]] < 0.8 or q[k, top[1]] < 0.1:
            continue  # three-centre or diffuse: not a two-centre bond
        pair = sorted(top)
        if len(atoms) == 2 and pair != sorted(atoms):
            continue
        if len(atoms) == 1 and atoms[0] not in pair:
            continue
        i, j = pair
        xa = np.where(aoatom == i, x, 0.0)
        xb = np.where(aoatom == j, x, 0.0)
        a, b = np.linalg.norm(xa), np.linalg.norm(xb)
        ha, hb = xa / a, xb / b
        n = np.hypot(a, b)
        a, b = a / n, b / n
        s_char = max(float((ha[lmask == 0] ** 2).sum()), float((hb[lmask == 0] ** 2).sum()))
        out.append({"kind": "sigma" if s_char > 0.05 else "pi", "ibo": k, "atoms": [i, j],
                    "pol": [round(a * a, 3), round(b * b, 3)], "x": x, "xs": b * ha - a * hb})
    order = {"sigma": 0, "pi": 1, "n": 2}
    out.sort(key=lambda d: (order[d["kind"]], d["ibo"]))
    return out


def e2(F: np.ndarray, x_donor: np.ndarray, x_acceptor: np.ndarray) -> dict:
    """NBO-style second-order donor -> acceptor estimate (Hartree). See the note above: a proxy."""
    fda = float(x_donor @ F @ x_acceptor)
    ed = float(x_donor @ F @ x_donor)
    ea = float(x_acceptor @ F @ x_acceptor)
    gap = ea - ed
    return {"F_da": fda, "e_donor": ed, "e_acceptor": ea, "E2": 2 * fda * fda / gap if gap > 1e-6 else float("nan")}
