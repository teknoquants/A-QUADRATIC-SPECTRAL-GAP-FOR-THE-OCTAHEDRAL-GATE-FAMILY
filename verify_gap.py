# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Roger Cooperman; A.E. Petrunina V.V.
"""Numerical diagnostics for Octahedral Spectral Gap v1.4.0.

GitHub: https://github.com/teknoquants/A-QUADRATIC-SPECTRAL-GAP-FOR-THE-OCTAHEDRAL-GATE-FAMILY
DOI: https://doi.org/10.5281/zenodo.25795907
alphaXiv: https://www.alphaxiv.org/abs/2612.octahedral-gate-spectral-gap
License: MIT (see LICENSE).

Requires Python 3, NumPy, SciPy. Run: python verify_gap_v140.py
Floating-point checks are not certificates of the infinite-spin theorems.
No external data or proprietary repository code is required.
"""
import os
# Small dense matrices: avoid spawning excessive BLAS threads.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import math
import sys
import numpy as np
import scipy
from scipy.linalg import eigh, eigh_tridiagonal

CASES = [(0.3, 33), (0.2, 75), (0.1, 300), (0.05, 200),
         (1/3, 300), (0.2, 300)]
TOL = 3e-11


def dimension(j):
    """Coefficient of t^j in (1+t^9)/((1-t^4)(1-t^6))."""
    return sum((j-shift-6*k) % 4 == 0
               for shift in (0, 9) if j >= shift
               for k in range((j-shift)//6+1))


def exact_gap(theta, p):
    """Cancellation-resistant form of the small eigenvalue."""
    x = 2*np.sin(2*theta)**2
    return (96*p/50)*x/(24+x+np.sqrt((24+x)**2-96*p*x))


def exact4(theta):
    return exact_gap(theta, 5/12)


def exact6(theta):
    return exact_gap(theta, 7/8)


def log_ck(k):
    if not isinstance(k, int) or k < 2:
        raise ValueError("k must be an integer >= 2")
    # log(3*2**(k-1)-2), without constructing an enormous float.
    return (math.log(.367)+(k-1)*math.log(3/8)
            - (k-1)*math.log(2)-math.log(3-2*math.exp2(-(k-1))))


def k_bound(theta, j, k):
    """Return displacement and gap bounds in their domain."""
    if not (0 < theta <= 1/3 and j >= 4 and
            math.log(j) <= k*math.log(1/theta)+1e-14):
        raise ValueError("outside theorem domain")
    log_eta = log_ck(k)+math.log(theta)+math.log(j)/k
    return math.exp(log_eta), math.exp(math.log(3/175)+2*log_eta)


def compressed_basis(j):
    """Compute octahedral invariants independently of the gap formulas.

    The z and x quarter-turns generate O. In the J_z basis the first
    restricts support to m divisible by 4. On that coordinate subspace,
    the real part of the second unitary has top eigenvalue 1 precisely
    for vectors fixed by the second quarter-turn. Exchange x and z in
    the gate family by octahedral covariance, so the perturbation can
    be evaluated as cos(theta J_z).
    """
    m = np.arange(-j, j+1)
    vals, V = eigh_tridiagonal(np.zeros(2*j+1),
                              .5*np.sqrt(j*(j+1)-m[:-1]*(m[:-1]+1)))
    assert np.max(np.abs(vals-m)) < 1e-9
    idx = np.flatnonzero(m % 4 == 0)
    W = V[idx, :]
    # Eigenvalues of J_x are the integers -j,...,j; the cosine is exact.
    cos_quarter = np.array([1., 0., -1., 0.])[m % 4]
    C = (W*cos_quarter) @ W.T
    ev, Q = eigh(C)
    U = Q[:, ev > 1-1e-8]
    assert U.shape[1] == dimension(j), (j, U.shape[1], dimension(j))
    # Independently test the full complex x-quarter-turn on these vectors.
    phase = np.array([1., -1j, -1., 1j])[m % 4]
    if U.shape[1]:
        full = np.zeros((2*j+1, U.shape[1]))
        full[idx, :] = U
        rotated = V @ (phase[:, None]*(V.T @ full))
        assert np.linalg.norm(rotated-full) < 1e-8
    return m[idx], U


def diagonalize(theta, m, U):
    if U.shape[1] == 0:
        # For integer spins the cosine has eigenvalue 1 at m=0.
        return .96, None
    d = .04*np.cos(theta*m)
    T = .96*(U@U.T)+np.diag(d)
    top = eigh(T, subset_by_index=[len(m)-1,len(m)-1],
               eigvals_only=True)[0]
    # The complement has norm <= .04, top >= .92.
    assert top >= .92-TOL
    eta2 = 2*max(0., 1-eigh(U.T @ (np.cos(theta*m)[:,None]*U),
                            eigvals_only=True)[-1])
    return 1-top, math.sqrt(eta2)


def commutator_checks():
    # Quaternion scalar formula; stable sine/arcsine rather than arccos.
    grid = np.geomspace(1e-12, 1, 100)
    A, B = np.meshgrid(grid, grid)
    prod = A*B
    angle = lambda s: 4*np.arcsin(np.sin(A/2)*np.sin(B/2)*s)
    ortho = angle(1)
    selected = angle(math.sqrt(2/3))
    assert np.all(ortho <= prod*(1+2e-15))
    assert np.all(ortho >= .919*prod*(1-2e-15))
    assert np.all(selected >= .75*prod*(1-2e-15))
    print("Comm. coefficient diagnostic: 10,000 angle pairs")
    print("  minimum selected ratio  =", float(np.min(selected/prod)))
    print("  maximum orthogonal ratio=", float(np.max(ortho/prod)))
    print("  perpendicular min ratio =", float(np.min(ortho/prod)))
    print("  .9588^2 sqrt(2/3)       =", .9588**2*math.sqrt(2/3))
    # Scalar iteration with a conservative admissible sine of axis angle.
    # This tests the inequalities and lengths, not a particular word's axis.
    checks = 0
    for k in [2,3,4,8,16,50,51,100]:
        for theta in [1/3,.1,.01]:
            for j in [4,theta**(-k/2),theta**(-k)]:
                if j < 4:
                    continue
                z = math.exp(-math.log(j)/k)/theta
                # A floating endpoint can land just below 1.
                assert z >= 1-1e-12
                n = max(1,math.floor(z))
                b = n*theta
                assert .5*math.exp(-math.log(j)/k)*(1-1e-13) <= b <= 1
                a = b
                L = n
                for i in range(1,k):
                    a = 4*math.asin(math.sin(a/2)*math.sin(b/2)*math.sqrt(2/3))
                    L = 2*L+2*n
                    assert 0 < a <= 1
                assert L == (3*2**(k-1)-2)*n
                assert a >= (.75**(k-1))*b**k*(1-1e-12)
                assert a <= b**k*(1+1e-12)
                assert j*a <= 1+1e-12
                checks += 1
    print(f"  {checks} scalar iteration checks through k=100 (including k=51).")
    print("  These checks illustrate; the proof, not sampling, establishes all k.")


def exact_checks():
    rows = []
    m4, U4 = compressed_basis(4)
    m6, U6 = compressed_basis(6)
    angles = np.unique(np.r_[np.geomspace(1e-7,1/3,101),
                             np.linspace(.001,np.pi/2-.001,101)])
    for theta in angles:
        g4 = diagonalize(theta,m4,U4)[0]
        g6 = diagonalize(theta,m6,U6)[0]
        e4, e6 = exact4(theta), exact6(theta)
        assert e6 > e4 > 0
        assert abs(g4-e4) < TOL and abs(g6-e6) < TOL
        rows.append((abs(g4-e4),abs(g6-e6)))
    print(f"Exact formula diagnostics at {len(rows)} angles:")
    print("  largest spin-4 absolute discrepancy =", max(x[0] for x in rows))
    print("  largest spin-6 absolute discrepancy =", max(x[1] for x in rows))
    print("  analytic strict comparison at all sampled angles: PASS")
    print("  near endpoint theta=0, use absolute errors (not relative errors).")


def spectral_checks():
    results = {t: [] for t,_ in CASES}
    limits = dict(CASES[::-1])
    for t, limit in CASES:
        limits[t] = max(limit, limits[t])
    counts = dict(polynomial=0, low=0, one_commutator=0,
                  descent=0, balanced=0, comparison=0, fixed_order=0)
    for j in range(1,max(limits.values())+1):
        m, U = compressed_basis(j)
        for t, limit in limits.items():
            if j > limit:
                continue
            g, eta = diagonalize(t,m,U)
            results[t].append((j,g,eta is not None))
            if eta is None:
                assert g >= .96-TOL
                continue
            assert g+TOL >= (3/175)*eta**2
            assert g <= eta**2/50+TOL
            counts["comparison"] += 1
            if j*t <= math.pi:
                assert g+TOL >= 4*j*(j+1)*t*t/(175*math.pi**2)
                counts["low"] += 1
            if j <= 3/t**2:
                assert eta+TOL >= .073*t*math.sqrt(j)
                counts["one_commutator"] += 1
            lam = math.log(j)/math.log(1/t)
            if j > math.pi/t:
                assert eta+TOL >= .3/(6*lam**3+2/t)
                counts["descent"] += 1
                if lam <= t**(-1/3):
                    assert g+TOL >= (27/1120000)*t*t
                if lam <= t**(-1/6):
                    assert g+TOL >= t/1890000
            if j > 3/t**2:
                assert eta+TOL >= .1/(12*lam**3+6*t**(-.5))
                counts["balanced"] += 1
            for r in range(1,9):
                if j > 3*t**(-r):
                    ar = .367*(3/8)**r
                    denom = 3*2**r*lam**3+2*(2**r-1)*t**(-1/r)
                    assert eta+TOL >= ar/denom
                    counts["fixed_order"] += 1
            k0 = max(2,math.ceil(lam))
            for k in sorted({k0,k0+1,50,51,100}):
                if lam > k:
                    continue
                e, h = k_bound(t,j,k)
                assert eta+TOL >= e and g+TOL >= h
                counts["polynomial"] += 1
    for t, limit in CASES:
        rows = [r for r in results[t] if r[0] <= limit]
        args = [
            min((g/t**2,j) for j,g,i in rows),
            min((g/(j*t)**2,j) for j,g,i in rows if i and j*t <= math.pi),
            min((g/(j*t*t),j) for j,g,i in rows if i),
            min((g/t,j) for j,g,i in rows if j*t > math.pi),
        ]
        print(f"TABLE {t:.12g} {limit} " +
              " ".join(f"{v:.9f}({j})" for v,j in args))
    print("Number of applicable spectral/displacement checks:", counts)
    print("The last two table rows also sample j > 3/theta^2.")
    print("No numerical test certifies the much larger theoretical cutoffs.")


if __name__ == "__main__":
    print("Verification of v1.4.0 (floating point, non-certifying)")
    print("GitHub: https://github.com/teknoquants/A-QUADRATIC-SPECTRAL-GAP-FOR-THE-OCTAHEDRAL-GATE-FAMILY")
    print("DOI: https://doi.org/10.5281/zenodo.25795907")
    print("License: MIT (see LICENSE)")
    print("Python", sys.version.split()[0], "NumPy", np.__version__, "SciPy", scipy.__version__)
    commutator_checks()
    exact_checks()
    spectral_checks()
    print("ALL DIAGNOSTIC CHECKS PASSED")
