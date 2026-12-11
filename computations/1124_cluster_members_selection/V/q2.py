"""Q2: threshold velocity V_min for polarisation of a cluster member (cored isothermal charge,
truncated at its Jacobi radius), host frozen (lambda_h = 0).
E2[u] = int 4 pi r^2 [ (K_u/2) u'^2 + (pi^2/4) D(r) u^2 ] dr, u(r_J) = 0.
D = Delta_s (protocol)  or  A_s = Delta_s + q_s^2/(8 pi G) (article appendix: u=0 unstable iff A<0)."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from common import *

def bisect(f, lo, hi, tol=1e-3):
    # f(lo) > 0 (stable), f(hi) < 0 (unstable)
    while hi - lo > tol * lo:
        mid = 0.5 * (lo + hi)
        if f(mid) < 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)


def Ms(r, V, rc):
    return V**2 / G * (r - rc * np.arctan(r / rc))

def lowest_eig(V, rc, Rout, rho_ext, pen_fac, use_A, N=4000, rmin_fac=1e-3):
    x = np.linspace(np.log(rmin_fac * rc), np.log(Rout), N)
    dx = x[1] - x[0]
    r = np.exp(x)
    rho = V**2 / (4 * np.pi * G * (r**2 + rc**2))
    q = G * Ms(r, V, rc) / r**2
    D = U1(q) / (4 * np.pi * G) - (rho + rho_ext) * SIG**2 + pen_fac * RHOBAR_C * SIG**2
    if use_A:
        D = D + q**2 / (8 * np.pi * G)
    D = np.where(np.isfinite(D), D, 1e25)   # q > a0: polarisation forbidden (huge cost)
    # unknowns u_0..u_{N-2}; u_{N-1}=0 (Dirichlet at Rout); Neumann at rmin
    rh = np.exp(0.5 * (x[1:] + x[:-1]))          # half points, N-1 of them
    k = KU / 2 * rh / dx                           # stiffness per link
    n = N - 1
    diag = np.zeros(n); off = np.zeros(n - 1)
    diag += k[:n]                                  # link i -> i+1
    diag[1:] += k[:n - 1]                          # link i-1 -> i
    off[:] = -k[:n - 1]
    diag += (np.pi**2 / 4) * D[:n] * r[:n]**3 * dx
    # Sylvester inertia: number of negative eigenvalues of the quadratic form (LDL^T pivots).
    # Return a signed indicator: smallest pivot-based measure; negative => u=0 unstable.
    d = diag[0]; nneg = 0
    for i in range(1, n):
        if d < 0: nneg += 1
        d = diag[i] - off[i - 1]**2 / d
    if d < 0: nneg += 1
    return -nneg if nneg > 0 else 1.0

def jacobi(V, rc, n, R):
    gam = 4 * np.pi * R**3 * n.rho(R) / n.M(R)
    k = G * n.M(R) / R**3 * (3 - gam)               # Omega^2 - Phi''
    f = lambda rj: k * rj**3 - G * Ms(rj, V, rc)
    if f(1e-3) > 0:
        return 0.0, gam          # core below tidal density: no bound radius
    return brentq(f, 1e-3, 1e4), gam

def vmin_member(n, Rfac, rc, pen_fac=12.6, use_A=False, ext=True):
    R = Rfac * n.R200
    rho_ext = FC * n.rho(R) if ext else 0.0
    def f(V):
        rj = jacobi(V, rc, n, R)[0]
        if rj <= 1e-2 * rc: return 1.0
        return lowest_eig(V, rc, rj, rho_ext, pen_fac, use_A)
    Vs = np.logspace(0, np.log10(2000), 60)
    vals = [f(V) for V in Vs]
    for i in range(len(Vs) - 1):
        if vals[i] > 0 and vals[i + 1] < 0:
            V = bisect(f, Vs[i], Vs[i + 1])
            return V, jacobi(V, rc, n, R)[0], rho_ext
    if vals[0] < 0:
        return 0.0, None, rho_ext
    return np.inf, None, rho_ext

if __name__ == '__main__':
    Vinf = np.sqrt(2 * G * KU / (np.pi * SIG**2))
    print(f"V_inf = {Vinf:.3f} km/s")
    print("\n--- Isolated, hard Dirichlet edge at R, pen=0, rho_ext=0 (test of finite-domain factor) ---")
    for rc in [1.0, 3.0]:
        for Rr in [10, 30, 100, 300, 1000]:
            Rout = Rr * rc
            V = bisect(lambda V: lowest_eig(V, rc, Rout, 0, 0, False, N=6000), 1, 120, 1e-5)
            fac = np.sqrt(1 + 4 * np.pi**2 / (np.log(Rr) + 1.4)**2)
            # best-fit constant L0: V/Vinf = sqrt(1+4pi^2/(ln(R/rc)+L0)^2)
            L0 = 2 * np.pi / np.sqrt((V / Vinf)**2 - 1) - np.log(Rr)
            print(f" rc={rc} R/rc={Rr:5d}: V_thr={V:7.3f}  article factor*Vinf={fac*Vinf:7.3f}  ratio={V/(fac*Vinf):.4f}  implied const={L0:.3f}")
    print("\n--- Isolated, pen soft edge (no truncation; Dirichlet at very large R) ---")
    for rc in [1.0, 3.0]:
        for pn, pf in PEN.items():
            for useA in [False, True]:
                V = bisect(lambda V: lowest_eig(V, rc, 5e4, 0, pf, useA, N=8000), 5, 120, 1e-5)
                redge = np.sqrt(V**2 / (4 * np.pi * G * pf * RHOBAR_C) - rc**2)
                fac = np.sqrt(1 + 4 * np.pi**2 / (np.log(redge / rc) + 1.4)**2)
                print(f" rc={rc} pen={pn:6s} {'A' if useA else 'Delta'}: V_thr={V:7.3f}  r_edge(rho=pen)={redge:6.1f} kpc  "
                      f"factor formula*Vinf={fac*Vinf:7.3f}")
    print("\n--- Members in a frozen cluster (pen coexistence) ---")
    print("M200     R/R200  rc  | rho_cl(R)  r_crit_uniform | V_min(Delta, with rho_cl) r_J | V_min(A, with rho_cl) | V_min(Delta, own rho only) r_J")
    rows = []
    for M in [1e14, 1e15]:
        n = NFW(M)
        for Rf in [0.2, 0.5, 1.0]:
            for rc in [1.0, 3.0]:
                R = Rf * n.R200
                rho_cl = FC * n.rho(R)
                g0 = rho_cl * SIG**2 - 12.6 * RHOBAR_C * SIG**2
                rcrit = np.sqrt(2 * KU / g0) if g0 > 0 else np.inf
                V1, rj1, _ = vmin_member(n, Rf, rc)
                V2, rj2, _ = vmin_member(n, Rf, rc, use_A=True)
                V3, rj3, _ = vmin_member(n, Rf, rc, ext=False)
                _, gam = jacobi(30, rc, n, R)
                print(f"{M:.0e} {Rf:5.1f} {rc:4.1f} | {rho_cl:9.3e} {rcrit:7.1f} | {V1:7.2f} {rj1 if rj1 else 0:6.1f} | {V2:7.2f} | {V3:7.2f} {rj3 if rj3 else 0:6.1f}   (gamma={gam:.2f})")
                rows.append((M, Rf, rc, rho_cl, rcrit, V1, rj1, V2, V3, rj3))
    np.save('q2_rows.npy', np.array(rows, dtype=float))
