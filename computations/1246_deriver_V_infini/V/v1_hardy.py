"""Q1 - How V_inf enters the v27 today.
(1) identity chain K_u <-> V_inf <-> ell <-> N <-> ell*H <-> Jeans length at rho_birth;
(2) Hardy threshold of the pole u = 0 in a halo of charge, solved as an eigenvalue problem:
    E2[u] = int 4 pi r^2 dr [ (K/2) u'^2 + (pi^2/4) A(r) u^2 ],  A = Pi0 + (U1(q) + q^2/2)/(4 pi G) - sigma*^2 rho
    (near the pole lambda = (pi u/2)^2, Pi(lambda) = Pi0 lambda/(1+lambda) -> Pi0 lambda).
    With u = r^(-1/2) phi(t), t = ln r:  Q = int [phi'^2 + phi^2/4 + (pi^2 r^2/(2K)) A(r) phi^2] dt  (Dirichlet ends).
    Threshold: lowest eigenvalue of H = -d2/dt2 + 1/4 + (pi^2 r^2/2K) A(r) crosses zero.
"""
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
sys.path.insert(0, "/home/claude/gkr/dossier_1246/V")
from lib1246 import *

out = []
p = out.append


def lowest_eig(tgrid, Vpot):
    h = tgrid[1] - tgrid[0]
    d = 2 / h**2 + 0.25 + Vpot
    e = -np.ones(len(tgrid) - 1) / h**2
    return eigh_tridiagonal(d, e, select="i", select_range=(0, 0), eigvals_only=True)[0]


def A_of_r(r, V, rc, profile, H=H0, penalty=True, cost=True, glob=False):
    if profile == "sis":
        rho = V**2 / (4 * np.pi * G * r**2)
        M = V**2 * r / G
    else:  # pseudo-isothermal
        x = r / rc
        rho = V**2 / (4 * np.pi * G * rc**2) / (1 + x**2)
        M = V**2 * rc / G * (x - np.arctan(x))
    A = -SIGS**2 * rho
    if penalty:
        A = A + (Pi0(H) / 2 if glob else Pi0(H))
    if cost:
        q = G * M / r**2
        pq = np.minimum(q / A0, 0.999)  # area law: q <= a0
        A = A + A0**2 * (U1_reduced(pq) + (0 if glob else pq**2 / 2)) / (4 * np.pi * G)
    if glob:  # where the bracket is positive use lambda >= u^2 = (4/pi^2)(pi u/2)^2 (sin(pi u/2) >= u on [0,1])
        A = np.where(A < 0, A, 4 / np.pi**2 * A)
    return A


def threshold(K, rc, profile, r_in, r_out, H=H0, penalty=True, cost=True, n=6000, glob=False):
    t = np.linspace(np.log(r_in), np.log(r_out), n)
    r = np.exp(t)
    f = lambda V: lowest_eig(t, np.pi**2 * r**2 / (2 * K) * A_of_r(r, V, rc, profile, H, penalty, cost, glob))
    return brentq(f, 0.2 * V_inf(K), 6 * V_inf(K), xtol=1e-3)


# ---------------------------------------------------------------- (1) identities
K = KU_V27
Vi = V_inf(K)
p("== (1) identity chain at K_u = 3.94e29 J/m (z = 0) ==")
p(f"V_inf = (2GK_u/pi sigma*^2)^1/2 = {kms(Vi):.3f} km/s ; inverse K_u = pi sigma*^2 V_inf^2/(2G) = {K_from_V(Vi):.4e} J/m")
fn = f_birth()
p(f"f_n = rho_birth/rho_crit = 3 lkh c^2/(2 sigma*^2) = {fn:.4f} ; omega_J = sqrt(4 pi G rho_birth) = {omega_J()/H0:.4f} H0 (sqrt(3 f_n/2) = {np.sqrt(1.5*fn):.4f})")
ell = ell_wall(K)
p(f"ell = sqrt(K_u/Pi0) = {ell/KPC:.1f} kpc ; ell*H0 = {kms(ell*H0):.2f} km/s = 2 pi V_inf/sqrt(3 f_n) = {kms(2*np.pi*Vi/np.sqrt(3*fn)):.2f}")
lamJ = Vi * np.sqrt(np.pi / (G * rho_birth()))
p(f"Jeans length at rho_birth with sound speed V_inf: lambda_J = {lamJ/KPC:.1f} kpc ; ell^2/lambda_J^2 = {ell**2/lamJ**2:.6f} (identity 1/2)")
rnb = Vi / omega_J()
p(f"birth radius of the threshold halo r_birth(V_inf) = V_inf/omega_J = {rnb/KPC:.1f} kpc ; ell/r_birth = {ell/rnb:.5f} = pi sqrt2 = {np.pi*np.sqrt(2):.5f}")
p(f"N = sigma*^4/(4 pi G K_u) = {N_sort(K):.3f} = sigma*^2/(2 pi^2 V_inf^2) = {SIGS**2/(2*np.pi**2*Vi**2):.3f} ; V_inf/sigma* = {Vi/SIGS:.5f} = 1/(pi sqrt(2N)) = {1/(np.pi*np.sqrt(2*N_sort(K))):.5f}")
p(f"K_u = (pi/2) sigma*^2 x (V_inf^2/G) : V_inf^2/G = mass per unit radius of the threshold isothermal halo = {Vi**2/G/(MSUN/KPC):.3e} Msun/kpc")
p("  -> every one of these relations contains K_u exactly once: eliminating K_u between any two gives an identity, never a value [D].")

# ---------------------------------------------------------------- (2a) scale-free check
p("\n== (2a) singular isothermal sphere, hard Dirichlet edges r_in, R (no penalty, no field cost) ==")
p("   ln(R/r_in)   V_thr/V_inf (numeric)   sqrt(1 + 4 pi^2/ln^2)  ")
for L in [4, 8, 16, 32]:
    r_in = 1e-3 * KPC
    Vt = threshold(K, None, "sis", r_in, r_in * np.exp(L), penalty=False, cost=False)
    p(f"   {L:5.0f}        {Vt/Vi:.4f}                  {np.sqrt(1+4*np.pi**2/L**2):.4f}")
p("   -> Hardy constant 1/4 recovered: the threshold is scale free, V_thr -> V_inf as the box grows [D, N].")

# ---------------------------------------------------------------- (2b) core + edge
p("\n== (2b) pseudo-isothermal core r_c, hard edge R (no penalty, no cost): effective log length ==")
p("   R/r_c     V_thr/V_inf    L_eff = 2 pi/sqrt((V/V_inf)^2-1)    L_eff - ln(R/r_c)")
for Rr in [10, 30, 100, 300, 1000]:
    rc = 1 * KPC
    Vt = threshold(K, rc, "iso", 1e-4 * rc, Rr * rc, penalty=False, cost=False)
    Leff = 2 * np.pi / np.sqrt((Vt / Vi)**2 - 1)
    p(f"   {Rr:5d}     {Vt/Vi:.4f}         {Leff:.3f}                             {Leff-np.log(Rr):.3f}")
p("   v27 formula: factor [1 + 4 pi^2/(ln(R/r_c) + 1.4)^2]^1/2  (offset 1.4)")

# ---------------------------------------------------------------- (2c) full: penalty + field cost, no hard edge
p("\n== (2c) full pole problem: Pi0 (z) + exact field cost (U1 + q^2/2)/4piG, no hard edge ==")
p("   (the penalty closes the gain at the birth radius r_birth = V/omega_J; it acts as a soft outer edge)")
p("   K/K_v27   z    r_c(kpc)  V_thr(km/s)  V_thr/V_inf  r_birth(V_thr)/r_c   formula with R = r_birth   no-cost V_thr")
for k in [1.0, 0.12]:
    Kk = k * KU_V27
    for z in [0.0, 1.0, 3.0]:
        for rck in [0.3, 1.0]:
            rc = rck * KPC
            H = Hz(z)
            Vt = threshold(Kk, rc, "iso", 1e-4 * rc, 3e4 * rc, H=H)
            Vt0 = threshold(Kk, rc, "iso", 1e-4 * rc, 3e4 * rc, H=H, cost=False)
            rb = Vt / omega_J(H)
            form = V_inf(Kk) * np.sqrt(1 + 4 * np.pi**2 / (np.log(rb / rc) + 1.4)**2)
            p(f"   {k:5.2f}  {z:4.1f}   {rck:5.2f}     {kms(Vt):7.2f}      {Vt/V_inf(Kk):.3f}       {rb/rc:8.1f}          {kms(form):7.2f}             {kms(Vt0):7.2f}")
p("   -> Pi0 and H(z) enter only through ln(r_birth/r_c) (a soft edge); the field cost shifts V_thr by < 1 % for dwarfs.")
p("      For autosimilar halos (r_c and r_birth both ~ R200) the threshold depends on z only through concentration [D, N].")

# ---------------------------------------------------------------- (2d) K_u -> 0
p("\n== (2d) K_u -> 0: threshold of the same problem ==")
for k in [1.0, 0.1, 0.01, 1e-3]:
    Kk = k * KU_V27
    rc = 0.5 * KPC
    Vt = threshold(Kk, rc, "iso", 1e-4 * rc, 3e4 * rc)
    p(f"   K/K_v27 = {k:7.3g}: V_thr = {kms(Vt):7.3f} km/s ; V_thr/V_inf = {Vt/V_inf(Kk):.3f}")
p("   -> V_thr ~ sqrt(K_u): without K_u every halo with sigma*^2 rho > Pi0 somewhere polarises; no other scale sorts [D, N].")

# ---------------------------------------------------------------- (2e) linear vs global threshold
p("\n== (2e) is the linear (Hardy) threshold also the global one?  ==")
p("Full energy: E = int (K/2)|grad u|^2 + Pi(lambda) + lambda[(U1+q^2/2)/4piG - sigma*^2 rho] - lambda^2 q^2/8piG.")
p("Bounds valid for all 0 <= u <= 1: Pi(lambda) >= Pi0 lambda/2 ; (lambda - lambda^2) q^2/8piG >= 0 ;")
p("where the bracket is negative, lambda <= (pi u/2)^2 ; where it is positive, lambda >= u^2 (sin(pi u/2) >= u on [0,1]).")
p("Hence E >= E2' (Pi0 -> Pi0/2, cost -> U1/4piG, positive part x 4/pi^2), a quadratic form in u.")
p("Below the threshold of E2' no polarised configuration has lower energy than u = 0 (global) [D].")
p("   r_c(kpc)  V_lin (km/s)  V_glob,min (km/s)   ratio")
for rck in [0.3, 1.0]:
    rc = rck * KPC
    Vl = threshold(KU_V27, rc, "iso", 1e-4 * rc, 3e4 * rc)
    Vg = threshold(KU_V27, rc, "iso", 1e-4 * rc, 3e4 * rc, glob=True)
    p(f"   {rck:5.2f}      {kms(Vl):7.2f}        {kms(Vg):7.2f}          {Vg/Vl:.3f}")
p("   -> the window of metastability between the global floor and the linear threshold is a few per cent:")
p("      the sorting is a sharp V threshold, not an hysteresis effect; Pi0 only moves the soft edge (r_birth -> sqrt2 r_birth).")

open("/home/claude/gkr/dossier_1246/V/v1_hardy_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
