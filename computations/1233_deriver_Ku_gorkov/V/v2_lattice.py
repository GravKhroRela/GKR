"""Q2/Q3 - lattice of rotors with cohesion; planar active/blocked frontier; effective stiffness K_eff = c kappa eps_L.

A. microscopic reading of the written cohesion: 4piG X = B <d>  =>  (kappa/2) 4piG lam |grad X|^2 = (kappa/2) lam eps_L |grad <d>|^2
B. classical lattice, cohesion on each layer's internal vector S (hypothesis H_S), sharp frontier
   (active half-space x < 0, blocked rigid x >= 0): tension sigma(y), width; analytic vs lattice minimisation
C. the same with the written cohesion (layer mean <d> only, lam prefactor 1 on the active side): tension
D. effective stiffness of the activity field: c values for the readings, compared with 3 pi^2/4
"""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1233/V")
import numpy as np
from scipy.optimize import minimize, brentq
from lib1233 import (A0, SIGS, KAPPA, KU, EPS_L, PI0, B_ROT, M1, M2, DMAX, V_inf, layers, S_active,
                     contrast_chord2, tilt_angle, UNIT_K)

print("=== A. 4piG X = B <d> (lam = 1) ===")
D, w = layers(3000)
for y in [0.01, 0.1, 1.0]:
    s = np.sqrt(1 + 9 * y**2) - 3 * y
    p_over_B = y * s                                 # article: p/a0 = 6 y s, B = 6 a0
    d_mean = np.sum(w * S_active(y, D)[0])
    print(f"  y = {y:5.2f}: p/B = y s = {p_over_B:.8f} ; <d_Delta> = {d_mean:.8f}")
print("  => cohesion energy density (kappa/2) lam eps_L |grad <d>|^2 : stiffness unit kappa*eps_L =",
      f"{KAPPA*EPS_L:.4e} Msun(km/s)^2/kpc = {KAPPA*EPS_L/KU:.4f} K_u")


def y_of_q(qa):
    """reduced field y of an active (lam = 1) region where the charge field is q = qa a0 : 6 y s(y) = qa"""
    return brentq(lambda y: 6 * y * (np.sqrt(1 + 9 * y**2) - 3 * y) - qa, 0, 50)


print("\n=== B. sharp frontier, cohesion on each layer (H_S) ===")
# energy per area, in units eps_L sqrt(kappa); lattice pitch h (units sqrt(kappa)); per layer, angles theta_n (n = 1..N, active),
# theta_0 = 0 blocked (rigid). on-site 2 eps_L [Delta^2 - Delta (y sin th + Delta cos th)] measured from the bulk active minimum.
# cohesion (kappa eps_L/2) |S_{n} - S_{n-1}|^2 / h^2 per volume -> per area: (1/2) 2 Delta^2 (1 - cos dth) / h


def sigma_lattice(y, Dl, h=0.02, L=12.0):
    E = np.hypot(y, Dl)
    th0 = np.arctan2(y, Dl)
    N = int(L / h)

    def f(th):
        t = np.concatenate([[0.0], th])
        onsite = 2 * Dl * E * (1 - np.cos(t[1:] - th0))
        coh = Dl**2 * (1 - np.cos(np.diff(t))) / h**2
        return h * np.sum(onsite) + h * np.sum(coh)

    def g(th):
        t = np.concatenate([[0.0], th])
        go = h * 2 * Dl * E * np.sin(t[1:] - th0)
        sd = Dl**2 * np.sin(np.diff(t)) / h
        gc = sd.copy()
        gc[:-1] -= sd[1:]
        return go + gc

    x0 = th0 * (1 - np.exp(-np.arange(1, N + 1) * h / np.sqrt(Dl / (2 * E) + 1e-12)))
    r = minimize(f, x0, jac=g, method="L-BFGS-B", options=dict(maxiter=20000, ftol=1e-15, gtol=1e-12))
    t = r.x
    i_half = np.argmax(t >= th0 / 2) if th0 > 0 else 0
    return r.fun, i_half * h


def sigma_analytic(y, Dl):
    E = np.hypot(y, Dl)
    th0 = np.arctan2(y, Dl)
    return 4 * np.sqrt(2) * np.sqrt(Dl**3 * E) * (1 - np.cos(th0 / 2))


print("  layer Delta   y      sigma_lattice   sigma_analytic   half-angle depth / sqrt(kappa)   healing sqrt(Delta/2E)")
for Dl in [0.05, 0.2, 1 / 3]:
    for y in [0.0, 0.01, 0.1, 1.0]:
        sl, dh = sigma_lattice(y, Dl)
        sa = sigma_analytic(y, Dl)
        print(f"   {Dl:6.3f}  {y:5.2f}   {sl:13.6e}   {sa:13.6e}   {dh:8.3f}   {np.sqrt(Dl/(2*np.hypot(y, Dl))):8.3f}")
print("  h-convergence (Delta = 0.2, y = 0.1): ", ", ".join(f"h={h}: {sigma_lattice(0.1, 0.2, h=h)[0]:.6e}" for h in [0.04, 0.02, 0.01, 0.005]),
      f"; analytic {sigma_analytic(0.1, 0.2):.6e}")
Dq, wq = layers(400)
print("  layer-averaged tension sigma(y) = <sigma_Delta> (units eps_L sqrt(kappa)); small-y law y^2/sqrt2:")
for y in [0.0, 1e-3, 0.01, 0.0174, 0.1, 1.0, 10.0]:
    s = np.sum(wq * sigma_analytic(y, Dq))
    print(f"   y = {y:7.4f}: sigma = {s:.5e} ; y^2/sqrt(2) = {y**2/np.sqrt(2):.5e}")
print("  physical units: eps_L sqrt(kappa) =", f"{EPS_L*np.sqrt(KAPPA):.4e} Msun(km/s)^2/kpc^2 = {EPS_L*np.sqrt(KAPPA)/PI0:.3e} Pi0 kpc")

print("\n=== C. written cohesion (layer mean <d> only), sharp frontier, lam = 1 on the active side ===")
# minimise sum over layers of on-site + (kappa eps_L/2)|<d>_n - <d>_{n-1}|^2 (only the mean is coupled); blocked side <d> = 0.
# Each active layer relaxes in the common 'pull' of the mean: solve on a coarse layer grid.


def sigma_written(y, nl=24, h=0.05, L=10.0):
    Dg, wg = layers(nl)
    E = np.hypot(y, Dg)
    th0 = np.arctan2(y, Dg)
    N = int(L / h)

    def unpack(v):
        return v.reshape(nl, N)

    def f(v):
        th = unpack(v)
        onsite = 2 * Dg[:, None] * E[:, None] * (1 - np.cos(th - th0[:, None]))
        dmean = np.sum(wg[:, None] * Dg[:, None] * np.sin(th), axis=0)
        dm = np.concatenate([[0.0], dmean])
        coh = 0.5 * np.diff(dm)**2 / h**2
        return h * np.sum(wg[:, None] * onsite) + h * np.sum(coh)

    x0 = np.repeat(th0[:, None], N, axis=1) * (1 - np.exp(-np.arange(1, N + 1)[None, :] * h / 0.5))
    r = minimize(f, x0.ravel(), method="L-BFGS-B", options=dict(maxiter=50000, ftol=1e-15, gtol=1e-11))
    return r.fun


for y in [0.0, 0.01, 0.1, 1.0]:
    sw = sigma_written(y)
    sh = np.sum(wq * sigma_analytic(y, Dq))
    print(f"   y = {y:5.2f}: sigma_written = {sw:.5e} ; sigma(H_S, per layer) = {sh:.5e} ; ratio = {sw/sh if sh > 0 else float('nan'):.3f}")

print("\n=== D. effective stiffness of the activity, K = c kappa eps_L ===")
c1173 = 0.75 * np.pi**2
rows = []
# (i) written cohesion (1232): K = pi^2 kappa lam^2 (1-lam) q^2/4piG = pi^2 kappa eps_L lam^2(1-lam) <d>_a^2
c_written_max = np.pi**2 * (4 / 27) * M1**2
rows.append(("written cohesion, max over lam and y (saturation)", c_written_max))
for qa in [0.1, 0.16, 0.3, 0.9]:
    y = y_of_q(qa)
    d = np.sum(wq * S_active(y, Dq)[0])
    rows.append((f"written cohesion, lam = 2/3, q = {qa} a0 (y = {y:.4f})", np.pi**2 * (4 / 27) * d**2))
# (ii) per-layer tilt contrast (H_S, classical): geodesic interpolation at constant speed between S_b and S_a(y):
#      K = kappa eps_L <Delta^2 theta0(y)^2>, field-dependent, 0 at y = 0, -> (pi^2/4)<D^2> = pi^2/108
for qa in [0.0, 0.1, 0.16, 0.3, 0.9]:
    y = y_of_q(qa) if qa > 0 else 0.0
    rows.append((f"H_S tilt, q = {qa} a0 (y = {y:.4f})", np.sum(wq * Dq**2 * tilt_angle(y, Dq)**2)))
rows.append(("H_S tilt, strong-field limit pi^2/108", np.pi**2 / 108))
# (iii) zero-field register with the rotor norm: antipodal on the sphere of radius Delta (max over geodesics)
rows.append(("register of norm Delta, antipodal (Bloch): pi^2 <D^2> = pi^2/27", np.pi**2 * M2))
rows.append(("register of norm Delta, orthogonal: pi^2 <D^2>/4", np.pi**2 * M2 / 4))
rows.append(("relation of 1173: 3 pi^2/4", c1173))
print("   reading                                                    c          c/(3pi^2/4)    V_inf(kappa=0.1) [km/s]")
for lab, c in rows:
    K = c * KAPPA * EPS_L
    print(f"   {lab:58s} {c:10.4e}   {c/c1173:10.3e}   {V_inf(K):8.3f}")
print(f"\n   needed register weight for 3pi^2/4 with K = kappa eps_L Delta_eff^2 pi^2: Delta_eff^2 = 3/4 -> Delta_eff = {np.sqrt(0.75):.4f} B"
      f" = {np.sqrt(0.75)/DMAX:.2f} Delta_max ; ratio (3/4)/<D^2> = {0.75/M2:.2f} = 81/4")
print(f"   kappa required by the natural model (c = pi^2/27) to give V_inf = 16.5 km/s: "
      f"kappa = (3/2) sigma*^2 V_inf^2/a0^2 = {1.5*SIGS**2*16.5**2/A0**2:.3f} kpc^2 (1173: (2/27) -> {(2/27)*SIGS**2*16.5**2/A0**2:.4f})")

print("\n   Other 'natural' normalisations (to show the spread; none is derived):")
for lab, c in [("quantum <S^2> = 4 Delta^2, antipodal: 4 pi^2/27", 4 * np.pi**2 / 27),
               ("sum over the 6 rotors of a pair of trios x pi^2/27", 6 * np.pi**2 / 27),
               ("6 rotors x quantum 4 Delta^2: 24 pi^2/27", 24 * np.pi**2 / 27),
               ("6 rotors x tangent zero point 3 Delta^2: 18 pi^2/27", 18 * np.pi**2 / 27)]:
    print(f"   {lab:58s} {c:8.3f}   {c/c1173:8.3f}")
