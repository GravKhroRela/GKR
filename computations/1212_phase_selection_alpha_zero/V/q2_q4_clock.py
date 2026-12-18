"""Q2 / Q4: what L_TPsi does to the clock when alpha = 0, and local consequences.

L_TPsi = (c^2 lC^2 gamma/2) |(n.d + i Q_T/lC) Psi|^2 , Psi = A e^{-i phi}
       = (gamma c^2/2) [lC^2 (n.dA)^2 + rho (Q_T - g_rel Qphi)^2],  Qphi = lC sqrt(-dphi.dphi),
g_rel = -n.u (Lorentz factor of the condensate flow u = -dphi/|dphi| seen by the slices).
With w = dT: Q_T - g_rel Qphi = Hm(w)/Q_T,  Hm(w) = -w.w - Qphi (u.w).
"""
import numpy as np
from vcommon import *

print("=== 1. tilt cost in L_TPsi around the comoving slicing (u at rest, Qphi = 1) ===")
print("T = a x0 + b.x ; F/(gamma c^2 rho/2) = (Q_T - g_rel)^2, Q_T = sqrt(a^2-b^2), g_rel = a/Q_T")
for b in [1e-1, 3e-2, 1e-2, 3e-3]:
    a = 1.0
    Q = np.sqrt(a**2 - b**2); F = (Q - a / Q)**2
    print(f"  pure tilt b = {b:.0e} (a = 1): F = {F:.3e}, F/b^4 = {F/b**4:.4f}")
print("  -> no quadratic gradient term: F = (dT_0 - (grad dT)^2)^2 + ... (ghost-condensate form, no (lap)^2 term)")
for b in [1e-1, 1e-2]:
    a = (1 + np.sqrt(1 + 4 * b**2)) / 2       # solves a^2 - b^2 = a  (Hm = 0)
    Q = np.sqrt(a**2 - b**2)
    print(f"  tilt b = {b:.0e} with a = {a:.8f}: Hm = {a**2-b**2-a:.1e}, F = {(Q-a/Q)**2:.1e}  (exact zero-cost family)")
print("  linearised Hm about w = -Qphi u: dHm = Qphi u.d(dT) -> dT constant along the flow (frozen, advected)")
print("  characteristics of Hm = 0: dx/ds = dHm/dw = -2w - Qphi u = Qphi u  -> comoving with the charge")

print("\n=== 2. can L_TPsi hold the slices against the penalty? ===")
print(f"  max tilt cost (v_t -> c): gamma c^2 rho/8 = {GAMMA*c**2/8:.3e} rho  vs latent gain sigma*^2 rho = {SIG**2:.3e} rho")
for vt in [30e3, 210e3, 3e6]:
    print(f"  tilt v_t = {vt/1e3:6.0f} km/s: cost/gain = {GAMMA*c**2*(vt**2/(2*c**2))**2/2/SIG**2:.2e}")

print("\n=== 3. effective penalty of a finite polarised region (quasi-static clock) ===")
print("  minimise  sum_x [alpha_b + dlam*lam(x)] K(x)^2  with sum_x K(x) fixed (= global expansion)")
def net_penalty(alpha_b, dlam, lam):
    w = alpha_b + dlam * lam
    if np.any(w == 0):
        return 0.0   # K can be put where the weight vanishes
    K = (1 / w) / np.mean(1 / w)          # optimal K, mean 1 (units of 3H/c)
    return np.mean(w * K**2) - alpha_b    # extra cost vs no-domain state (alpha_b * 1^2)
N = 200000
x = (np.arange(N) + 0.5) / N
dlam = 1e-6
for fill in [0.01, 0.1]:
    lam = (x < fill).astype(float)
    for ab in [3e-6, 1e-6, 1e-7, 1e-9, 0.0]:
        ext = net_penalty(ab, dlam, lam) / fill if fill > 0 else 0
        th = ab * dlam / (ab + dlam) if ab + dlam > 0 else 0
        print(f"  top-hat fill {fill:4.2f}, alpha_b = {ab:.0e}: net coefficient per polarised volume = {ext:.3e}"
              f"  (formula alpha_b dlam/(alpha_b+dlam) = {th:.3e}; bare dlam = {dlam:.0e})")
for Ng in [1000, 10000, 100000]:
    xx = (np.arange(Ng) + 0.5) / Ng
    lam = np.cos(np.pi * xx)**2                      # smooth mode with nodes
    w = dlam * lam
    K = (1 / w) / np.mean(1 / w)
    print(f"  cos^2 mode, alpha_b = 0, grid {Ng}: <dlam lam K^2>/<dlam lam> = {np.mean(w*K**2)/np.mean(w):.3e} (-> 0)")

print("\n=== 4. clock relaxation time (alpha = 0, no completion): omega^2 = P dlam lam k^4/(gamma rho) ===")
for z, Lphys, lam in [(0, 1 * Mpc, 1.0), (0, 1 * Mpc, 1e-16), (0, 1 * Mpc, 1e-93), (10, 0.1 * Mpc, 1.0), (0, 1 * kpc, 1e-93)]:
    rho = rho_c_bar(z)
    t = np.sqrt(GAMMA * rho / (P * dlam * lam)) * Lphys**2
    print(f"  z={z:2d}, L={Lphys/kpc:7.0f} kpc, lam={lam:.0e}: t_relax = {t:.2e} s = {t*H(z):.2e} / H(z)  (light time {Lphys/c*H(z):.2e}/H)")
print("  with the v26 completion (alpha_hat ~ dlam in the domain) the clock mode has speed c: t_relax ~ L/c")

print("\n=== 5. local clock mode inside a polarised domain ===")
for rho_Msun_pc3 in [0.05, 1e-3, 1e-5]:
    rho = rho_Msun_pc3 * Msun / (3.0857e16)**3
    k = 1 / (0.5 * 3.0857e16)
    vg = 2 * np.sqrt(P * dlam / (GAMMA * rho)) * k
    print(f"  rho = {rho_Msun_pc3:.0e} Msun/pc^3: v_T^2 > 0 (stable), Lifshitz omega ~ k^2, group velocity at k = 1/l_Psi: {vg/c:.2e} c")

print("\n=== 6. khronometric PPN (Blas-Sanctuary form), beta = 0 ===")
def a1(al, be, la): return 4 * (al - 2 * be) / (be - 1)
def a2(al, be, la):
    return (al - 2*be) * (-be**2 + be*(al - 3) + al + la*(-1 - 3*be + 2*al)) / ((la + be) * (be - 1) * (al - 2))
al = 3e-6
print(f"  check v26: alpha={al}, lam = alpha/(1-2alpha): alpha1 = {a1(al,0,al/(1-2*al)):.3e} (= -4alpha), alpha2 = {a2(al,0,al/(1-2*al)):.2e}")
print(f"  check v26 unsmoothed penalty: lam = 2 alpha/(1-2alpha): alpha2 = {a2(al,0,2*al/(1-2*al)):.3e}  (-alpha/4 = {-al/4:.3e})")
for dl in [1e-6, 1e-3, 3e-2]:
    print(f"  alpha = beta = 0, lam = dlam = {dl:.0e}: alpha1 = {a1(0,0,dl):.1e}, alpha2 = {a2(0,0,dl):.1e}")
    ah = dl / (1 + 2 * dl)
    print(f"     with completion alpha_hat = dlam/(1+2dlam) = {ah:.3e}: alpha1 = {a1(ah,0,dl):.3e}, alpha2 = {a2(ah,0,dl):.1e}")
lpsi = 0.5 * 3.0857e16
for name, r in [("binary pulsar orbit (~1e9 m)", 1e9), ("neutron star (1e4 m)", 1e4), ("Solar System (40 AU)", 40 * 1.496e11)]:
    print(f"  smoothing suppression (r/l_Psi)^2 for {name}: {(r/lpsi)**2:.1e}")
print("  bounds: |alpha2_hat| < 1.6e-9 (solitary MSPs), |alpha1_hat| < 2.1e-5 (binaries)")

print("\n=== 7. G_cos with alpha = 0 and a global (unweighted) lambda: G_cos/G_N = (2+beta+3 lam)/(2-alpha) ===")
for dl in [1e-6, 1e-2]:
    print(f"  if dlam were not multiplied by lam(u): G_cos/G - 1 = {1.5*dl:.1e}; with lam(u) = 0 on the background: 0 exactly")
