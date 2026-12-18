"""Q2: effective khronometric alpha in the hybrid, PPN orders of magnitude, cosmological accelerations (V, 1208).

Static energy density (units 1/(8 pi G)):  L(a) = (1 - lam*alpha/2) a^2 + lam * 8 pi G A W_t(a/B0),
with B0 = 6 a0, eta = 2 pi G A / B0^2 = 1  ->  8 pi G A W_t(z) = 4 B0^2 W_t(z).
Perturbations about a background a_bg: longitudinal stiffness L''(a)/2 and transverse stiffness L'(a)/(2a).
GR (alpha = 0 khronometric) has both = 1. Define alpha_eff = 2 (1 - stiffness).
"""
import numpy as np
from hybrid_model import A0, Wt, dWt

B0 = 6*A0
def Lp(a, lam=1.0, alpha=2.0):
    return 2*(1 - lam*alpha/2)*a + lam*4*B0*dWt(a/B0)
def Lpp(a, lam=1.0, alpha=2.0, h=1e-4):
    return (Lp(a*(1 + h), lam, alpha) - Lp(a*(1 - h), lam, alpha))/(2*a*h)

print("Check W_t(0) =", Wt(0.0), " W_t'(0) =", dWt(0.0), " -> no contribution on an FLRW background where a = 0")
print("\nActive phase (lam=1, alpha=2): effective stiffness about background a")
print("  a/a0       long=L''/2   trans=L'/(2a)   alpha_eff,long  alpha_eff,trans   2a0/a")
for x in [1, 10, 1e2, 1e3, 5.385e5, 4.942e7]:
    a = x*A0
    lo = Lpp(a)/2; tr = Lp(a)/(2*a)
    print(f"  {x:9.3e}  {lo:.8f}   {tr:.8f}     {2*(1-lo):.3e}       {2*(1-tr):.3e}      {2/x:.3e}")
print("\nPure khronometric (no W_t) with lam*alpha: alpha1 = -4 alpha_eff (beta = 0), "
      "alpha2 = alpha_eff^2/(2(lambda'+beta)) -> singular if beta = lambda' = 0 (Blas-Pujolas-Sibiryakov 2010)")
x_earth = 4.942e7
a_eff = 2/x_earth
print(f"  Earth orbit, active phase, alpha_eff ~ 2a0/a = {a_eff:.2e}: |alpha1| ~ 4 alpha_eff = {4*a_eff:.1e} (LLR bound ~1e-4)")
for lb in [1e-7, 1e-4, 1e-2]:
    print(f"  beta+lambda' = {lb:.0e}: alpha2 ~ {a_eff**2/(2*lb):.1e} (bound ~1e-9 pulsars, 2.4e-7 solar spin) [heuristic]")

# Cosmological perturbation accelerations |grad Phi| ~ c^2 Phi k (1+z)
c = 2.998e8; MPC = 3.0857e22
print("\nPerturbation accelerations a_pert ~ c^2 Phi k_phys (Phi ~ 1e-5), units of a0:")
for z in [0, 10, 100, 1100, 1e4]:
    vals = [c**2*1e-5*(k/MPC)*(1 + z)/A0 for k in [0.01, 0.1, 1.0]]
    print(f"  z = {z:7.0f}: k = 0.01/0.1/1 Mpc^-1 -> {vals[0]:.2e} / {vals[1]:.2e} / {vals[2]:.2e} a0")
# BBN: horizon-scale perturbation acceleration ~ c Phi H, H = 1/(2t)
for t in [1.0, 180.0]:
    H = 1/(2*t)
    print(f"  BBN t = {t:5.0f} s: horizon-scale a_pert ~ c*Phi*H = {c*1e-5*H:.2e} m/s^2 = {c*1e-5*H/A0:.2e} a0")
print("\nG ratios (BPS 2010, eqs 5.30-5.32): G_N = G/(1 - alpha/2), G_cos = G/(1 + 3lambda'/2 + beta/2)")
for label, al, be, lp in [("pure khronometric alpha=2 (no W_t)", 2.0, 0, 0), ("hybrid frozen (alpha_eff=0)", 0.0, 0, 0),
                          ("hybrid active, strong field (alpha_eff ~ 0)", 0.0, 0, 0)]:
    GN = np.inf if al == 2 else 1/(1 - al/2); Gc = 1/(1 + 1.5*lp + be/2)
    print(f"  {label:45s}: G_N/G = {GN}, G_cos/G = {Gc}, G_cos/G_N = {Gc/GN if np.isfinite(GN) else 0.0}")
