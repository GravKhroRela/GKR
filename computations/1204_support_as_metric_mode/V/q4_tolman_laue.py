#!/usr/bin/env python3
"""V_1204 / script 4: Q4, Tolman-Laue and the wall.
GR (alpha = 0). Field equations (derived): lap psi = 4piG J1 ; lap phi = 4piG (J1 + J2),
J1 = energy density, J2 = T^kk (trace of the stress; = 3p if isotropic).
Cases (spherical, radial grid):
 (W) charge a = 0, b = 1 uniform in a ball of radius R (3p = rho_c, energy 0), pressure held by a
     massless spherical wall of tension tau = pR/2 (Young-Laplace => int T^kk = 0, Laue).
 (S) charge a = 0, b = 1 with a NON-uniform profile and isotropic pressure: d_i p != 0 cannot be
     balanced at O(G^0) -> not static without extra (anisotropic) stresses.
 (A) anisotropic self-stress T^ij = (delta_ij lap - d_i d_j) Phi with lap Phi = f/2 (trace = f):
     conserved identically, local trace arbitrary; compact Phi => int T^kk = 0 (Laue);
     Phi = potential of f (non-compact, stress ~ 1/r^3) => int_{r<R} T^kk -> int f (Laue evaded,
     but stress extends to infinity and the slip sigma = 8piG Phi is long range).
"""
import numpy as np
G = 1.0
out = []
r = np.linspace(1e-6, 200.0, 2000001); dr = r[1] - r[0]
def cumtrapz(y):
    c = np.zeros_like(y); c[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * dr); return c
def pot(src, shell=None):
    """lap u = 4piG src (+ shell: (Rs, Q) surface source of total charge Q at r = Rs)"""
    Menc = cumtrapz(4 * np.pi * r ** 2 * src)
    outer = cumtrapz(4 * np.pi * r * src); outer = outer[-1] - outer
    u = -G * (Menc / r + outer)
    if shell is not None:
        Rs, Q = shell
        u += -G * Q * np.where(r < Rs, 1 / Rs, 1 / r)
    return u

# ---------- (W) uniform ball + wall ----------
R = 5.0; rho_c0 = 1.0
inside = (r < R).astype(float)
rho_c = rho_c0 * inside                    # the "active density" the charge is meant to have
J1 = 0.0 * rho_c                           # a = 0
p = rho_c0 / 3 * inside                    # b = 1 : 3p = rho_c
tau = p[0] * R / 2                         # Young-Laplace
Qwall = -2 * tau * 4 * np.pi * R ** 2      # wall trace: T^kk = -2 tau delta(r-R)
Q3p = np.trapezoid(3 * p * 4 * np.pi * r ** 2, r)
out.append("(W) uniform charge a=0, b=1 in a ball R=5 + wall (tension tau = pR/2)")
out.append(f"   int 3p d^3x = {Q3p:+.6f}, wall int T^kk = {Qwall:+.6f}, total = {Q3p+Qwall:+.2e}  (Laue)")
psi_c = pot(J1)
phi_c = pot(J1 + 3 * p, shell=(R, Qwall))
phi_N = pot(rho_c)
for rr in (1.0, 3.0, 4.9, 5.1, 10.0, 50.0):
    i = np.searchsorted(r, rr)
    gN = G * np.trapezoid((rho_c * 4 * np.pi * r ** 2)[:i], r[:i]) / rr ** 2
    gc = -(phi_c[i + 1] - phi_c[i - 1]) / (2 * dr) * -1
    out.append(f"   r={rr:5.1f}: force on a baryon / Newtonian force of rho_c = {gc/gN if gN>0 else float('nan'):+.5f} ;"
               f" psi_c = {psi_c[i]:+.2e} ; lens/dyn (phi+psi)/(2phi) = {0.5*(phi_c[i]+psi_c[i])/phi_c[i] if abs(phi_c[i])>1e-12 else float('nan'):+.3f}")
E_self = 0.5 * (np.trapezoid(J1 * phi_c * 4 * np.pi * r ** 2, r) + np.trapezoid(3 * p * psi_c * 4 * np.pi * r ** 2, r) + Qwall * psi_c[np.searchsorted(r, R)])
E_N = 0.5 * np.trapezoid(rho_c * phi_N * 4 * np.pi * r ** 2, r)
out.append(f"   self-energy of charge+wall = {E_self:+.3e}  (Newtonian of rho_c: {E_N:+.4f})")
out.append("   far field (r > R): exterior mass = int J1 + wall energy = 0 -> interaction with outside baryons 0, not 1;")
out.append("   interior: wall potential constant inside a SPHERE -> interior force normal (I=1 locally) but lensing 1/2.")
out.append("   inertia of charge+wall = total energy = 0 (+ wall energy) : the charge region carries no inertial mass.")

# ---------- (S) non-uniform isotropic pressure ----------
out.append("")
out.append("(S) non-uniform charge with isotropic pressure p = rho_c/3 (b = 1): static conservation d_j T^ij = d_i p = 0")
rc = np.exp(-r ** 2 / 8)
dp = np.gradient(rc / 3, r)
out.append(f"   max |d_r p| = {np.max(np.abs(dp)):.3e} != 0 ; gravitational body force (J1+p) grad phi is O(G) -> cannot balance an O(1) gradient")
out.append("   => an isotropic-pressure charge must be UNIFORM inside its domain (p const), contrary to a q(x) following the baryons.")

# ---------- (A) anisotropic self-stress ----------
out.append("")
out.append("(A) anisotropic self-stress T^ij = (delta_ij lap - d_i d_j) Phi : d_i T^ij = 0 identically, T^kk = 2 lap Phi")
f = np.exp(-r ** 2 / 2)                       # desired local trace (b * rho_c with b = 1)
Ftot = np.trapezoid(f * 4 * np.pi * r ** 2, r)
# (A1) non-compact: Phi = solution of lap Phi = f/2, Phi ~ -Ftot/(8 pi r)
Menc = cumtrapz(4 * np.pi * r ** 2 * f / 2)
dPhi = Menc / (4 * np.pi * r ** 2)            # Phi' = (1/4pi r^2) int lap Phi
trace_int = 2 * 4 * np.pi * r ** 2 * dPhi     # int_{r<R} 2 lap Phi = 2 * 4 pi R^2 Phi'(R)
for Rr in (2.0, 5.0, 20.0, 100.0):
    i = np.searchsorted(r, Rr)
    out.append(f"   non-compact Phi: int_(r<{Rr:5.1f}) T^kk = {trace_int[i]:.6f}   (int f = {Ftot:.6f}) ; |T_rr|(R) ~ {abs(2*dPhi[i]/Rr):.2e} ~ 1/R^3")
# (A2) compact: Phi = Phi_noncompact * window -> Laue
win = 0.5 * (1 - np.tanh((r - 10.0) / 1.0))
Phi = -cumtrapz(dPhi[::-1])[::-1]             # Phi(r) = -int_r^inf Phi'
Phi = Phi - Phi[-1]
Phic = Phi * win
lapPhic = np.gradient(r ** 2 * np.gradient(Phic, r), r) / r ** 2
out.append(f"   compact Phi (window at r~10): int T^kk = {np.trapezoid(2*lapPhic*4*np.pi*r**2, r):+.2e}  (Laue: 0)")
out.append("   => a self-stressed medium can have local trace = rho_c anywhere, but if the stress is confined the")
out.append("      trace integrates to zero (compensating regions of opposite trace, where rho_c = 0 or b != 1);")
out.append("      if not confined, the stress falls as 1/r^3 to infinity and sigma = 8piG Phi ~ 1/r: long-range slip,")
out.append("      psi_c = 0 for a = 0 -> lensing mass = 1/2 dynamical mass everywhere (gamma_c = 0).")

txt = "\n".join(out); print(txt)
open(__file__.replace('.py', '_output.txt'), 'w').write(txt + "\n")
