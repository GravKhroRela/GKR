"""V2: pressure that a pair-field term -h(r)|A| exerts on the 1216 wall families.
Extended 1216 identity: F_new = F_old(profile) + dF,  dF = W(0)-W(inf) + int dW/dr|_u dr = -int h'(r)|A(r)| dr.
For a self-consistent nonlocal term -1/2 int int |A| J |A|, the same formula holds with h = J*|A| (h_eff).
F_old (Pi0 units) from 1216 v3_flat_core_out.txt.
"""
import numpy as np
from lib1224 import *

F1216 = {(180, 25): 76.37, (180, 100): 17.31, (180, 300): 4.44, (180, 600): 1.83,
         (250, 25): 54.54, (250, 100): 12.69, (250, 300): 3.60, (250, 600): 1.63}

def grid(r0, w):
    return np.unique(np.concatenate([np.linspace(0.5, r0 + w + 1, 2500), np.geomspace(r0 + w + 1, r0 + w + 6000, 600)]))

def dF_of(h, r, absA):
    return -np.trapezoid(np.gradient(h, r) * absA, r)

# ---- (0) identity check on an arbitrary (non-stationary) profile, toy energy W = -h(r)|A(u)| only
r = np.linspace(0.01, 2000, 400001)
u = step_u(r, 250, 300)
absA = np.abs(A_of(u))
h = PI0 * (1 + np.tanh((r - 500) / 80))         # arbitrary
W = -h * absA
dWdr_explicit = -np.gradient(h, r) * absA
lhs = W[0] - W[-1] + np.trapezoid(dWdr_explicit, r)
rhs = np.trapezoid(h * np.gradient(absA, r), r)
print("(0) calculus check: W(0)-W(inf)+int dW/dr|_u = %.6f Pi0 ; int h |A|' dr = %.6f Pi0" % (lhs / PI0, rhs / PI0))
print("    uniform h: dF = %.2e Pi0 (|A| vanishes in both bulk phases)" % (dF_of(PI0 * np.ones_like(r), r, absA) / PI0))
print("    general uniform field coupled to X(lam): dF = -h [X(lam_c) - X(0)] ; X = lam -> -h ; X = |A| -> 0 ; X = A^2 -> 0\n")

# ---- (1) self-consistent wall field h = j * Yuk_L * |A|  and (2) domain proximity h = j * Yuk_L * lam
NFW_M200, NFW_c = 1.2e12, 10.0
R200 = (3 * NFW_M200 / (4 * np.pi * 200 * RHOBAR / 0.262))**(1 / 3)
rs = R200 / NFW_c
rho_s = NFW_M200 / (4 * np.pi * rs**3 * (np.log(1 + NFW_c) - NFW_c / (1 + NFW_c)))
rho_nfw = lambda r: rho_s / ((r / rs) * (1 + r / rs)**2)
print("NFW (unlabelled infall model): M200=%.1e, R200=%.0f kpc; rho(300)=%.0f rhobar, rho(500)=%.0f rhobar, sig*^2 rho(500)=%.2f Pi0\n"
      % (NFW_M200, R200, rho_nfw(300) / RHOBAR, rho_nfw(500) / RHOBAR, SIGS**2 * rho_nfw(500) / PI0))
# labelled law charge inside r_ex
rr = np.linspace(1, REX, 400)
qq = np.array([q_law(g) for g in gb(rr)])
MM = qq * rr**2 / G
rho_law_tab = np.gradient(MM, rr) / (4 * np.pi * rr**2)
rho_law = lambda r: np.where(r < REX, np.interp(r, rr, rho_law_tab), 0.0)
print("law charge: rho(r_ex-) = %.0f rhobar, sig*^2 rho = %.1f Pi0\n" % (rho_law(179.9) / RHOBAR, SIGS**2 * rho_law(179.9) / PI0))

Ls = [5, 30, 100, 300, 1000, 3000]
print("dF per unit source strength (Pi0 units); negative = outward help. j = Jtilde(0) in Pi0.")
print(" r0   w  R_h |  F1216 | self-field |A|*Yuk_L : dF/j for L = " + " ".join("%6d" % L for L in Ls))
rows = []
for (r0, w), F in F1216.items():
    r = grid(r0, w)
    u = step_u(r, r0, w); absA = np.abs(A_of(u)); lam = lam_of(u)
    out = []
    for L in Ls:
        heff = yukawa_conv(absA, r, L)
        out.append(dF_of(heff, r, absA))
    rows.append((r0, w, F, out))
    print("%4d %4d %4d | %6.2f | " % (r0, w, r0 + w / 2, F) + " ".join("%+7.3f" % x for x in out))
print("\n r0   w | proximity from the domain, h = Yuk_L * lam : dF/j for the same L")
for (r0, w), F in F1216.items():
    r = grid(r0, w)
    u = step_u(r, r0, w); absA = np.abs(A_of(u)); lam = lam_of(u)
    out = [dF_of(yukawa_conv(lam, r, L), r, absA) for L in Ls]
    print("%4d %4d | " % (r0, w) + " ".join("%+7.3f" % x for x in out))
print("\n r0   w | charge-sourced h = eta sig*^2 rho : dF/eta for rho = labelled law charge | rho = NFW (all charge)")
for (r0, w), F in F1216.items():
    r = grid(r0, w)
    u = step_u(r, r0, w); absA = np.abs(A_of(u))
    a = dF_of(SIGS**2 * rho_law(r), r, absA) / PI0
    b = dF_of(SIGS**2 * rho_nfw(r), r, absA) / PI0
    print("%4d %4d |   %+8.4f   |   %+8.4f" % (r0, w, a, b))

print("\nRing field (posed): h = h0 on the outer half of the wall and beyond -> dF = -h0/2 exactly;")
print("required h0 = 2F:  " + ", ".join("R_h=%d: %.1f Pi0" % (r0 + w / 2, 2 * F) for (r0, w), F in F1216.items()))
print("\nBackground bound on a positive kernel: local mass at u=0 is (pi^2/4)[U_lam(0) - j/2] -> j < 2 U_bg(0) = %.2f Pi0 today" % (2 * (1 - 1 / 25.1)))
