"""1226 V - push of a phonon-mediated pair field on the wall (spherical, static).
Identity (1216, extended in 1224; re-derived here for W = -h(r) X(lam)): Delta F = -int h'(r) X dr (Delta F > 0: inward).
Cases: (i) odd phonon, self-consistent h = j * (Y_L * A), Yukawa of range L normalized to unit integral;
(ii) phonon living in the active phase only, h = g(r) (Y_L * g A), g = sqrt(j) lam;
(iii) local term -(j(r)/2) A^2 with j growing outward (anti-proximity, the only pushing sign), j <= j_max.
Analytic bounds: (i) push <= j/4 ; (iii) push <= j_max/8 (A^2 <= 1/4).  Deficit to beat: >= 1.6 Pi0."""
import numpy as np
from scipy.integrate import simpson

def step_u(r, r0, w):
    t = np.clip((r - r0) / w, 0, 1)
    return 1 - t**3 * (10 - 15 * t + 6 * t**2)

def yuk(f, r, L):
    dr = np.gradient(r); R, Rp = np.meshgrid(r, r, indexing='ij')
    K = (np.exp(-np.abs(R - Rp) / L) - np.exp(-(R + Rp) / L)) / (2 * L * R * Rp)
    return K @ (f * Rp[0]**2 * dr)

r = np.linspace(1.0, 3000.0, 3000)
# normalisation check of the kernel: Y_L * 1 -> 1 far from origin
print("kernel check, Y_L*1 at r=1500 for L=100: %.4f" % yuk(np.ones_like(r), r, 100.0)[1500])
rows = []
for r0 in [180.0, 250.0, 350.0]:
    for w in [50.0, 200.0, 600.0]:
        u = step_u(r, r0, w); lam = np.sin(np.pi * u / 2)**2; A = np.sin(np.pi * u) / 2
        for L in [5.0, 30.0, 100.0, 300.0, 1000.0]:
            h = yuk(A, r, L)                       # per unit j
            dF1 = -simpson(np.gradient(h, r) * A, x=r)
            g = lam
            h2 = g * yuk(g * A, r, L)
            dF2 = -simpson(np.gradient(h2, r) * A, x=r)
            rows.append((r0, w, L, dF1, dF2))
rows = np.array(rows)
print("\n(i) odd phonon, uniform coupling: Delta F / j   (positive = inward)")
print("    min %.4f  max %.4f   (analytic bound on outward push: 0.25)" % (rows[:, 3].min(), rows[:, 3].max()))
print("(ii) phonon only in the active phase (g ~ lam): Delta F / j")
print("    min %.4f  max %.4f" % (rows[:, 4].min(), rows[:, 4].max()))
for row in rows[::5]:
    print("    r0=%5.0f w=%4.0f L=%5.0f : (i) %+.4f  (ii) %+.4f" % tuple(row))

print("\n(iii) local -(j(r)/2)A^2, j rising outward from 0 to j_max across the wall (best case: step at mid-wall)")
for w in [50.0, 200.0, 600.0]:
    u = step_u(r, 250.0, w); A2 = (np.sin(np.pi * u) / 2)**2
    best = 0.0
    for rc in np.linspace(250, 250 + w, 41):
        for s in [1.0, 5.0, 20.0]:
            jr = 0.5 * (1 + np.tanh((r - rc) / s))       # j_max = 1
            dF = -simpson(np.gradient(0.5 * jr, r) * A2, x=r)
            best = min(best, dF)
    print("    w=%4.0f: best outward push = %.4f j_max  (bound 0.125) -> with j_max = 1.92 Pi0: %.3f Pi0" % (w, -best, -best * 1.92))
print("\nDeficit (article): >= 1.6 Pi0 (broad wall), 13-17 Pi0 (R_h 230-300 kpc), 55-76 Pi0 (thin, r_ex).")
print("Max outward push of any background-compatible pair-channel term: j/4 <= 0.48 Pi0 (A-linear), j/8 <= 0.24 Pi0 (A^2 local).")

print("\n(iv) phonon living in the blocked phase only (g ~ 1 - lam, background bound applies): Delta F / j")
vals = []
for r0 in [180.0, 250.0, 350.0]:
    for w in [50.0, 200.0, 600.0]:
        u = step_u(r, r0, w); lam = np.sin(np.pi * u / 2)**2; A = np.sin(np.pi * u) / 2
        for L in [5.0, 30.0, 100.0, 300.0, 1000.0]:
            g = 1 - lam
            h = g * yuk(g * A, r, L)
            vals.append(-simpson(np.gradient(h, r) * A, x=r))
vals = np.array(vals)
print("    min %.4f  max %.4f  -> best outward push with j = 1.92 Pi0: %.3f Pi0" % (vals.min(), vals.max(), max(0, -vals.min()) * 1.92))
