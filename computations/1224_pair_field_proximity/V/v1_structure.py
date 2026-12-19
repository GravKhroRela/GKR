"""V1: structural identities behind Q1 (symmetry, poles, A^2 term already in the action)."""
import numpy as np
from lib1224 import *

rng = np.random.default_rng(1224)
u = rng.uniform(-3, 3, 200000)
l, A = lam_of(u), A_of(u)
print("== (a) lam is even and 2-periodic in u; A is odd under u->-u and under u->2-u")
print("  max|lam(u)-lam(-u)| = %.1e ; max|lam(u)-lam(2-u)| = %.1e" % (np.abs(l - lam_of(-u)).max(), np.abs(l - lam_of(2 - u)).max()))
print("  max|A(u)+A(-u)|     = %.1e ; max|A(u)+A(2-u)|     = %.1e" % (np.abs(A + A_of(-u)).max(), np.abs(A + A_of(2 - u)).max()))
print("== (b) A^2 = lam(1-lam); dlam/du = pi A; (1-2lam)^2 + 4A^2 = 1")
h = 1e-6
dl = (lam_of(u + h) - lam_of(u - h)) / (2 * h)
print("  max|A^2-lam(1-lam)| = %.1e ; max|dlam/du - pi A| = %.1e ; max|nz^2+nperp^2-1| = %.1e"
      % (np.abs(A**2 - l * (1 - l)).max(), np.abs(dl - np.pi * A).max(), np.abs((1 - 2 * l)**2 + 4 * A**2 - 1).max()))
print("  => K_u u'^2/2 = K_u lam'^2 / (2 pi^2 lam(1-lam)) : Fisher-Rao metric of a Bernoulli(lam) variable")
x = rng.uniform(0.01, 0.99, 5)
for xx in x:
    up = rng.normal()
    uu = 2 / np.pi * np.arcsin(np.sqrt(xx))
    lp = np.pi * A_of(uu) * up
    print("    lam=%.3f: u'^2 = %.10f, lam'^2/(pi^2 lam(1-lam)) = %.10f" % (xx, up**2, lp**2 / (np.pi**2 * xx * (1 - xx))))

print("== (c) every force on u carries a factor A: dE/du = pi A dE/dlam -> poles are fixed points for ANY sources")
print("  (no function of lam alone has dE/du != 0 at u = 0 or 1)")

print("== (d) the selection energy already contains a bilinear in the pair amplitude:")
print("  E(lam) = Pi(lam) - lam S + lam U1(q)/4piG + A^2 q^2/8piG   (check against article form)")
for q in [0.005 * A0, 0.0461 * A0, 0.2 * A0]:
    for rho in [0.0, 100 * RHOBAR]:
        ll = np.linspace(0, 1, 11)
        e1 = sel_energy(ll, q, rho)
        e2 = Pi(ll) - ll * SIGS**2 * rho + ll * U1(q) / FOURPIG + ll * (1 - ll) * q**2 / (2 * FOURPIG)
        print("   q/a0=%.4f rho=%5.0f rhobar: max diff = %.2e Pi0 ; A^2 coefficient q^2/8piG = %.3f Pi0"
              % (q / A0, rho / RHOBAR, np.abs(e1 - e2).max() / PI0, q**2 / (2 * FOURPIG) / PI0))
print("  sign: +A^2 q^2/8piG >= 0 = REPULSIVE pair term (anti-proximity); in pseudo-spin language")
print("  A^2 = (1-nz^2)/4, i.e. an easy-axis anisotropy -(q^2/32piG) nz^2 favouring the poles (type I, beta<0).")

print("== (e) isotropic exchange -J n_i.n_j: local parts cancel exactly; XY-only exchange leaves -4J A^2")
ui, uj = rng.uniform(0, 1, 5), rng.uniform(0, 1, 5)
for a, b in zip(ui, uj):
    nz = lambda x: 1 - 2 * lam_of(x)
    tot = nz(a) * nz(b) + 4 * A_of(a) * A_of(b)
    print("   u_i=%.3f u_j=%.3f: nz nz' + 4AA' = %.12f, cos(pi(u_i-u_j)) = %.12f" % (a, b, tot, np.cos(np.pi * (a - b))))
print("   -> Heisenberg exchange = K_u-type stiffness only (nothing new); its transverse half alone =")
print("      Josephson -4J A_i A_j = -4J A^2 (local, = -4J lam(1-lam)) + 2J (A_i - A_j)^2.")

print("== (f) E's remark 2: d/du[-h A] at u=0 is -pi h/2 (not -pi h) with A = sin(pi u)/2;")
print("   induced background activity for small h: lam_bg = h^2/(4 U_lam(0)^2) (quadratic in h)")
for hh in [0.01, 0.1, 0.5]:
    Ul0 = PI0 * (1 - 1 / 25.1)          # background: Pi'(0) - sig*^2 rhobar, sig*^2 rhobar = Pi0/25.1
    uu = np.linspace(0, 0.5, 200001)
    E = Pi(lam_of(uu)) - lam_of(uu) * PI0 / 25.1 - hh * PI0 * A_of(uu)
    i = np.argmin(E)
    print("   h=%.2f Pi0: numerical lam_bg = %.3e, formula = %.3e" % (hh, lam_of(uu[i]), (hh * PI0)**2 / (4 * Ul0**2)))
