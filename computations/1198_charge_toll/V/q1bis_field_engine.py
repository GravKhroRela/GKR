"""Q1bis: engine depending on the total field g = b + h: Delta = -W(g) U + rho_c dmu + Pi.
Background: g = 0 -> W(0) = 0 -> closed if Pi > 0. Excess regions open if W(g) U > rho_c dmu + Pi.
How large must W be, compared to the field energy g^2/2, and does it also act where h < p (deficit)?"""
import numpy as np
from core import *

rows = []
print("%-26s %8s %8s %7s %9s %10s %10s %10s" % ("object", "r kpc", "g", "h/p", "rho_c", "dmu_need", "W_req", "W_req/g^2"))
allpts = []
for lab, H in [("halo 1e10", Halo(1e10)), ("halo 1e11", Halo(1e11)), ("halo 3e11", Halo(3e11)), ("halo 1e12", Halo(1e12)),
               ("halo 3e12", Halo(3e12)), ("ell M500=2e12", halo_from_M500(2e12)), ("ell M500=5e12", halo_from_M500(5e12))]:
    r = np.geomspace(1e-3 * H.R500, 3 * H.R200, 800)
    b, h, p = H.fields(r)
    g = b + h
    sig2 = H.Vc2(r) / 2
    rc = H.rho_c(r)
    exc = h > p * 1.05
    dmu = np.where(exc, sig2 * np.log(np.maximum(h / p, 1) / 1.05), 0)      # thermal (most favourable) toll needed
    Wreq = np.where(exc, (rc * dmu + PI_COEX) / U, 0)
    for k in np.where(exc)[0]:
        allpts.append((g[k], Wreq[k], h[k] / p[k], lab, r[k]))
    if exc.any():
        i = np.argmax(np.where(exc, h / p, 0))
        print("%-26s %8.2f %8.4f %7.3f %9.2e %10.3e %10.3e %10.3f" % (lab, r[i], g[i], h[i] / p[i], rc[i], dmu[i], Wreq[i], Wreq[i] / g[i]**2))
    # deficit points (h < p): the law b + p holds there in the open phase without any W
    dfc = h < p
    for k in np.where(dfc)[0]:
        allpts.append((g[k], -1.0, h[k] / p[k], lab, r[k]))

pts = sorted(allpts)
gs = np.array([x[0] for x in pts]); W = np.array([x[1] for x in pts])
# minimal monotone (non-decreasing in g) W meeting all excess requirements
Wmin = np.maximum.accumulate(np.where(W > 0, W, 0))
print("\nMinimal non-decreasing W(g) meeting every excess point (thermal toll, the most favourable):")
print("%10s %12s %12s" % ("g", "W_min", "W_min/g^2"))
for gg in [0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10]:
    j = np.searchsorted(gs, gg) - 1
    if j >= 0:
        print("%10.3f %12.4e %12.4f" % (gg, Wmin[j], Wmin[j] / gg**2))
# deficit points that the same W would open, with the size of the change it induces in the law
dpts = [(x[0], x[2], x[3], x[4]) for x in pts if x[1] < 0]
ng = sum(1 for x in dpts if x[0] >= gs[W > 0].min())
print("\ndeficit points (h<p) with g above the smallest excess g = %.4f: %d of %d" % (gs[W > 0].min(), ng, len(dpts)))
print("Size of the change of the field equation: for W = w g^n the open-phase coefficient changes by n W/g^2 (relative).")
print("Examples of deficit points sharing g with excess points (would be opened and their law changed):")
shown = 0
for gd, hp, lab, rr in dpts:
    if gd > 0.05 and shown < 12 and (shown == 0 or abs(np.log(gd / last)) > 0.4):
        j = np.searchsorted(gs, gd) - 1
        print("   %-16s r=%7.1f kpc g=%.3f h/p=%.3f  W_min(g)/g^2=%.4f -> relative change of the law ~ %.3f (n=2)"
              % (lab, rr, gd, hp, Wmin[j] / gd**2, 2 * Wmin[j] / gd**2))
        last = gd; shown += 1

# virial scaling: rho_c dmu/(U g^2) = f_c-local * dmu * 4 pi G rho_c / (a0 g)^2 ; for an isothermal sphere 4 pi G rho = V^2/r^2, a0 g = V^2/r
print("\nScaling (singular isothermal sphere, charge fraction f): rho_c dmu / (U g^2) = f dmu / V_c^2 = f ln(h/p)/2 for a thermal toll.")
for hp in [1.2, 1.5, 2.0]:
    print("   h/p=%.1f, f=0.84: W/g^2 >= %.3f" % (hp, 0.84 * np.log(hp / 1.05) / 2))
