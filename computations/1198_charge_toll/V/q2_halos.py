"""Q2: excess regions (h > p) in model halos and ellipticals; what the most favourable toll could dilute."""
import numpy as np
from core import *


def dmu_H1(rc):
    return (PI_BIRTH - PI_RET) / np.maximum(rc - RHO_BAR_C, 1e-30)


def dmu_H2(rc):
    return (PI_COEX - PI_RET) / np.maximum(rc - RHO_BAR_C, 1e-30)


def analyse(H, label):
    r = np.geomspace(1e-3 * H.R500, 3 * H.R200, 1500)
    b, h, p = H.fields(r)
    rc = H.rho_c(r)
    sig2 = H.Vc2(r) / 2
    exc = h > p
    print("\n=== %s : M200=%.2e M500=%.2e R500=%.1f R200=%.1f Re=%.2f c=%.2f M*=%.2e gas=%s"
          % (label, H.M200, H.M500, H.R500, H.R200, H.Re, H.c, H.Mstar, H.has_gas))
    ivs = intervals(exc, r)
    print("excess intervals (kpc):", ["%.2f-%.1f" % iv for iv in ivs],
          " in R500:", ["%.3f-%.2f" % (a / H.R500, c / H.R500) for a, c in ivs])
    if not exc.any():
        return None
    # local optimistic: each point its own dmu_max
    d1, d2 = dmu_H1(rc), dmu_H2(rc)
    D1 = np.exp(-d1 / sig2)                       # agitated dilution factor
    Dneed = p / h                                 # factor that brings h to p (uniform dilution inside r)
    cond_frac = np.minimum(d1 / FOURPIGK / rc, 1) # condensate: Delta rho / rho_c (capped at 1)
    need_frac = 1 - p / h
    # single constant dmu over the whole open excess region: limited by its densest point
    rcmax = rc[exc].max()
    dglob = dmu_H1(rcmax)
    Dglob = np.exp(-dglob / sig2)
    hp = h / p
    i = np.argmax(np.where(exc, hp, 0))
    print("max h/p = %.3f at r = %.2f kpc (%.3f R500): rho_c=%.3e, sigma=%.1f, dmu_H1=%.3e, dmu_H2=%.3e"
          % (hp[i], r[i], r[i] / H.R500, rc[i], np.sqrt(sig2[i]), d1[i], d2[i]))
    print("   agitated dilution at that point (local H1): exp(-dmu/sigma^2) = %.6f ; needed <= %.4f"
          % (D1[i], 1.05 * Dneed[i]))
    print("   dmu needed (agitated, h/p -> 1.05): %.3e (km/s)^2 = %.2f x dmu_H1"
          % (sig2[i] * np.log(hp[i] / 1.05), sig2[i] * np.log(hp[i] / 1.05) / d1[i]))
    print("   condensate: Delta rho/rho_c (H1) = %.3e ; needed %.3f ; dmu needed %.3e = %.2e x dmu_H1"
          % (d1[i] / FOURPIGK / rc[i], need_frac[i], FOURPIGK * rc[i] * (1 - 1.05 / hp[i]),
             FOURPIGK * rc[i] * (1 - 1.05 / hp[i]) / d1[i]))
    print("   densest point of excess region: rho_c=%.3e at r=%.3f kpc -> single dmu <= %.3e (km/s)^2 ; max(1-Dglob)=%.2e"
          % (rcmax, r[exc][np.argmax(rc[exc])], dglob, (1 - Dglob[exc]).max()))
    # table at a few radii inside the excess region
    print("   %9s %8s %7s %10s %10s %9s %10s %9s %10s" % ("r/R500", "r kpc", "h/p", "rho_c", "dmu_H1", "sigma", "1-D_ag", "need", "cond frac"))
    for x in [0.01, 0.03, 0.1, 0.3, 0.5, 1.0, 1.5, 2.0]:
        j = np.argmin(abs(r - x * H.R500))
        if exc[j]:
            print("   %9.3f %8.2f %7.3f %10.3e %10.3e %9.1f %10.3e %9.3f %10.3e"
                  % (x, r[j], hp[j], rc[j], d1[j], np.sqrt(sig2[j]), 1 - D1[j], 1 - 1.05 / hp[j], cond_frac[j]))
    # 15 Re point
    j = np.argmin(abs(r - 15 * H.Re))
    print("   at 15 Re = %.1f kpc: h/p=%.3f (excess=%s), M/M_law=(b+h)/(b+p)=%.3f, 1-D_ag(H1)=%.3e"
          % (r[j], hp[j], exc[j], (b[j] + h[j]) / (b[j] + p[j]), 1 - D1[j]))
    # TF radius of a pure condensate with this kappa
    return dict(label=label, hpmax=hp[i], dneed=sig2[i] * np.log(hp[i] / 1.05), d1=d1[i], dglob=dglob,
                rcmax=rcmax, maxdil=(1 - D1[exc]).max())


res = []
for M in [1e10, 3e10, 1e11, 3e11, 1e12, 3e12, 1e13]:
    res.append(analyse(Halo(M), "halo M200=%.0e" % M))
for M5 in [2e12, 3e12, 4e12, 5e12]:
    res.append(analyse(halo_from_M500(M5), "elliptical X M500=%.0e" % M5))

print("\nThomas-Fermi radius of a pure condensate with kappa=%.2f kpc^2: pi*sqrt(kappa) = %.3f kpc" % (KAPPA, np.pi * np.sqrt(KAPPA)))
print("4 pi G kappa = %.4e kpc^3 (km/s)^2/Msun" % FOURPIGK)

print("\nSummary: label | max h/p | dmu needed | dmu_H1 local | ratio | universal single dmu (min over objects)")
dmin = min(x["dglob"] for x in res if x)
for x in res:
    if x:
        print("%-28s %6.3f %11.3e %11.3e %9.1f  dglob=%.3e" % (x["label"], x["hpmax"], x["dneed"], x["d1"], x["dneed"] / x["d1"], x["dglob"]))
print("universal toll bound (one constant for all objects, H1): %.3e (km/s)^2 -> sqrt = %.3f km/s" % (dmin, np.sqrt(dmin)))
