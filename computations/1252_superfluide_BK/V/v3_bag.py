"""1252 / V - Q2: does a local thermodynamic boundary hold without mechanical balance?

(a) v27 already has a local boundary: the coexistence surface of the inherited charge (NFW, M200 = 1.2e12),
    sig*^2 rho_c = Pi0/2 + U1(q)/4piG, q = G M_c(<r)/r^2  (birth/return surfaces too).
(b) 'Bag' theorem, numerically: slave lambda to its local optimum, e_eff(rho; q) = min_lam E(lam), Euler pressure
    p = rho de/drho - e at fixed q; compare to -(Pi(1) + U1/4piG); add the cold-charge support V/4piG
    -> net -(Pi0/2 + q^2/8piG). Same with Pi0 -> 0 (BK-faithful: no vacuum cost in the coherent phase).
(c) magnitudes at 300-540 kpc: q = G N/R^2 with N fixed (1.21e12) and with the law charge extended to R;
    inherited-halo kinetic pressure rho sigma^2 (Jeans); law charge at tau = 1.
Run: python3 -I -B v3_bag.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1252/V')
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from lib1252 import Halo, Galaxy, PI0, SIGS, G, FOURPIG, A0, V, U1, FB

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

MW = Halo(1.2e12, 6e10, 3.0, 'MW'); law = Galaxy(6e10, 3.0, 180.0)
N = 1.21e12

P('=== (a) local selection surfaces of the inherited charge (MW, M200 = 1.2e12, charge = (1-fb) NFW) ===')
def qc(r): return G * (1 - FB) * MW.n.M(r) / r**2
for lab, rhs in (('birth', lambda q: PI0 + (U1(q) + q**2 / 2) / FOURPIG), ('coexistence', lambda q: PI0 / 2 + U1(q) / FOURPIG),
                 ('return', lambda q: PI0 / 4 + V(q) / FOURPIG)):
    f = lambda r: SIGS**2 * MW.rho_c(r) - rhs(qc(r))
    R = brentq(f, 50, 3000)
    P('  %-12s surface at r = %.0f kpc (q = %.4f a0, rho_c = %.0f Msun/kpc^3)' % (lab, R, qc(R) / A0, MW.rho_c(R)))
P('  (v27: coexistence 480-550 kpc without, 440-490 kpc with the field cost)')

P('\n=== (b) slaved lambda: Euler pressure of the effective local energy (units Pi0) ===')
def E(lam, rho, q, pi0=PI0):
    return lam * ((U1(q) + q**2 / 2) / FOURPIG - rho * SIGS**2) + pi0 * lam / (1 + lam) - lam**2 * q**2 / (8 * np.pi * G)
def e_eff(rho, q, pi0=PI0):
    r = minimize_scalar(lambda l: E(l, rho, q, pi0), bounds=(0, 1), method='bounded', options={'xatol': 1e-12})
    return min([(E(0, rho, q, pi0), 0.0), (E(1, rho, q, pi0), 1.0), (r.fun, r.x)])
for R in (410.0, 460.0):
    q = G * N / R**2
    rc = (PI0 / 2 + U1(q) / FOURPIG) / SIGS**2
    P('  R = %.0f kpc, q = G N/R^2 = %.4f a0, rho_coex = %.0f Msun/kpc^3' % (R, q / A0, rc))
    for pi0, tag in ((PI0, 'v27 (Pi0)'), (0.0, 'BK-faithful (Pi0 -> 0)')):
        for frac in (2.0, 5.0):
            rho = frac * rc if pi0 > 0 else frac * U1(q) / FOURPIG / SIGS**2
            h = 1e-4 * rho
            e0, l0 = e_eff(rho, q, pi0)
            p = rho * (e_eff(rho + h, q, pi0)[0] - e_eff(rho - h, q, pi0)[0]) / (2 * h) - e0
            P('    %-22s rho = %.0f x threshold: lambda* = %.3f ; p_Euler = %+.4f Pi0 [-(Pi(1)+U1/4piG) = %+.4f] ;'
              ' + cold support V/4piG -> net %+.4f Pi0 [-(Pi(1) + q^2/8piG) = %+.4f]'
              % (tag, frac, l0, p / PI0, -(pi0 / 2 + U1(q) / FOURPIG) / PI0, (p + V(q) / FOURPIG) / PI0,
                 -(pi0 / 2 + q**2 / (8 * np.pi * G)) / PI0))

P('\n=== (c) inward bag pressure vs. what could push, at the target radii (units Pi0) ===')
P('  %6s | %11s %12s | %12s %12s | %10s %10s' % ('R', 'q2/8piG(N)', 'q2/8piG(law)', 'rho_i s_i^2', 'law tau=1', 'need v27', 'need BK'))
for R in (300.0, 410.0, 435.0, 460.0, 540.0):
    qN = G * N / R**2; qL = G * law.Mlaw(R) / R**2
    pi_ = MW.rho_c(R) * MW.sigma(R)**2; pl_ = law.rho_law(R) * (law.Vf**2 / 2)
    a = qN**2 / (8 * np.pi * G) / PI0
    P('  %6.0f | %11.3f %12.3f | %12.3f %12.3f | %10.3f %10.3f' % (R, a, qL**2 / (8 * np.pi * G) / PI0, pi_ / PI0, pl_ / PI0, 0.5 + a, a))
P('  need v27 = Pi0/2 + q_b^2/8piG (N fixed) ; need BK = q_b^2/8piG only (no vacuum cost) ;'
  ' rho_i s_i^2 = inherited-halo kinetic pressure (Jeans) ; law tau=1: law charge with sigma = V_f/sqrt2')
open('/home/claude/gkr/dossier_1252/V/v3_bag_out.txt', 'w').write('\n'.join(out) + '\n')
