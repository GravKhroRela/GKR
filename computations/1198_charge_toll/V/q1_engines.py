"""Q1: admissible phase engines and the largest toll compatible with a closed background and an open excess region."""
import numpy as np
from core import *

rng = np.random.default_rng(1198)
print("U = a0^2/4piG = %.4e Msun (km/s)^2/kpc^3" % U)
print("rho_bar_c = %.2f Msun/kpc^3 ; Pi_birth, Pi_coex, Pi_ret = %.3e %.3e %.3e (Msun (km/s)^2/kpc^3)" % (RHO_BAR_C, PI_BIRTH, PI_COEX, PI_RET))

# 1. gain of opening vanishes where h >= p, positive where h < p
b = 10**rng.uniform(-4, 1.5, 20000); h = rng.uniform(0, 0.999, 20000)
p = pstar(b); Gq = gain_open(b, h, p)
# numerical integral check of G = int_h^p (b - v'(x)) dx
idx = np.where(h < p)[0][:300]
err = 0
for i in idx:
    xs = np.linspace(h[i], p[i], 4001)
    I = np.trapezoid(b[i] - vp(xs), xs)
    err = max(err, abs(I - Gq[i]) / max(abs(I), 1e-30))
print("G_ouv: min over h<p = %.3e (>0 expected), max over h>=p = %.3e (0 expected), rel. err vs integral = %.2e"
      % (Gq[h < p].min(), np.abs(Gq[h >= p]).max(), err))
# background: b = h = 0 -> p = 0 -> G = 0
print("G_ouv at background (b=h=0):", float(gain_open(np.array([0.0]), np.array([0.0]))[0]))

# 2. equilibrium criterion, constant per-volume terms: Delta = -G U + rho_c dmu + Pnet, Pnet = Pi - eps_v
#    background closed: rho_bar dmu + Pnet > 0 ; excess open (G=0): rho_c dmu + Pnet < 0
#    random search for a counterexample with dmu > 0
N = 2_000_000
dmu = 10**rng.uniform(-3, 6, N)                     # (km/s)^2, > 0
Pnet = rng.uniform(-1, 1, N) * 10**rng.uniform(3, 14, N)
rho = RHO_BAR_C * 10**rng.uniform(0.0001, 8, N)      # excess region denser than background
ok = (RHO_BAR_C * dmu + Pnet > 0) & (rho * dmu + Pnet < 0)
print("equilibrium: random search, %d trials with dmu>0, rho_c>rho_bar: %d solutions (0 expected)" % (N, ok.sum()))

# 3. hysteresis (most favourable): background must not nucleate (birth) or not be invaded (coexistence);
#    the excess region, once open, survives until the return threshold.
def dmu_max(rho_c, Pi_bg):
    return (Pi_bg - PI_RET) / (rho_c - RHO_BAR_C)

print("\nMost favourable toll bounds dmu_max(rho_c) [(km/s)^2] and sqrt [km/s]:")
print("%12s %14s %10s %14s %10s" % ("rho_c", "H1 birth/ret", "sqrt", "H2 coex/ret", "sqrt"))
for rc in [1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
    a, c = dmu_max(rc, PI_BIRTH), dmu_max(rc, PI_COEX)
    print("%12.1e %14.4e %10.3f %14.4e %10.3f" % (rc, a, np.sqrt(a), c, np.sqrt(c)))
# brute-force check of H1: maximise dmu over eps_v with constraints
for rc in [1e4, 1e6]:
    best = 0
    for ev in np.linspace(-5e10, 5e10, 200001):
        # background not born: rho_bar dmu - ev + Pi_birth > 0 -> dmu > (ev - Pi_birth)/rho_bar
        # region persists: rc dmu - ev + Pi_ret < 0 -> dmu < (ev - Pi_ret)/rc
        lo = (ev - PI_BIRTH) / RHO_BAR_C; hi = (ev - PI_RET) / rc
        if hi > max(lo, 0):
            best = max(best, hi)
    print("brute force H1 rho_c=%.0e: dmu_max = %.4e (formula %.4e)" % (rc, best, dmu_max(rc, PI_BIRTH)))

# 4. can an open excess region be BORN with a constant eps_v while the background is not born?
#    needs rho_c dmu - ev + Pi_birth < 0 and rho_bar dmu - ev + Pi_birth > 0 -> (rho_c - rho_bar) dmu < 0: impossible for dmu>0
ok2 = (RHO_BAR_C * dmu - Pnet * 0 + PI_BIRTH - 0 > 0)
print("\nbirth of an excess region (G=0) with dmu>0 while background unborn: impossible by subtraction [(rho_c-rho_bar)dmu<0].")

# 5. background over cosmic time with dmu > 0: rho_bar(z) = rho_bar (1+z)^3 ; Delta_bg = rho_bar(z) dmu + Pnet increases with z
for z in [0, 1, 3]:
    print("z=%d: rho_bar_c(z) = %.1f ; with dmu>0 the background closure margin grows as (1+z)^3" % (z, RHO_BAR_C * (1 + z)**3))
# same for the v26 latent heat (dmu = -sigma*^2): background opens (birth) when rho_bar(z) > 25.1 rho_bar
zb = 25.1**(1 / 3) - 1; zc = 12.6**(1 / 3) - 1
print("v26 latent heat transposed to the uniform background: birth density reached at z = %.2f, coexistence at z = %.2f" % (zb, zc))
