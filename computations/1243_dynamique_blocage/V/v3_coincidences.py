"""Q3 - look-elsewhere count: how many simple combinations v/rate (times a simple number)
fall within a factor 2 (and 10 %) of ell = 349 kpc, and of sigma*/(10 H0)?
Also checks the near-equality rho_birth/rho_crit ~ 2 pi^2/3 found in v1."""
import numpy as np, itertools
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1243/V")
from lib1243 import *

out = []
p = out.append

ell = ell_wall()
rho_bar = 0.262 * rho_crit()
rho_birth = f_birth() * rho_crit()
rho_rex = 1.73e4 * MSUN / KPC**3          # MW charge density at r_ex = 180 kpc (dossier 1234)
q_rex = 0.046                              # charge field / a0 at 180 kpc (v27)
w0_rex = np.sqrt(4 * np.pi * G * rho_rex * Vpp_reduced(q_rex))

vel = {
    "c": C, "sigma*": SIGS, "V_inf": V_inf(), "c*sqrt(alpha)": C * np.sqrt(ALPHA),
    "a0/H0": A0 / H0, "a0/H_L": A0 / H_LAM,
}
rate = {
    "H0": H0, "H_L": H_LAM, "a0/c": A0 / C, "sqrt(Lambda) c": np.sqrt(3) * H_LAM,
    "sqrt(4piG rho_crit)": np.sqrt(4 * np.pi * G * rho_crit()),
    "sqrt(4piG rho_bar)": np.sqrt(4 * np.pi * G * rho_bar),
    "sqrt(4piG rho_birth)": np.sqrt(4 * np.pi * G * rho_birth),
    "omega0(MW, r_ex)": w0_rex,
    "c/sqrt(kappa)": C / np.sqrt(KAPPA), "c/ell_Psi": C / ELL_PSI,
    "a0/sigma*": A0 / SIGS, "a0/V_inf": A0 / V_inf(),
}
pref = {"1": 1, "2": 2, "1/2": .5, "pi": np.pi, "1/pi": 1 / np.pi, "2pi": 2 * np.pi,
        "1/(2pi)": 1 / (2 * np.pi), "sqrt2": np.sqrt(2), "1/sqrt2": 1 / np.sqrt(2)}

p(f"target ell = {ell/KPC:.1f} kpc ; omega0 at MW r_ex = {w0_rex:.3g} s^-1 = {w0_rex/H0:.1f} H0 (V''={Vpp_reduced(q_rex):.3f})")
p(f"{len(vel)} velocities x {len(rate)} rates x {len(pref)} prefactors = {len(vel)*len(rate)*len(pref)} combinations\n")

allL = []
hits2, hits11, base2 = [], [], set()
for (vn, v), (rn, r), (fn, f) in itertools.product(vel.items(), rate.items(), pref.items()):
    L = f * v / r
    allL.append(L)
    x = abs(np.log(L / ell))
    if x < np.log(2):
        hits2.append((x, f"{fn} * {vn} / {rn}", L))
        base2.add((vn, rn))
    if x < np.log(1.1):
        hits11.append((x, f"{fn} * {vn} / {rn}", L))
allL = np.array(allL)
lo, hi = np.log10(allL.min()), np.log10(allL.max())
p(f"lengths span 10^{lo:.1f} .. 10^{hi:.1f} m ({hi-lo:.1f} decades)")
p(f"within a factor 2 of ell : {len(hits2)} combinations ({len(base2)} distinct velocity/rate pairs)")
p(f"within 10 %             : {len(hits11)}")
frac = np.mean(np.abs(np.log(allL / ell)) < np.log(2))
p(f"fraction within factor 2 = {frac:.3f} ; naive log-uniform expectation 2*log10(2)/span = {2*np.log10(2)/(hi-lo):.3f}")
p("\nwithin 10 % (sorted):")
for x, s, L in sorted(hits11):
    p(f"   {s:45s} = {L/KPC:7.1f} kpc  ({np.exp(x)-1:+.1%})")
p("\nwithin a factor 2, distinct velocity/rate pairs:")
for vn, rn in sorted(base2):
    best = min((abs(np.log(pref[fn] * vel[vn] / rate[rn] / ell)), fn) for fn in pref)
    p(f"   {vn:14s} / {rn:22s} best prefactor {best[1]:8s} ({np.exp(best[0]):.2f}x)")

# random control: shuffle the target over the same log-range and count hits
rng = np.random.default_rng(1)
targets = 10**rng.uniform(np.log10(ell) - 3, np.log10(ell) + 3, 2000)
cnt = [np.sum(np.abs(np.log(allL / t)) < np.log(1.1)) for t in targets]
p(f"\ncontrol: random targets within +-3 decades of ell: mean number of 10 % hits = {np.mean(cnt):.1f}, "
  f"P(>=1 hit) = {np.mean(np.array(cnt) >= 1):.2f}")

p("\n== the near-identity rho_birth/rho_crit = 2 pi^2/3 (found in v1) ==")
fn_ = f_birth()
p(f"f_birth = 3 lkh c^2/(2 sigma*^2) = {fn_:.5f} ; 2 pi^2/3 = {2*np.pi**2/3:.5f} ; ratio {fn_/(2*np.pi**2/3):.5f}")
p(f"equivalently sigma* = (3/2pi) c sqrt(lambda_kh) = {3/(2*np.pi)*C*np.sqrt(LKH)/KMS:.2f} km/s vs 248 [A]")
p(f"   and omega_J(rho_birth) = pi H, sigma*/(ell H) = pi sqrt(N) = {np.pi*np.sqrt(N_sort()):.2f}")
p("   sigma* is fitted in 235-260 km/s and alpha is a round value at the bottom of [3,5]e-6;")
p("   over that box f_birth ranges as follows:")
for a in (3e-6, 4e-6, 5e-6):
    for s in (235e3, 248e3, 260e3):
        p(f"      alpha={a:.0e} sigma*={s/1e3:.0f}: f_birth = {f_birth(sig=s, lkh=a/(1-2*a)):.2f}")
# how many 'simple' numbers sit within 5 % of a value drawn in this box?
simple = sorted(set([a * b for a in (1, 2, 3, 4, 1/2, 1/3, 2/3, 3/2, 4/3) for b in (1, np.pi, np.pi**2, np.sqrt(2), np.sqrt(3), np.e)]))
box = [f_birth(sig=s, lkh=a/(1-2*a)) for a in np.linspace(3e-6, 5e-6, 41) for s in np.linspace(235e3, 260e3, 41)]
hitfrac = np.mean([min(abs(np.log(b / s)) for s in simple) < np.log(1.01) for b in box])
p(f"   fraction of the (alpha, sigma*) box where f_birth is within 1 % of one of {len(simple)} simple numbers: {hitfrac:.2f}")

open("/home/claude/gkr/dossier_1243/V/v3_coincidences_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
