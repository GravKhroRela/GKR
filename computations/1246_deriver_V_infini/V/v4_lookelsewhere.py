"""Q4 - Look-elsewhere count for V_inf = 16.5 km/s (and for the number N = sigma*^2/(2 pi^2 V_inf^2)).
How many simple combinations of the speeds and rates of the action WITHOUT K_u fall within 10 % (5 %, 1 %) of
16.5 km/s?  Control: same count for random targets, log-uniform within +-2 decades of 16.5 km/s."""
import sys, itertools
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1246/V")
from lib1246 import *

out = []
p = out.append
rng = np.random.default_rng(1246)
wJ = omega_J()
SQK = np.sqrt(KAPPA)

speeds = {"c": C, "sigma*": SIGS, "c sqrt(lkh)": C * np.sqrt(LKH),
          "a0/H0": A0 / H0, "a0/H_L": A0 / H_LAM, "a0/omega_J": A0 / wJ,
          "sqrt(kappa) H0": SQK * H0, "sqrt(kappa) omega_J": SQK * wJ}
accels = {"a0": A0, "c H0": C * H0, "sigma* H0": SIGS * H0, "sigma* omega_J": SIGS * wJ}
lengths = {"sqrt(kappa)": SQK, "ell_Psi": ELL_PSI, "c/H0": C / H0, "sigma*/H0": SIGS / H0,
           "sigma*/omega_J": SIGS / wJ, "c^2/a0": C**2 / A0, "sigma*^2/a0": SIGS**2 / A0}
pref = {"1": 1, "2": 2, "1/2": .5, "3": 3, "1/3": 1 / 3, "pi": np.pi, "1/pi": 1 / np.pi, "2pi": 2 * np.pi,
        "1/(2pi)": 1 / (2 * np.pi), "sqrt2": np.sqrt(2), "1/sqrt2": 1 / np.sqrt(2), "4pi": 4 * np.pi, "1/(4pi)": 1 / (4 * np.pi)}

base = {}
for n, v in speeds.items():
    base[n] = v
for (n1, v1), (n2, v2) in itertools.combinations(speeds.items(), 2):
    base[f"sqrt({n1} * {n2})"] = np.sqrt(v1 * v2)
for (na, a), (nl, L) in itertools.product(accels.items(), lengths.items()):
    base[f"sqrt({na} * {nl})"] = np.sqrt(a * L)
# drop duplicates (same value to 1e-9) and superluminal bases
uniq = {}
for n, v in base.items():
    key = round(np.log(v), 9)
    if v <= C and key not in uniq:
        uniq[key] = (n, v)
base = {n: v for n, v in uniq.values()}
combos = [(f"{fn} * {n}", f * v) for (n, v), (fn, f) in itertools.product(base.items(), pref.items()) if f * v <= C]
vals = np.array([v for _, v in combos])
p(f"{len(base)} base speeds (single, geometric means, sqrt(accel x length)), x {len(pref)} prefactors, subluminal: {len(combos)} combinations")
p(f"they span 10^{np.log10(vals.min()):.1f} .. 10^{np.log10(vals.max()):.1f} m/s")

def hits(target, tol):
    return np.sum(np.abs(np.log(vals / target)) < np.log(1 + tol))

for tol in [0.10, 0.05, 0.01]:
    p(f"within {tol:.0%} of 16.5 km/s: {hits(V_TARGET, tol)}")
p("\nwithin 5 % of 16.5 km/s (sorted):")
lst = sorted(((abs(np.log(v / V_TARGET)), n, v) for n, v in combos if abs(np.log(v / V_TARGET)) < np.log(1.05)))
for x, n, v in lst:
    p(f"   {n:55s} = {kms(v):7.3f} km/s ({v/V_TARGET-1:+.2%})")

p("\ncontrol: 4000 random targets log-uniform in [16.5/100, 16.5 x 100] km/s")
T = V_TARGET * 10**rng.uniform(-2, 2, 4000)
for tol in [0.10, 0.05, 0.01]:
    h = np.array([hits(t, tol) for t in T])
    p(f"   within {tol:.0%}: mean {h.mean():.2f} hits ; at least one in {np.mean(h > 0):.0%} of targets ; "
      f"16.5 km/s has {hits(V_TARGET, tol)} (percentile {np.mean(h < hits(V_TARGET, tol)):.0%})")

p("\nwindow test: combinations inside the data window [5.8, 10.8] km/s")
inw = [(n, v) for n, v in combos if V_LMC_MIN <= v <= V_AQR_MAX]
p(f"   {len(inw)} combinations ; random windows of the same log-width: ")
w = np.log(V_AQR_MAX / V_LMC_MIN)
cnt = []
for lo in np.log(V_TARGET) + rng.uniform(-np.log(100), np.log(100) - w, 4000):
    cnt.append(np.sum((np.log(vals) >= lo) & (np.log(vals) <= lo + w)))
cnt = np.array(cnt)
p(f"   mean {cnt.mean():.1f}, at least one in {np.mean(cnt > 0):.0%}")
for n, v in sorted(inw, key=lambda t: t[1])[:12]:
    p(f"     {n:55s} = {kms(v):6.2f} km/s")

# ---------------------------------------------------------------- the number N
p("\n== the number N = sigma*^2/(2 pi^2 V_inf^2) ==")
Nv = SIGS**2 / (2 * np.pi**2 * V_TARGET**2)
p(f"N(16.5 km/s) = {Nv:.3f}")
nums = {}
for a, b, c3, d in itertools.product(range(-3, 4), range(-2, 3), range(-2, 3), [0, 1]):
    val = 2.0**a * 3.0**b * np.pi**c3 * (np.sqrt(2) if d else 1)
    nums[f"2^{a} 3^{b} pi^{c3}" + (" sqrt2" if d else "")] = val
nvals = np.array(list(nums.values()))
for tol in [0.05, 0.02]:
    close = [(k, v) for k, v in nums.items() if abs(np.log(v / Nv)) < np.log(1 + tol)]
    TT = Nv * 10**rng.uniform(-1, 1, 4000)
    hh = np.array([np.sum(np.abs(np.log(nvals / t)) < np.log(1 + tol)) for t in TT])
    p(f"   numbers 2^a 3^b pi^c (sqrt2)^d within {tol:.0%} of N: {len(close)} ; random targets: mean {hh.mean():.2f}, >=1 in {np.mean(hh>0):.0%}")
    for k, v in close:
        p(f"      {k:22s} = {v:.3f}")
p("   -> any N found 'natural' to a few % is expected by chance; N is K_u in units of sigma*^4/G.")
p("\n   the closest one, N ~ 36/pi = (B/a0)^2/pi, i.e. V_inf ~ sigma*/sqrt(72 pi) (72 = N_Lambda of the v27):")
for sg in [235e3, 248e3, 260e3]:
    p(f"      sigma* = {sg/1e3:.0f} km/s : sigma*/sqrt(72 pi) = {kms(sg/np.sqrt(72*np.pi)):.2f} km/s")
p(f"      N(K_u = 3.94e29) = {N_sort(KU_V27):.4f} vs 36/pi = {36/np.pi:.4f} ({N_sort(KU_V27)/(36/np.pi)-1:+.2%})")
p("      but N is only bounded by the data: N in [~27 (Aquarius, optional) ; 95 (57-164)] for k in [0.42 ; 0.12 (0.07-0.20)],")
p("      i.e. N = 11.4 is itself NOT demanded (1237, 1240). Two numbers within 2 % were expected (mean 1.39). Coincidence [I].")

open("/home/claude/gkr/dossier_1246/V/v4_lookelsewhere_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
