"""1121 V -- validation of the thin-disc kernel and of the gas inversion (method A vs B)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_data import *
from v1121_core import freeman_B
out = []
def P(s=""): print(s, flush=True); out.append(s)
# 1) exponential disc vs Freeman
Rd, S0 = 3.0, 500.0
Rq = np.array([0.3, 1, 3, 6, 9, 15])
v2 = vc2_thin(lambda R: S0 * np.exp(-R / Rd), 10.0, Rq)   # L=10 kpc => grid to 30 kpc
u = Rq / (2 * Rd); v2F = 4 * np.pi * G * S0 * PC2 * Rd * u ** 2 * freeman_B(u)
P("[1] kernel vs Freeman (L=10, grid to 30 kpc): ratio V^2 " + " ".join(f"{a/b:.4f}" for a, b in zip(v2, v2F)))
# 2) inversion recovers a known profile with hole
Rd = np.linspace(0.5, 12, 18)
sig_true = lambda R: 8 * np.exp(-R / 5) * np.exp(-2 / np.maximum(R, 1e-3))
v2t = vc2_thin(sig_true, Rd.max(), Rd)
Vg = np.sign(v2t) * np.sqrt(np.abs(v2t))
for lam in (1e-3, 1e-2, 1e-1):
    sig, rms, _, _ = invert_gas(Rd, Vg, lam=lam)
    P(f"[2] synthetic gas with hole, lam={lam:g}: rms V^2 fit {rms:.3f}; Sigma rec/true at R=1,3,6,10: " +
      " ".join(f"{float(sig(np.array([r]))[0])/sig_true(r):.2f}" for r in (1, 3, 6, 10)))
# 3) SPARC: SBdisk -> V_disk check (SPARC V_disk uses a finite thickness) and gas A vs B
gals = load()
P(f"\n[3] SPARC Q<=2 Inc>=30: {len(gals)} galaxies, {sum(len(g['R']) for g in gals)} points")
rat, rA, rB, mratio, rmss = [], [], [], [], []
for g in gals:
    R = g["R"]
    f = lambda Rq, g=g: np.interp(Rq, g["R"], g["SBd"], right=0.0) * (Rq <= g["R"].max() * 1.0)
    # extend SBdisk beyond last point exponentially with the table Rd
    def f2(Rq, g=g):
        Rq = np.asarray(Rq); v = np.interp(Rq, g["R"], g["SBd"])
        tail = g["SBd"][-1] * np.exp(-(Rq - g["R"][-1]) / g["Rd"])
        return np.where(Rq > g["R"][-1], tail, v)
    v2 = vc2_thin(f2, R.max(), R)
    k = (R > g["Rd"]) & (R < 3 * g["Rd"]) & (g["Vd"] > 0)
    if k.sum(): rat.append(np.median(np.sqrt(np.maximum(v2[k], 0)) / g["Vd"][k]))
    kk = (R > 0.5 * g["Rd"]) & (R < 2 * g["Rd"])
    if kk.sum() and g["MHI"] > 0:
        rA.append(np.median(g["SgA"][kk])); rB.append(np.median(g["SgB"][kk]))
    # mass check: inverted gas within R_max vs 1.33 MHI
    rr = np.linspace(0, R.max(), 400)
    sigA, _, _, _ = invert_gas(R, g["Vg"])
    Mi = np.trapezoid(2 * np.pi * rr * np.maximum(sigA(rr), 0), rr) * 1e6
    if g["MHI"] > 0: mratio.append(Mi / (1.33e9 * g["MHI"]))
    rmss.append(g["gas_rms"])
rat = np.array(rat); rA = np.array(rA); rB = np.array(rB); mratio = np.array(mratio)
P(f"   V_disk(thin, from SBdisk)/V_disk(SPARC) at 1-3 Rd: median {np.median(rat):.3f}, 16-84% {np.percentile(rat,16):.3f}-{np.percentile(rat,84):.3f}")
P("     -> SBdisk is face-on (deprojected) and SPARC V_disk includes a thickness correction of a few %")
P(f"   gas A (inversion) fit rms in V_gas^2 / max: median {np.median(rmss):.3f}, 90% {np.percentile(rmss,90):.3f}")
P(f"   M_gas(A, <R_max) / 1.33 M_HI: median {np.median(mratio):.2f}, 16-84% {np.percentile(mratio,16):.2f}-{np.percentile(mratio,84):.2f}")
P(f"   Sigma_gas at 0.5-2 Rd: A/B median {np.median(rA/np.maximum(rB,1e-3)):.2f}, 16-84% {np.percentile(rA/np.maximum(rB,1e-3),16):.2f}-{np.percentile(rA/np.maximum(rB,1e-3),84):.2f}; median A {np.median(rA):.1f}, B {np.median(rB):.1f} Msun/pc^2")
open("/home/claude/gkr/dossier_1121/V/out_gascheck.txt", "w").write("\n".join(out) + "\n")
