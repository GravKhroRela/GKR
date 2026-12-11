"""Dossier 1125 (E): X-COP clusters and X-ray groups against the v26 phase selection.

Units: kpc, km/s, Msun. For each object and radius: observed mass vs GKR law,
stability of the non-polarisable state with the data charge, stability of the
polarisable state with the phantom (law) charge.
"""
import csv, itertools
import numpy as np
from scipy.optimize import brentq

G = 4.30091e-6; A0 = 3493.0; SIG = 248.0; H = 0.7
RHO_CRIT = 277.5 * H**2; RHO_C_MEAN = 0.26 * RHO_CRIT
PEN = {k: v * RHO_C_MEAN * SIG**2 for k, v in (("birth", 25.1), ("coex", 12.6), ("ret", 6.3))}
DATA = "/home/claude/depot_gkr/data"
out = []
def say(s=""):
    print(s); out.append(s)

def U1(p):
    if p >= A0:
        return np.inf
    s = np.sqrt(1 - p / A0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)

def Vp(p):
    return 2 * p * ((1 - p / A0)**-0.5 - 1)

def q_law(gb):
    if gb <= 0:
        return 0.0
    return brentq(lambda p: Vp(p) - gb, 0.0, A0 * (1 - 1e-15))

class NFW:
    def __init__(self, rs, rhos):
        self.rs, self.rhos = rs, rhos
    @classmethod
    def from_delta(cls, M, R, c):
        rs = R / c; m = np.log(1 + c) - c / (1 + c)
        return cls(rs, M / (4 * np.pi * rs**3 * m))
    def M(self, r):
        x = r / self.rs
        return 4 * np.pi * self.rhos * self.rs**3 * (np.log(1 + x) - x / (1 + x))
    def rho(self, r):
        x = r / self.rs
        return self.rhos / (x * (1 + x)**2)
    def R_delta(self, d):
        return brentq(lambda r: self.M(r) / (4 / 3 * np.pi * r**3) - d * RHO_CRIT, 1e-2, 1e5)

def hern_M(Ms, Re, r):
    a = Re / 1.815
    return Ms * r**2 / (r + a)**2

def analyse(tot, Mb_fun, radii, label):
    """Return list of (r, ratio M_obs/M_law, frozen_stable, pol_stable, Delta_data, Delta_phi)."""
    res = []
    for r in radii:
        h = 1e-3 * r
        Mobs = tot.M(r)
        Mb = Mb_fun(r)
        gb = G * Mb / r**2
        q = q_law(gb)
        Mlaw = Mb + q * r**2 / G
        # phantom density
        qp = q_law(G * Mb_fun(r + h) / (r + h)**2) * (r + h)**2
        qm = q_law(G * Mb_fun(r - h) / (r - h)**2) * (r - h)**2
        rho_phi = (qp - qm) / (2 * h) / (4 * np.pi * G * r**2)
        # data charge
        Mc = Mobs - Mb
        qd = G * Mc / r**2
        rhob_p = (Mb_fun(r + h) - Mb_fun(r - h)) / (2 * h) / (4 * np.pi * r**2)
        rho_d = tot.rho(r) - rhob_p
        k = 4 * np.pi * G
        frozen_stable = (qd >= A0) or ((U1(qd) + qd**2 / 2) / k - rho_d * SIG**2 + PEN["birth"] >= 0)
        pol_stable = (q < A0) and ((U1(q) - q**2 / 2) / k - rho_phi * SIG**2 + PEN["ret"] <= 0)
        Dd = np.inf if qd >= A0 else U1(qd) / k - rho_d * SIG**2 + PEN["coex"]
        Dp = U1(q) / k - rho_phi * SIG**2 + PEN["coex"]
        res.append((r, Mobs / Mlaw, frozen_stable, pol_stable, Dd, Dp, qd / A0))
    return res

def classify(ratio, fs, ps):
    obs = "above" if ratio > 1.3 else ("below" if ratio < 1 / 1.3 else "law")
    if obs == "above":
        bad = not fs
    elif obs == "law":
        bad = not ps and fs
    else:
        bad = ps and not fs
    return obs, bad

VARIANTS = list(itertools.product((0.0, 0.4), (0.6, 1.0), (0.67, 1.5)))

# ---------------- X-COP ----------------
say("=== X-COP: C1 state classification ===")
rows = [r for r in csv.DictReader(l for l in open(f"{DATA}/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv") if not l.startswith("#"))]
c1_ok = {}
for x in rows:
    R200 = float(x["R200_Mpc"]) * 1e3; R500 = float(x["R500_Mpc"]) * 1e3
    M200 = float(x["MHSE200"]) * 1e14; c = float(x["c200"])
    tot = NFW.from_delta(M200, R200, c)
    fg = float(x["fgas500"])
    radii = [0.1 * R500, 0.2 * R500, 0.5 * R500, R500, R200]
    allok = True; worst = None
    for beta, ups, fre in VARIANTS:
        Mbcg = 1e12 * ups / 0.8; Re = 30 * fre
        Mb_fun = lambda r, beta=beta, Mbcg=Mbcg, Re=Re: fg * (r / R500)**beta * tot.M(r) + 0.008 * tot.M(r) + hern_M(Mbcg, Re, r)
        res = analyse(tot, Mb_fun, radii, x["name"])
        for (r, ratio, fs, ps, Dd, Dp, qa) in res:
            obs, bad = classify(ratio, fs, ps)
            ok = (obs == "above") and fs
            allok &= ok
            if worst is None or ratio < worst[1]:
                worst = (r / R500, ratio, fs, ps, qa)
    c1_ok[x["name"]] = allok
    say(f"{x['name']:8s} all radii/variants above-law & frozen-stable: {allok}; min M_obs/M_law={worst[1]:.2f} at r={worst[0]:.2f} R500 (q_d/a0={worst[4]:.2f})")
say(f"C1: {sum(c1_ok.values())}/12")

say("")
say("=== X-COP: C2 level (frozen, cosmic baryon fraction) ===")
fbc = 0.156
for lab, Mk, fk, fs_, Yb in (("R500", "MHSE500", "fgas500", 0.012, 0.94), ("R200", "MHSE200", "fgas200", 0.010, 0.96)):
    rat = []; lm = []
    for x in rows:
        M = float(x[Mk]); Mb = (float(x[fk]) + fs_) * M
        rat.append(Mb / (fbc * Yb) / M); lm.append(np.log10(M * 1e14))
    rat = np.array(rat); lm = np.array(lm)
    slope = np.polyfit(lm, rat, 1)[0]
    say(f"{lab}: <M_dyn/M_HSE> = {rat.mean():.3f} +- {rat.std(ddof=1):.3f} (sem {rat.std(ddof=1)/np.sqrt(len(rat)):.3f}); slope {slope:+.2f}/dex")
    # law everywhere (soft) at R500 for reference to GKR polarised option
    if lab == "R500":
        soft = []
        for x in rows:
            M = float(x[Mk]) * 1e14; R = float(x["R500_Mpc"]) * 1e3
            Mb = (float(x[fk]) + fs_) * M
            gb = G * Mb / R**2; q = q_law(gb)
            soft.append((Mb + q * R**2 / G) / M)
        say(f"  polarised (law) everywhere at R500: <M_law/M_HSE> = {np.mean(soft):.3f} +- {np.std(soft, ddof=1):.3f}")

# ---------------- Groups ----------------
say("")
say("=== Groups (Gastaldello 2007): C3 / C4 ===")
grows = [r for r in csv.DictReader(l for l in open(f"{DATA}/web/gastaldello07_table4.csv") if not l.startswith("#"))]
summary = []
for x in grows:
    D = float(x["Delta"]); c = float(x["c_D"]); rD = float(x["r_D_kpc"]); MD = float(x["M_D_1e13"]) * 1e13
    fD = float(x["fgas_D"]); LK = float(x["LK_1e11"]) * 1e11
    tot = NFW.from_delta(MD, rD, c)
    R500 = tot.R_delta(500); M500 = tot.M(R500)
    radii = [f * R500 for f in (0.05, 0.1, 0.2, 0.5, 1.0)]
    per_r = {f: [] for f in (0.05, 0.1, 0.2, 0.5, 1.0)}
    for beta, ups, fre in VARIANTS:
        Ms = ups * LK; Re = 4.0 * (Ms / 1e11)**0.8 * fre
        Mb_fun = lambda r, beta=beta, Ms=Ms, Re=Re: fD * (r / rD)**beta * tot.M(r) + hern_M(Ms, Re, r)
        res = analyse(tot, Mb_fun, radii, x["name"])
        for f, (r, ratio, fs, ps, Dd, Dp, qa) in zip(per_r, res):
            obs, bad = classify(ratio, fs, ps)
            per_r[f].append((obs, bad, ratio, fs, ps, Dd < 0, Dp < 0))
    robust = [f for f in per_r if all(v[1] for v in per_r[f])]
    some = [f for f in per_r if any(v[1] for v in per_r[f])]
    above_frozen = all(all(v[0] == "above" and v[3] for v in per_r[f]) for f in per_r if f >= 0.1)
    rr = {f: (min(v[2] for v in per_r[f]), max(v[2] for v in per_r[f])) for f in per_r}
    pol_pref = {f: sum(v[6] for v in per_r[f]) for f in per_r}
    summary.append((M500, x["name"], robust, some, above_frozen))
    say(f"{x['name']:11s} M500={M500:.2e} R500={R500:.0f}: ratio ranges " +
        " ".join(f"{f}:{a:.2f}-{b:.2f}" for f, (a, b) in rr.items()) +
        f" | pol-preferred(phantom) n/8 " + " ".join(f"{f}:{pol_pref[f]}" for f in per_r) +
        f" | robust contradictions at {robust}; some-variant at {some}; above&frozen(>=0.1R500) all: {above_frozen}")
say("")
summary.sort()
say("sorted by M500: name, robust contradiction radii, above&frozen for r>=0.1R500")
for M500, n, rob, some, af in summary:
    say(f"  {M500:.2e} {n:11s} robust={rob} any={some} above&frozen={af}")
say(f"C3: groups with robust contradiction: {sum(1 for s in summary if s[2])}/16")

open("/home/claude/gkr/dossier_1125/E/out_e1125.txt", "w").write("\n".join(out) + "\n")
