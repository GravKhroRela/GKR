"""V_1211 Q4: KiDS-1000 isolated-lens RAR (Brouwer et al. 2021, Fig 4-5-C1) vs the deformed law.

Data: g_bar (col 1, m/s^2), ESD_t (col 2), error (col 4), bias (col 5); full covariance.
g_obs(data) = 4 G ESD_t/bias (Brouwer's conversion).
Model (preferred, 'forward'): baryons = point mass M (as in Brouwer's g_bar = G M / R^2), charge
halo q(r) from eps q + a0 V'(q/a0) = G M / r^2.  The exact Delta Sigma(R) of this spherical system
is computed and converted with the SAME 4 G Delta Sigma -> the 4GDS approximation is forward-modelled.
For a point mass the model is universal in y = g_bar/a0 (r in units of r_M = sqrt(GM/a0)).
Model (naive): g_obs = g_bar + q(g_bar)  (takes 4 G Delta Sigma as the true g).
"""
import numpy as np
from gkr_law import solve_x_log, dx_dy, A0_SI, G_KPC, A0_KPC

DIR = "/home/claude/depot_gkr/data/astro/content/06_lensing_brouwer_mistele/brouwer/"
G_SI = 6.67430e-11; MSUN = 1.98841e30; PC = 3.0856775814913673e16
G_PC = G_SI * MSUN / PC ** 3            # pc^3 / (Msun s^2)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

d = np.loadtxt(DIR + "Fig-4-5-C1_RAR-KiDS-isolated_Nobins.txt", comments="#")
gbar = d[:, 0]; esd = d[:, 1] / d[:, 4]; err = d[:, 3] / d[:, 4]
conv = 4 * G_PC * PC                     # (Msun/pc^2) -> m/s^2
gobs = conv * esd; egobs = conv * err
c = np.loadtxt(DIR + "Fig-4-5-C1_RAR-KiDS-isolated_covmatrix.txt", comments="#")
Rv = np.unique(c[:, 2])
n = len(gbar)
assert len(Rv) == n and np.allclose(np.sort(gbar), Rv, rtol=1e-3)
C = np.zeros((n, n))
idx = {r: i for i, r in enumerate(np.sort(gbar))}
order = np.argsort(gbar)
for row in c:
    i = int(np.argmin(np.abs(np.sort(gbar) - row[2]) / row[2]))
    j = int(np.argmin(np.abs(np.sort(gbar) - row[3]) / row[3]))
    C[i, j] = row[4] / row[6]
assert np.all(order == np.arange(n))
C *= conv ** 2
P(f"G = {G_PC:.5e} pc^3/(Msun s^2); {n} points; g_bar range [{gbar.min():.3e}, {gbar.max():.3e}] m/s^2")
P("  diag(C)^0.5 / error column - 1: max", np.max(np.abs(np.sqrt(np.diag(C)) / egobs - 1)))
cor = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
P("  max off-diagonal correlation:", np.round(np.max(np.abs(cor - np.eye(n))), 3),
  " neighbour correlations:", np.round(np.diag(cor, 1), 2))

# radius of each bin for typical baryonic masses
for M in [3e10, 5e10, 1e11]:
    rM = np.sqrt(G_KPC * M / A0_KPC)
    R = rM / np.sqrt(gbar / A0_SI)
    P(f"  M_bar={M:.0e}: r_M={rM:.2f} kpc; R(bin) [kpc] =", np.round(R, 0).astype(int))


# ---------------------------------------------------------------- forward model
T = np.linspace(0.0, 30.0, 6001)
WT = np.full_like(T, T[1] - T[0]); WT[0] *= 0.5; WT[-1] *= 0.5
LOGY_NODES = np.linspace(-60.0, 3.0, 12601)


def gamma_lens(y_data, eps):
    """4 G DeltaSigma / a0 at projected R with G M/(a0 R^2) = y_data, point mass + charge halo."""
    xt = solve_x_log(10 ** LOGY_NODES, eps)
    lx = np.log(xt)
    def x_of_r(r):
        return np.exp(np.interp(-2 * np.log10(r), LOGY_NODES, lx))
    Rr = 1.0 / np.sqrt(y_data)
    res = np.empty_like(Rr)
    for k, R in enumerate(Rr):
        xR = x_of_r(np.array([R]))[0]
        MqR = xR * R ** 2
        r = R * np.cosh(T)
        x = x_of_r(r)
        dMdr = 2 * r * x - 2 * dx_dy(x, eps) / r
        f = dMdr / (4 * np.pi * r ** 2)
        integ = np.sum(WT * f * np.cosh(T) * np.exp(-2 * T))
        dsq = MqR / (np.pi * R ** 2) - 2 * R * integ
        res[k] = 4 / (np.pi * R ** 2) + 4 * dsq
    return res


def gamma_naive(y_data, eps):
    return y_data + solve_x_log(y_data, eps)

# self-test: pure SIS halo + point mass -> 4GDS = (4/pi) y + sqrt(y) in deep regime (eps = 0)
yt = np.array([1e-6, 1e-4, 1e-2])
P("  self-test eps=0: forward/(4y/pi + x(y)) =", gamma_lens(yt, 0.0) / (4 * yt / np.pi + solve_x_log(yt, 0.0)))

eps_grid = np.round(np.arange(-0.12, 0.08001, 0.001), 4)
la0 = 0.01 * np.arange(-20, 21)            # log10(a0/1.132e-10)
lu = np.round(np.arange(-0.4, 0.4001, 0.02), 3)   # log10 baryon-mass scale (nuisance)
LOGYT = np.linspace(-7.5, -0.5, 351)       # table in y for a0 / mass rescaling


def build(model):
    tab = np.empty((len(eps_grid), len(LOGYT)))
    for i, e in enumerate(eps_grid):
        tab[i] = np.log10(model(10 ** LOGYT, e))
    return tab

tabF = build(gamma_lens)
tabN = build(gamma_naive)


def chi2_cube(tab, sel):
    Ci = np.linalg.inv(C[np.ix_(sel, sel)])
    g = gobs[sel]; yb = gbar[sel] / A0_SI
    X = np.empty((len(eps_grid), len(la0), len(lu)))
    for ia, l in enumerate(la0):
        a0 = A0_SI * 10 ** l
        for iu, u in enumerate(lu):
            ly = np.log10(yb * 10 ** u / 10 ** l)
            for ie in range(len(eps_grid)):
                m = a0 * 10 ** np.interp(ly, LOGYT, tab[ie])
                r = g - m
                X[ie, ia, iu] = r @ Ci @ r
    return X


def interval(prof, grid, d=3.84):
    ok = grid[prof - prof.min() <= d]
    i = np.argmin(prof)
    edge = "" if 0 < i < len(grid) - 1 else " (EDGE)"
    lo = ok.min(); hi = ok.max()
    flag = ""
    if lo == grid[0] or hi == grid[-1]:
        flag = " (interval reaches grid edge)"
    return grid[i], lo, hi, edge + flag

cuts = {"all 15 bins (conditional, to R~1-3 Mpc)": gbar > 0,
        "g_bar >= 1e-13 (7 bins, R <~ 300 kpc for M_bar <~ 1e11)": gbar >= 1e-13,
        "g_bar >= 7e-14 (8 bins, R <~ 300 kpc for M_bar ~ 5e10)": gbar >= 7e-14}
iu0 = int(np.argmin(np.abs(lu))); ia0 = int(np.argmin(np.abs(la0)))
for tabname, tab in [("FORWARD (exact DS of model, 4GDS applied)", tabF), ("NAIVE (g_obs = 4GDS taken as g)", tabN)]:
    P(f"\n=== {tabname} ===")
    for cname, sel in cuts.items():
        X = chi2_cube(tab, sel)
        nd = sel.sum()
        P(f"-- {cname}: {nd} points")
        # a0 fixed, no mass nuisance
        p = X[:, ia0, iu0]
        e, lo, hi, fl = interval(p, eps_grid)
        e1 = interval(p, eps_grid, 2.71)
        P(f"   a0 fixed, M fixed : eps_hat={e:+.4f} chi2min={p.min():.2f}/{nd-1} dof; 95% [{lo:+.4f},{hi:+.4f}]{fl}; "
          f"one-sided 95%: [{e1[1]:+.4f},{e1[2]:+.4f}]; chi2(eps=0)-min = {p[np.argmin(np.abs(eps_grid))]-p.min():.2f}")
        # a0 free
        p = X[:, :, iu0].min(axis=1)
        e, lo, hi, fl = interval(p, eps_grid)
        ia = np.argmin(X[np.argmin(p), :, iu0])
        P(f"   a0 free, M fixed  : eps_hat={e:+.4f} (a0={1.132*10**la0[ia]:.3f}e-10) chi2min={p.min():.2f}; 95% [{lo:+.4f},{hi:+.4f}]{fl}; "
          f"chi2(eps=0)-min = {p[np.argmin(np.abs(eps_grid))]-p.min():.2f}")
        # mass-scale nuisance with Gaussian prior, a0 fixed
        for su in [0.1, 0.2]:
            Xp = X[:, ia0, :] + (lu[None, :] / su) ** 2
            p = Xp.min(axis=1)
            e, lo, hi, fl = interval(p, eps_grid)
            iu = np.argmin(Xp[np.argmin(p)])
            P(f"   a0 fixed, M scale prior {su} dex: eps_hat={e:+.4f} (u={lu[iu]:+.2f}) 95% [{lo:+.4f},{hi:+.4f}]{fl}; "
              f"chi2(eps=0)-min = {p[np.argmin(np.abs(eps_grid))]-p.min():.2f}")
        p = X[:, ia0, :].min(axis=1)
        e, lo, hi, fl = interval(p, eps_grid)
        iu = np.argmin(X[np.argmin(p), ia0, :])
        P(f"   a0 fixed, M scale FREE (|u|<=0.4): eps_hat={e:+.4f} (u={lu[iu]:+.2f}) chi2min={p.min():.2f} 95% [{lo:+.4f},{hi:+.4f}]{fl}; "
          f"chi2(eps=0)-min = {p[np.argmin(np.abs(eps_grid))]-p.min():.2f}")
        Xp = X.min(axis=1) + (lu[None, :] / 0.2) ** 2
        p = Xp.min(axis=1)
        e, lo, hi, fl = interval(p, eps_grid)
        P(f"   a0 free + M scale prior 0.2 dex: eps_hat={e:+.4f} 95% [{lo:+.4f},{hi:+.4f}]{fl}")

# residual table for the main forward fit
P("\nPer-bin data vs forward model (eps=0, a0 fixed) and eps=+-0.01:")
ie0 = int(np.argmin(np.abs(eps_grid)))
for k in range(n):
    yb = gbar[k] / A0_SI
    m0 = A0_SI * 10 ** np.interp(np.log10(yb), LOGYT, tabF[ie0])
    mp = A0_SI * 10 ** np.interp(np.log10(yb), LOGYT, tabF[ie0 + 10])
    mm = A0_SI * 10 ** np.interp(np.log10(yb), LOGYT, tabF[ie0 - 10])
    mn = A0_SI * 10 ** np.interp(np.log10(yb), LOGYT, tabN[ie0])
    P(f"  g_bar={gbar[k]:.3e}: g_obs={gobs[k]:.3e} +- {egobs[k]:.2e} | fwd(0)={m0:.3e} naive(0)={mn:.3e} "
      f"fwd(+0.01)={mp:.3e} fwd(-0.01)={mm:.3e} | (data-fwd0)/err={(gobs[k]-m0)/egobs[k]:+.2f}")
open("q4_lensing_output.txt", "w").write("\n".join(out) + "\n")

# control: same data vs the empirical SPARC RAR (McGaugh et al. 2016, a0 = 1.2e-10), naive conversion
P("\nControl: data / McGaugh-2016 RAR (naive, a0=1.2e-10) and data / v26 (eps=0, naive):")
gm = gbar / (1 - np.exp(-np.sqrt(gbar / 1.2e-10)))
gv = A0_SI * gamma_naive(gbar / A0_SI, 0.0)
for k in range(n):
    P(f"  g_bar={gbar[k]:.3e}: data/McGaugh = {gobs[k]/gm[k]:.3f}   data/v26 = {gobs[k]/gv[k]:.3f}   (err {egobs[k]/gobs[k]:.3f})")
sel = gbar >= 1e-13
Ci = np.linalg.inv(C[np.ix_(sel, sel)])
for lab, m in [("McGaugh", gm), ("v26 eps=0", gv)]:
    r = (gobs - m)[sel]
    P(f"  chi2 (7 inner bins, full cov) {lab}: {r @ Ci @ r:.1f}")
open("q4_lensing_output.txt", "w").write("\n".join(out) + "\n")

# joint indication: lensing inner bins (forward, M fixed) + SPARC (galaxy-bootstrap Gaussian in (eps, log a0))
P("\nJoint (indicative): lensing chi2 (forward, M fixed) + SPARC bootstrap Gaussian in (eps, log10 a0/1.132e-10), a0 free")
for cname in ["g_bar >= 1e-13 (7 bins, R <~ 300 kpc for M_bar <~ 1e11)", "all 15 bins (conditional, to R~1-3 Mpc)"]:
    X = chi2_cube(tabF, cuts[cname])[:, :, iu0]
    for bfile in ["ll_A_0.5_0.7_boot.npy", "ll_B_boot.npy"]:
        b = np.load(bfile)
        mu = b[:, [1, 2]].mean(axis=0); S = np.cov(b[:, [1, 2]].T); Si = np.linalg.inv(S)
        E, L = np.meshgrid(eps_grid, la0, indexing="ij")
        dE = E - mu[0]; dL = L - mu[1]
        chs = Si[0, 0] * dE ** 2 + 2 * Si[0, 1] * dE * dL + Si[1, 1] * dL ** 2
        tot = X + chs
        ie, ia = np.unravel_index(np.argmin(tot), tot.shape)
        prof = tot.min(axis=1)
        e, lo, hi, fl = interval(prof, eps_grid)
        P(f"  [{cname[:12]}] + {bfile}: eps={eps_grid[ie]:+.3f}, a0={1.132*10**la0[ia]:.3f}e-10, chi2_lens={X[ie,ia]:.1f}, "
          f"chi2_sparc={chs[ie,ia]:.2f}; 95% eps [{lo:+.3f},{hi:+.3f}]{fl}; dchi2(eps=0)={prof[np.argmin(np.abs(eps_grid))]-prof.min():.1f}")
open("q4_lensing_output.txt", "w").write("\n".join(out) + "\n")

# fine scan near eps = 0, all 15 bins (conditional on the v26 law out to ~3 Mpc)
P("\nFine scan, all 15 bins, forward model (conditional beyond 300 kpc):")
eps_fine = np.round(np.arange(-0.010, 0.00501, 0.00025), 5)
tabFine = np.array([np.log10(gamma_lens(10 ** LOGYT, e)) for e in eps_fine])
sel = gbar > 0
Ci = np.linalg.inv(C)
Xf = np.empty((len(eps_fine), len(la0)))
for ia, l in enumerate(la0):
    a0 = A0_SI * 10 ** l
    ly = np.log10(gbar / a0)
    for ie in range(len(eps_fine)):
        r = gobs - a0 * 10 ** np.interp(ly, LOGYT, tabFine[ie])
        Xf[ie, ia] = r @ Ci @ r
for lab, p in [("a0 fixed", Xf[:, ia0]), ("a0 free", Xf.min(axis=1))]:
    infl = p.min() / (n - (1 if lab == "a0 fixed" else 2))
    e, lo, hi, fl = interval(p, eps_fine)
    e2, lo2, hi2, fl2 = interval(p / infl, eps_fine)
    P(f"  {lab}: eps_hat={e:+.5f} chi2min={p.min():.1f}; 95% [{lo:+.5f},{hi:+.5f}]{fl}; "
      f"with errors inflated by sqrt(chi2/dof)={np.sqrt(infl):.2f}: [{lo2:+.5f},{hi2:+.5f}]{fl2}")
open("q4_lensing_output.txt", "w").write("\n".join(out) + "\n")
