"""1121 V -- Q2 calibration: exact solver (1120 V, imported unchanged) vs sheet formula on a grid of discs.
Records midplane (r/Rd, x=g_bR/a0, y=2piG Sigma_disc/g_bR, delta_sheet, Delta_exact)."""
import sys, time
sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_core import *
from v1120_solver import Grid, density, solve, midplane
Rd = 3.0
g = Grid(Rd, 1.0)
def comps(S0, h, gas=0.0, BD=0.0, Rg=2.0, hole=0.5):
    c = [dict(kind="exp", S0=S0, Rd=Rd, hz=h * Rd)]
    if gas > 0: c.append(dict(kind="exp", S0=gas, Rd=Rg * Rd, hz=0.1 * Rd, Rhole=hole * Rd))
    if BD > 0: c.append(dict(kind="hern", M=BD * 2 * np.pi * S0 * PC2 * Rd ** 2, a=0.15 * Rd))
    return c
def sigma_disc(r, S0, gas=0.0, Rg=2.0, hole=0.5):
    S = S0 * np.exp(-r / Rd)
    if gas > 0: S = S + gas * np.exp(-r / (Rg * Rd)) * np.exp(-hole * Rd / np.maximum(r, 1e-3))
    return S
SM = SIG_M
MODELS = []
for s in (0.08, 0.25, 1.0, 3.0, 8.0):
    MODELS.append((f"exp S0/SM={s} h=0.1", dict(S0=s * SM, h=0.1)))
for s in (1.0, 8.0):
    for h in (0.05, 0.2):
        MODELS.append((f"exp S0/SM={s} h={h}", dict(S0=s * SM, h=h)))
for s, BD in ((8.0, 0.1), (8.0, 0.3), (1.0, 0.3)):
    MODELS.append((f"exp S0/SM={s} h=0.1 B/D={BD}", dict(S0=s * SM, h=0.1, BD=BD)))
MODELS.append(("dwarf S0/SM=0.08 + gas 0.06 SM (2Rd, hole)", dict(S0=0.08 * SM, h=0.15, gas=0.06 * SM)))
MODELS.append(("LSB S0/SM=0.25 + gas 0.05 SM", dict(S0=0.25 * SM, h=0.1, gas=0.05 * SM)))
out = []
def P(s=""): print(s, flush=True); out.append(s)
rec = {}
for lab, p in MODELS:
    t = time.time()
    c = comps(p["S0"], p["h"], p.get("gas", 0), p.get("BD", 0))
    rho = density(g, c); sol = solve(g, rho, it_max=200, tol=1e-7)
    gb, qR, qa, _ = midplane(g, sol)
    D = np.log10((gb + qR) / (gb + qa))
    Sig = sigma_disc(g.rc, p["S0"], p.get("gas", 0))
    ds = delta_sheet(gb, Sig)
    x = gb / A0; y = 2 * np.pi * G * Sig * PC2 / gb
    r = g.rc / Rd
    rec[lab] = np.array([r, x, y, ds, D])
    P(f"\n== {lab}  it={len(sol['hist'])} res={sol['hist'][-1][1]:.1e} dq={sol['hist'][-1][2]:.1e} ({time.time()-t:.0f}s)")
    P("   r/Rd     x       y     sheet    exact   ratio")
    for rv in (0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6):
        i = np.argmin(abs(r - rv))
        P(f"   {r[i]:5.2f} {x[i]:7.3f} {y[i]:7.2f}  {ds[i]:+.4f}  {D[i]:+.4f}  {D[i]/ds[i]:5.2f}")
    k = (r >= 0.2) & (r <= 2)
    P(f"   mean 0.2-2Rd: sheet {ds[k].mean():+.4f} exact {D[k].mean():+.4f} ratio {D[k].mean()/ds[k].mean():.3f}")
np.savez("/home/claude/gkr/dossier_1121/V/calib.npz", **{k: v for k, v in rec.items()})
open("/home/claude/gkr/dossier_1121/V/out_calib.txt", "w").write("\n".join(out) + "\n")
