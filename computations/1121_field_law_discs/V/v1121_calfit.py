"""1121 V -- Q2: fit of a calibrated formula Delta_cal = c(rho)*delta_sheet + t(rho), rho = R/Rd,
on the pure-disc h=0.1 solver runs; tested on the others (thickness, bulges, gas)."""
import numpy as np
from scipy.optimize import least_squares
C = np.load("/home/claude/gkr/dossier_1121/V/calib.npz")
out = []
def P(s=""): print(s, flush=True); out.append(s)
train = [k for k in C.files if "h=0.1" in k and "B/D" not in k]
def model(p, r, ds):
    c0, c1, t0 = p
    c = np.clip(c0 + c1 * r, 0.3, 1.0)
    tail = t0 * (1 - np.exp(-(r / 3.5) ** 3))
    return c * ds + tail
def stack(keys, rmax=6.0):
    R, DS, D = [], [], []
    for k in keys:
        r, x, y, ds, d = C[k]
        m = (r >= 0.1) & (r <= rmax)
        R.append(r[m]); DS.append(ds[m]); D.append(d[m])
    return np.concatenate(R), np.concatenate(DS), np.concatenate(D)
R, DS, D = stack(train)
fit = least_squares(lambda p: model(p, R, DS) - D, [0.8, -0.08, 0.006])
p = fit.x
P(f"fit on pure discs h=0.1Rd ({len(train)} models, 0.1-6 Rd): c(rho) = {p[0]:.3f} {p[1]:+.3f} rho (clipped 0.3-1), tail t0 = {p[2]:+.4f} (1-exp(-(rho/3.5)^3))")
P(f"   rms residual {np.std(model(p,R,DS)-D):.4f} dex ; constant-c alternative:")
fc = least_squares(lambda q: q[0] * DS - D, [0.7]); P(f"   best constant c = {fc.x[0]:.3f}, rms {np.std(fc.x[0]*DS-D):.4f}")
P("\nper-model check (0.2-2 Rd mean, and rms over 0.1-6 Rd):  exact | calibrated | 0.7*sheet")
for k in C.files:
    r, x, y, ds, d = C[k]
    m = (r >= 0.2) & (r <= 2); mm = (r >= 0.1) & (r <= 6)
    cal = model(p, r, ds)
    P(f"  {k:45s} {d[m].mean():+.4f} | {cal[m].mean():+.4f} | {0.7*ds[m].mean():+.4f}   rms(cal-exact) {np.std((cal-d)[mm]):.4f}  max|.| {np.abs(cal-d)[mm].max():.4f}")
np.save("/home/claude/gkr/dossier_1121/V/calib_params.npy", p)
open("/home/claude/gkr/dossier_1121/V/out_calfit.txt", "w").write("\n".join(out) + "\n")
