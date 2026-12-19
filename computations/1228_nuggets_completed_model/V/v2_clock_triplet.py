"""P2: origin of a = 1 in Pi(lam) = Pi0 lam/(1 + a lam), and Clogston-Sarma with the rotors' own DOS.
(A) Clock: energy (P/2) lam_kh * int (1 + b lam(x)) K^2 dV with int K dV conserved (= K0 V).
    Minimise on a two-zone box (domain fraction f, activity lam inside): extra energy per domain
    volume -> Pi0' * b lam/(1 + b lam) as f -> 0, i.e. a = b (ratio penalty / clock K^2 coefficient).
(B) Thresholds of E(lam) = Pi(lam) - sigma^2 rho lam: 1 : 1/(1+a) : 1/(1+a)^2.
(C) Clogston-Sarma at T = 0 for a gap equation with DOS N, Zeeman h:
    Omega(y,h) = y^2/2 + lam * int N [ (xi - E) + min(0, E - h) ] dxi.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

print("=== (A) clock relaxation, two zones ===")
for b in [0.5, 1.0, 2.0]:
    for lam in [0.3, 1.0]:
        for f in [1e-2, 1e-4]:
            # K_in = mu/(1+b lam), K_out = mu; constraint f K_in + (1-f) K_out = 1 (K0 = 1)
            mu = 1.0 / (f / (1 + b * lam) + (1 - f))
            E = f * (1 + b * lam) * (mu / (1 + b * lam)) ** 2 + (1 - f) * mu**2
            extra = (E - 1.0) / f
            print(f"b={b} lam={lam} f={f:.0e}: K_in/K0={mu/(1+b*lam):.5f}  extra/volume={extra:.6f}"
                  f"  b lam/(1+b lam)={b*lam/(1+b*lam):.6f}")
print(" => Pi(lam) = Pi0' b lam/(1+b lam): a = b exactly; K = K0/(1 + a lam) [D]; a = 1 is the posited"
      " 'penalty re-uses the clock K^2 coefficient' [P].")

print("\n=== (B) thresholds for general a (q = 0) ===")
for a in [0.5, 1.0, 2.0, 3.0]:
    birth = 1.0                       # E'(0) = Pi0 - s = 0
    coex = 1.0 / (1 + a)              # E(1) = E(0)
    ret = 1.0 / (1 + a) ** 2          # E'(1) = 0
    print(f"a={a}: birth : coex : return = 1 : {coex:.4f} : {ret:.4f};  coex^2 = birth*return: {coex**2:.4f} = {ret:.4f}")

print("\n=== (C) Clogston-Sarma with a DOS N on [0, L] ===")
def cs(Nf, L, lam):
    kern0 = lambda y: quad(lambda x: Nf(x) / np.hypot(x, y), 0, L, limit=400)[0]
    y0 = brentq(lambda y: lam * kern0(y) - 1, 1e-12, 50 * L)
    def Om(y, h):
        f = lambda x: Nf(x) * ((x - np.hypot(x, y)) + min(0.0, np.hypot(x, y) - h))
        pts = [p for p in [np.sqrt(max(h * h - y * y, 0))] if 0 < p < L]
        return 0.5 * y * y + lam * quad(f, 0, L, points=pts or None, limit=400)[0]
    # normal-state instability: d2Omega/dy2 at y=0 -> 1 - lam int_{h}^{L} N/xi = 0
    hn = brentq(lambda h: 1 - lam * quad(lambda x: Nf(x) / x, h, L, limit=400)[0], 1e-12, L * 0.999)
    # global treatment: scan h, minimise Omega over y >= 0 (paired branch may change for h > y0)
    ys = np.linspace(0, 2.0 * y0, 801)[1:]
    def branch(h):
        vals = np.array([Om(y, h) for y in ys])
        inner = np.where((vals[1:-1] < vals[:-2]) & (vals[1:-1] <= vals[2:]))[0]
        if len(inner) == 0:
            return np.inf, False
        return vals[inner + 1].min(), True
    hgrid = np.linspace(0.3 * y0, 1.3 * y0, 101)
    diff, loc = [], []
    for h in hgrid:
        v, l = branch(h)
        diff.append(v - Om(0.0, h)); loc.append(l)
    diff = np.array(diff); loc = np.array(loc)
    # coexistence: first h where paired branch no longer lower
    k = np.where(diff >= 0)[0]
    hc = hgrid[k[0]] if len(k) else np.nan
    k2 = np.where(~loc)[0]
    hs = hgrid[k2[0]] if len(k2) else np.nan
    return y0, hn / y0, hc / y0, hs / y0

# BCS-like constant DOS (one-sided, xi in [0, w]); weak coupling
w = 1.0
for lam_c in [0.25, 0.2]:
    y0, rn, rc, rs = cs(lambda x: 1.0, w, lam_c)
    print(f"constant DOS, N(0)g={lam_c}: y0={y0:.4e}  h_n/D0={rn:.4f} (1/2)  h_c/D0={rc:.4f} (0.7071)  h_s/D0={rs:.4f} (grid step 0.01 D0)")
for lam in [1.01, 1.1, 1.5]:
    y0, rn, rc, rs = cs(lambda x: 3.0 * x, 1.0 / 3.0, lam)
    print(f"Dirac DOS N=3xi, lam={lam}: y0={y0:.4e}  h_n/D0={rn:.4f} [2/(1+lam)={2/(1+lam):.4f}]"
          f"  h_c/D0={rc:.4f}  h_s/D0={rs:.4f}")
print(" => near the Dirac critical point the CS triplet collapses (h_n, h_c -> D0): the rotors' own gap"
      " equation does not produce 1 : 1/2 : 1/4; the GKR triplet lives in the selection sector.")
