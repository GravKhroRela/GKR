"""V_1211 Q3: maximum likelihood + galaxy bootstrap on the LL grids from q3_sparc_grid.py.
usage: python3 q3_sparc_fit.py ll_A_0.5_0.7.npz [nboot]"""
import sys
import numpy as np
from gkr_law import A0_KPC, KMS2_PER_KPC_SI

fn = sys.argv[1]
nboot = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
z = np.load(fn)
LL, eps, a0g, sig = z["LL"], z["eps"], z["a0"], z["sig"]
ngal = LL.shape[0]
ia_fix = int(np.argmin(np.abs(a0g - A0_KPC)))
assert abs(a0g[ia_fix] / A0_KPC - 1) < 1e-9
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)


def refine(prof, grid):
    i = int(np.argmax(prof))
    edge = i == 0 or i == len(grid) - 1
    if edge:
        return grid[i], prof[i], True
    y0, y1, y2 = prof[i - 1], prof[i], prof[i + 1]
    h = grid[1] - grid[0]
    den = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / den if den < 0 else 0.0
    return grid[i] + d * h, y1 - 0.25 * (y0 - y2) * d, False


def analyse(tot):
    """tot[eps, a0, sig] -> dict of fits."""
    res = {}
    p_fix = tot[:, ia_fix, :].max(axis=1)
    p_free = tot.max(axis=(1, 2))
    e_fix, l_fix, ed1 = refine(p_fix, eps)
    e_free, l_free, ed2 = refine(p_free, eps)
    ie, ia, isg = np.unravel_index(np.argmax(tot), tot.shape)
    res.update(e_fix=e_fix, e_free=e_free, edge=ed1 or ed2, a0_free=a0g[ia], sig_free=sig[isg],
               sig_fix=sig[np.unravel_index(np.argmax(tot[:, ia_fix, :]), tot[:, ia_fix, :].shape)[1]],
               p_fix=p_fix, p_free=p_free, l_fix=l_fix, l_free=l_free)
    return res


tot = LL.sum(axis=0)
R = analyse(tot)
a0si = lambda a: a * KMS2_PER_KPC_SI / 1e-10
P(f"file {fn}: {ngal} galaxies; grid eps [{eps[0]},{eps[-1]}] step {eps[1]-eps[0]:.3g}; "
  f"a0 [{a0si(a0g[0]):.3f},{a0si(a0g[-1]):.3f}]e-10; sigma [{sig[0]},{sig[-1]}]")
P(f"FULL SAMPLE  a0 fixed (1.132e-10): eps_hat = {R['e_fix']:+.4f}, sigma_int = {R['sig_fix']:.4f}, lnL = {R['l_fix']:.2f}")
P(f"FULL SAMPLE  a0 free : eps_hat = {R['e_free']:+.4f}, a0 = {a0si(R['a0_free']):.3f}e-10, sigma_int = {R['sig_free']:.4f}, lnL = {R['l_free']:.2f}")
for lab, prof, lmax in [("fixed", R["p_fix"], R["l_fix"]), ("free", R["p_free"], R["l_free"])]:
    ok = eps[2 * (lmax - prof) <= 3.84]
    l0 = prof[np.argmin(np.abs(eps))]
    P(f"  naive profile 95% (points independent), a0 {lab}: [{ok.min():+.3f}, {ok.max():+.3f}]   2*dlnL(eps=0) = {2*(lmax-l0):.2f}")
# eps-a0 degeneracy ridge
P("  ridge (a0 free): eps -> best a0 [1e-10], 2*dlnL")
for e in [-0.15, -0.1, -0.05, 0.0, 0.05, 0.1, 0.15, 0.2, 0.3]:
    i = int(np.argmin(np.abs(eps - e)))
    sub = tot[i]
    ia, isg = np.unravel_index(np.argmax(sub), sub.shape)
    P(f"     eps={eps[i]:+.3f}: a0={a0si(a0g[ia]):.3f}  2dlnL={2*(R['l_free']-sub.max()):7.2f}"
      f"   (a0 fixed: 2dlnL={2*(R['l_fix']-tot[i, ia_fix].max()):7.2f})")

rng = np.random.default_rng(1211)
LLf = LL.reshape(ngal, -1)
bs = []
nchunk = 100
for c in range(0, nboot, nchunk):
    W = np.stack([np.bincount(rng.integers(0, ngal, ngal), minlength=ngal) for _ in range(min(nchunk, nboot - c))])
    T = (W @ LLf).reshape(-1, *LL.shape[1:])
    for t in T:
        r = analyse(t)
        bs.append((r["e_fix"], r["e_free"], np.log10(r["a0_free"] / A0_KPC), r["sig_fix"], r["sig_free"], r["edge"]))
bs = np.array(bs)
P(f"BOOTSTRAP over galaxies: {len(bs)} draws; draws with eps at grid edge: {int(bs[:,5].sum())}")
for j, lab in [(0, "a0 fixed"), (1, "a0 free ")]:
    e = bs[:, j]
    q = np.percentile(e, [2.5, 5, 16, 50, 84, 95, 97.5])
    P(f"  {lab}: mean {e.mean():+.4f} sd {e.std():.4f}; 68% [{q[2]:+.4f},{q[4]:+.4f}]; "
      f"95% two-sided [{q[0]:+.4f},{q[6]:+.4f}]; one-sided 95%: eps > {q[1]:+.4f}, eps < {q[5]:+.4f}; "
      f"frac(eps_hat<0) = {np.mean(e<0):.3f}")
P(f"  a0 free: log10(a0/1.132e-10) mean {bs[:,2].mean():+.4f} sd {bs[:,2].std():.4f};  corr(eps, log a0) = {np.corrcoef(bs[:,1], bs[:,2])[0,1]:+.3f}")
P(f"  sigma_int: fixed-a0 {bs[:,3].mean():.4f} +- {bs[:,3].std():.4f};  free {bs[:,4].mean():.4f} +- {bs[:,4].std():.4f}")
np.save(fn.replace(".npz", "_boot.npy"), bs)
open(fn.replace(".npz", "_fit_output.txt").replace("ll_", "q3_"), "w").write("\n".join(out) + "\n")
