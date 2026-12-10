"""
1111 / V -- T4 toy: evaporative cooling of a highly occupied Bose gas (UU kinetic
equation, contact kernel, same discretization as t1_kinetic.py) over a barrier eps_b.
Quanta with eps > eps_b leave at rate gamma (in units of the collision rate at n~1).
  gamma >> 1 : escape at threshold (tail collisionless)
  gamma << 1 : tail thermalizes before leaving (collisional trapping)
The energy grid is cut at M = 4 eps_b (so 'hot escape' is capped at ~4 eps_b here).
Output: fraction of quanta evaporated f_ev, mean energy carried <eps_esc>/eps_b,
fraction of the initial excess energy removed, condensed (lowest bin) fraction.
"""
import numpy as np
from scipy.integrate import solve_ivp

M = 36
eb = 9.0
eps = np.arange(1, M + 1, dtype=float)
g = np.sqrt(eps)
I, J, K = np.meshgrid(np.arange(M), np.arange(M), np.arange(M), indexing="ij")
L = I + J - K
mask = (L >= 0) & (L < M)
I, J, K, L = I[mask], J[mask], K[mask], L[mask]
Ker = np.minimum.reduce([np.sqrt(eps[I]), np.sqrt(eps[J]), np.sqrt(eps[K]), np.sqrt(eps[L])])
above = eps > eb


def coll(n):
    ni, nj, nk, nl = n[I], n[J], n[K], n[L]
    F = nk * nl * (1 + ni) * (1 + nj) - ni * nj * (1 + nk) * (1 + nl)
    out = np.zeros(M)
    np.add.at(out, I, Ker * F)
    return out / g


def run(e_frac, gam, nocc=30.0, tmax=50.0):
    w = e_frac * eb
    n0 = nocc * np.exp(-eps / w) * (eps <= eb)
    N0 = np.sum(g * n0); E0 = np.sum(g * eps * n0)

    def rhs(t, y):
        n = y[:M]
        loss = np.where(above, gam * n, 0.0)
        return np.concatenate([coll(n) - loss, [np.sum(g * loss), np.sum(g * eps * loss)]])
    y0 = np.concatenate([n0, [0, 0]])
    sol = solve_ivp(rhs, (0, tmax), y0, method="LSODA", rtol=1e-6, atol=1e-9)
    n = sol.y[:M, -1]; Nout, Eout = sol.y[M:, -1]
    N1 = np.sum(g * n); E1 = np.sum(g * eps * n)
    ex0 = E0 - N0 * 1.0          # excess above the lowest level (eps = 1)
    ex1 = E1 - N1 * 1.0
    return dict(e0=(E0 / N0 - 1) / eb, f_ev=Nout / N0, eesc=Eout / max(Nout, 1e-30) / eb,
                removed=1 - ex1 / ex0, cond=g[0] * n[0] / N1, t=sol.t[-1])


if __name__ == "__main__":
    print(f"grid M={M}, eps_b={eb}")
    for e_frac in (0.25, 0.6):
        for gam in (30.0, 1.0, 0.03):
            d = run(e_frac, gam)
            print(f"e0/eps_b={d['e0']:.3f}  gamma={gam:5g}: f_ev={d['f_ev']:.3f}  "
                  f"<eps_esc>/eps_b={d['eesc']:.2f}  excess removed={d['removed']:.2f}  "
                  f"f_ev/(e0/eps_b)={d['f_ev']/d['e0']:.2f}  lowest-bin frac={d['cond']:.2f}")
