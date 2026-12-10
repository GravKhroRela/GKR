"""
1111 / V -- T1 and T4 toy: isotropic 4-wave (Uehling-Uhlenbeck) kinetic equation
for a contact interaction (s-wave, Born: constant matrix element), discretized on
an energy grid eps_i = i (i = 1..M) so that eps_l = eps_i + eps_j - eps_k stays
on the grid.  Kernel K = min(sqrt eps) (standard isotropic reduction).

Checks:
 (a) exact conservation of N and E by the discrete collision operator,
 (b) dS/dt >= 0 at every step (S = sum g_i [(1+n)ln(1+n) - n ln n]),
 (c) relaxation toward Bose-Einstein (fit of ln(1+1/n) vs eps linear),
 (d) evaporation toy: quanta above a barrier eps_b escape with rate
     gamma_esc (relative to the collision rate).  Fast escape = escape "au ras
     du seuil" (collisionless tail); slow escape = tail thermalized first.
     Measures fraction evaporated f_ev and mean energy carried <eps_esc>/eps_b
     for a given initial excess energy per quantum e0.
Units: eps in grid units, time in units of 1/(collision rate at n ~ 1).
"""
import numpy as np
from scipy.integrate import solve_ivp

M = 48
eps = np.arange(1, M + 1, dtype=float)
g = np.sqrt(eps)  # 3D density of states ~ sqrt(eps)

# all quadruples i+j=k+l (1-based values), store 0-based indices
I, J, K = np.meshgrid(np.arange(M), np.arange(M), np.arange(M), indexing="ij")
L = I + J - K  # (I+1)+(J+1) = (K+1)+(L+1)  ->  L = I+J-K (0-based)
mask = (L >= 0) & (L < M)
I, J, K, L = I[mask], J[mask], K[mask], L[mask]
Ker = np.minimum.reduce([np.sqrt(eps[I]), np.sqrt(eps[J]), np.sqrt(eps[K]), np.sqrt(eps[L])])


def coll(n, quantum=True):
    ni, nj, nk, nl = n[I], n[J], n[K], n[L]
    if quantum:
        F = nk * nl * (1 + ni) * (1 + nj) - ni * nj * (1 + nk) * (1 + nl)
    else:  # classical-wave (Rayleigh-Jeans) limit
        F = nk * nl * (ni + nj) - ni * nj * (nk + nl)
    out = np.zeros(M)
    np.add.at(out, I, Ker * F)
    return out / g


def entropy(n, quantum=True):
    n = np.maximum(n, 1e-300)
    if quantum:
        return np.sum(g * ((1 + n) * np.log1p(n) - n * np.log(n)))
    return np.sum(g * np.log(n))


def NE(n):
    return np.sum(g * n), np.sum(g * eps * n)


def run_closed(n0, tmax, quantum=True, nout=60):
    ts = np.concatenate([[0], np.geomspace(1e-4 * tmax, tmax, nout)])
    sol = solve_ivp(lambda t, n: coll(n, quantum), (0, tmax), n0, t_eval=ts,
                    rtol=1e-9, atol=1e-12, method="RK45")
    return sol


def main():
    print("=== T1: closed box, contact kernel ===")
    rng = np.random.default_rng(1)
    # 'inherited' hot, highly occupied, non-thermal distribution (bump at eps ~ 15)
    n0 = 20.0 * np.exp(-((eps - 15) / 5.0) ** 2) * (1 + 0.3 * rng.random(M)) + 1e-3
    for quantum in (True, False):
        sol = run_closed(n0, 2.0 if quantum else 2.0, quantum)
        N, E = zip(*[NE(sol.y[:, k]) for k in range(sol.y.shape[1])])
        S = np.array([entropy(sol.y[:, k], quantum) for k in range(sol.y.shape[1])])
        dS = np.diff(S)
        print(f"{'UU' if quantum else 'RJ'}: N drift {abs(N[-1]-N[0])/N[0]:.1e}, "
              f"E drift {abs(E[-1]-E[0])/E[0]:.1e}, min dS = {dS.min():.2e} "
              f"(S0={S[0]:.3f} -> S={S[-1]:.3f}), steps with dS<-1e-9*|S|: "
              f"{np.sum(dS < -1e-9*abs(S[-1]))}")
        nf = sol.y[:, -1]
        if quantum:
            y = np.log1p(1.0 / nf)
        else:
            y = 1.0 / nf
        A = np.vstack([eps, np.ones(M)]).T
        coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
        rel = np.max(np.abs(A @ coef - y) / np.abs(y))
        lab = "ln(1+1/n)" if quantum else "1/n"
        print(f"    final {lab} = beta*eps - beta*mu : beta={coef[0]:.4f}, "
              f"beta*mu={-coef[1]:.4f}, max rel. dev from linear {rel:.1e}; "
              f"n_1/N = {g[0]*nf[0]/N[-1]:.3f}")

    # evaporation toy moved to t4_evap_toy.py (faster LSODA integration)


if __name__ == "__main__":
    main()
