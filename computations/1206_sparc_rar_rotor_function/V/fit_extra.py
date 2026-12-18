"""Extra checks (not in the protocol, declared as such):

1) Control for eta: M2 and S2 = M and S with g_N -> g_N/eta (exactly how eta enters H2,
   since H2(a_rot, eta) = H1 evaluated at g_N/eta).  If M2/S2 gain as much as H2,
   eta is a global baryonic normalisation nuisance, not a property of the hybrid.
2) Cluster-robust (by galaxy) sandwich errors in mode B: per-galaxy scores of the
   profiled -lnL (envelope theorem) by finite differences; C = H^-1 (sum s s^T) H^-1.
   Validated in mode A against the galaxy bootstrap of fit_A.py.
The mode-B machinery is reused by executing the set-up part of fit_B.py (before its
main section) in this namespace; nothing of it is modified except that the model
function is wrapped to accept M2/S2.
"""
import numpy as np
from scipy.optimize import minimize

import rar_core

src = open("fit_B.py").read().split("pA = np.load")[0]
ns = {"__name__": "fitB_setup"}
exec(src, ns)

_base = rar_core.model_log_gobs


def model2(name, lgbar, a, eta=1.0):
    if name in ("M2", "S2"):
        return _base(name[0], lgbar - np.log10(eta), a)
    return _base(name, lgbar, a, eta)


def unpack2(name, p):
    a = 10.0 ** p[0]
    sig = 10.0 ** p[1]
    eta = 10.0 ** p[2] if name in ("H2", "M2", "S2") else 1.0
    return a, eta, sig


ns["model_log_gobs"] = model2
ns["unpack"] = unpack2
profile, gal_negll, hessB = ns["profile"], ns["gal_negll"], ns["hessian_err"]
NG = ns["NG"]


def per_gal_profile(name, p):
    _, dd, db = profile(name, p, return_y=True)
    return gal_negll(name, p, dd, db)


def sandwich(fun_pergal, p, H, h=5e-3):
    k = len(p)
    S = np.zeros((NG if fun_pergal is not None else 0, k))
    for i in range(k):
        e = np.zeros(k)
        e[i] = h
        S[:, i] = (fun_pergal(p + e) - fun_pergal(p - e)) / (2 * h)
    Hi = np.linalg.inv(H)
    return Hi @ (S.T @ S) @ Hi


def hess(f, p, h=5e-3):
    n = len(p)
    H = np.zeros((n, n))
    f0 = f(p)
    E = np.eye(n) * h
    for i in range(n):
        H[i, i] = (f(p + E[i]) - 2 * f0 + f(p - E[i])) / h ** 2
        for j in range(i + 1, n):
            H[i, j] = H[j, i] = (f(p + E[i] + E[j]) - f(p + E[i] - E[j])
                                 - f(p - E[i] + E[j]) + f(p - E[i] - E[j])) / (4 * h * h)
    return H


def report(tag, name, p, C):
    a, eta, sig = unpack2(name, p)
    e = np.sqrt(np.diag(C)) * np.log(10)
    s = f"   {tag} {name}: a = ({a*1e10:.4f} +- {a*1e10*e[0]:.4f})e-10, sigma_int = {sig:.4f} +- {sig*e[1]:.4f}"
    if len(p) == 3:
        s += f", eta = {eta:.4f} +- {eta*e[2]:.4f}"
    print(s)


# ---------------------------------------------------------------- mode A ------
D = rar_core.select(verbose=False)[0]
gb = rar_core.gbar(D, 0.5, 0.7)
lgb, lgo, so, gal = np.log10(gb), D["lgobs"], D["sig_obs"], D["gal"]


def pt_nll(name, p):
    a, eta, sig = unpack2(name, p)
    r = lgo - model2(name, lgb, a, eta)
    v = so * so + sig * sig
    return 0.5 * (r * r / v + np.log(2 * np.pi * v))


def gal_nllA(name, p):
    return np.bincount(gal, pt_nll(name, p), minlength=NG)


print("=== Mode A: eta control and sandwich errors ===")
resA = {}
for name in ("H1", "H2", "M", "M2", "S", "S2"):
    p0 = [-9.95, -0.9] + ([0.0] if name.endswith("2") else [])
    r = minimize(lambda p: pt_nll(name, p).sum(), p0, method="Nelder-Mead",
                 options=dict(xatol=1e-8, fatol=1e-10, maxiter=20000, maxfev=20000))
    H = hess(lambda q: pt_nll(name, q).sum(), r.x, h=1e-3)
    C = sandwich(lambda q: gal_nllA(name, q), r.x, H, h=1e-3)
    resA[name] = -r.fun
    print(f"  {name}: lnL = {-r.fun:.3f}")
    report("Hessian ", name, r.x, np.linalg.inv(H))
    report("sandwich", name, r.x, C)
print(f"  2dlnL: H2-H1 = {2*(resA['H2']-resA['H1']):.3f}, M2-M = {2*(resA['M2']-resA['M']):.3f}, "
      f"S2-S = {2*(resA['S2']-resA['S']):.3f}")

# ---------------------------------------------------------------- mode B ------
print("\n=== Mode B: eta control and sandwich errors ===")
start = {"H1": [-10.059, -1.255], "H2": [-9.979, -1.265, 0.072],
         "M": [-10.038, -1.258], "M2": [-9.96, -1.26, 0.07],
         "S": [-10.034, -1.252], "S2": [-9.96, -1.26, 0.07]}
resB = {}
for name in ("H1", "H2", "M2", "S2"):
    f = lambda q: profile(name, np.asarray(q))
    r = minimize(f, start[name], method="Nelder-Mead",
                 options=dict(xatol=1e-5, fatol=1e-6, maxiter=600, maxfev=600))
    r2 = minimize(f, r.x, method="Nelder-Mead",
                  options=dict(xatol=1e-5, fatol=1e-6, maxiter=600, maxfev=600))
    if r2.fun < r.fun:
        r = r2
    H = hess(f, r.x)
    C = sandwich(lambda q: per_gal_profile(name, q), r.x, H)
    resB[name] = -r.fun
    print(f"  {name}: lnL = {-r.fun:.3f}  ({r.nfev} evals)")
    report("Hessian ", name, r.x, np.linalg.inv(H))
    report("sandwich", name, r.x, C)
    if name.endswith("2"):
        a, eta, sig = unpack2(name, r.x)
        e = np.sqrt(C[2, 2]) * np.log(10) * eta
        print(f"     (eta - 1)/sigma_sandwich = {(eta-1)/e:.2f}")
print("  (lnL of M and S in mode B from fit_B_output.txt: M 2962.230, S 2947.130)")
print(f"  2dlnL: H2-H1 = {2*(resB['H2']-resB['H1']):.3f}, M2-M = {2*(resB['M2']-2962.230):.3f}, "
      f"S2-S = {2*(resB['S2']-2947.130):.3f}")
