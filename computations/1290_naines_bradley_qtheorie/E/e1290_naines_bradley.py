"""1290 — Forme de l'écart des naines : loi de puissance contre seuil de Bradley (Maxwell), et marche nette.
Usage : python e1290_naines_bradley.py selection_85_naines.csv naines_walker2023_rapport_loi.csv
sigma_loi = (4/81)^(1/4) V_loi ; vraisemblance gaussienne en ln sigma avec dispersion intrinsèque.
Seuil de Bradley : r^2 = 1 + K (1 - f_s(v_on / sigma_loi)), f_s(u) = erfc(u/√2) + √(2/π) u e^{-u²/2}.
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import erfc
k = (4/81)**0.25
fs = lambda u: erfc(u/np.sqrt(2)) + np.sqrt(2/np.pi)*u*np.exp(-u**2/2)
def fit(D, f, starts):
    def nll(p):
        r2 = f(p[:-1], D)
        if np.any(r2 <= 0): return 1e9
        pred = np.log(D.sl) + 0.5*np.log(r2); s2 = D.lerr**2 + p[-1]**2
        return 0.5*np.sum((np.log(D.sig)-pred)**2/s2 + np.log(s2))
    return min((minimize(nll, x0+[0.25], method="Nelder-Mead", options=dict(maxiter=40000, xatol=1e-8, fatol=1e-10))
                for x0 in starts), key=lambda r: r.fun)
if __name__ == "__main__":
    sel = pd.read_csv(sys.argv[1]); W = pd.read_csv(sys.argv[2])
    le = ((sel.vlos_sigma_em.fillna(.2*sel.vlos_sigma) + sel.vlos_sigma_ep.fillna(.2*sel.vlos_sigma))/2/sel.vlos_sigma)
    T = pd.DataFrame(dict(key=sel.key, Vl=sel.Vl, sl=k*sel.Vl, sig=sel.vlos_sigma.astype(float), lerr=le.astype(float)))
    T2 = T.copy()
    for _, r in W.iterrows():
        i = T2.index[T2.key == r.key]; T2.loc[i, "sig"] = r.sig_W; T2.loc[i, "lerr"] = r.err/r.sig_W
    for lab, D in [("littérature", T), ("Walker 2023 substitué", T2)]:
        rp = fit(D, lambda p, D: 1 + (np.exp(p[0])/D.Vl)**p[1], [[np.log(10), 1.6], [np.log(5), 1], [np.log(15), 2.5]])
        rb = fit(D, lambda p, D: 1 + np.exp(p[1])*(1 - fs(np.exp(p[0])/D.sl)),
                 [[np.log(5), np.log(5)], [np.log(10), np.log(10)], [np.log(3), np.log(3)], [np.log(15), np.log(20)]])
        st = min((fit(D, lambda p, D, Vs=Vs: 1 + np.exp(p[0])*(D.Vl < Vs), [[np.log(3)]]).fun, Vs) for Vs in np.linspace(3, 25, 221))
        print(f"{lab}: puissance V*={np.exp(rp.x[0]):.2f} n={rp.x[1]:.2f} (-lnL={rp.fun:.2f}) ; "
              f"Bradley v_on={np.exp(rb.x[0]):.2f} K={np.exp(rb.x[1]):.2f} (-lnL={rb.fun:.2f}) ; marche V*={st[1]:.2f} (-lnL={st[0]:.2f})")
