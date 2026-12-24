"""1287 (a) — Dispersions des naines à partir des vitesses par étoile de Walker et al. 2023
(ApJS 268, 19 ; VizieR J/ApJS/268/19, tables m2fshi, m2fsmed, hectocat), binaires repérées
par variabilité multi-époques, puis ajustement sigma_obs^2/sigma_loi^2 = 1 + (V*/V_loi)^n.

Usage : python e1287_naines_walker.py DOSSIER_VIZIER selection_85_naines.csv
Les données ne sont pas dans le dépôt (téléchargement : miroir VizieR, requête asu-tsv).
sigma_loi = (4/81)^(1/4) V_loi, V_loi^4 = G M_b a0 (a0 = 1,2e-10 m/s^2), comme dans l'article.
"""
import sys, io, numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2d

def load(fn):
    L = [l for l in open(fn, errors="replace").read().splitlines() if l and not l.startswith("#")]
    hdr = L[0].split("\t")
    return pd.read_csv(io.StringIO("\n".join(L[3:])), sep="\t", names=hdr, low_memory=False)

def mlsig(v, e):
    def nll(p):
        m, ls = p; s2 = np.exp(2*ls) + e**2
        return 0.5*np.sum((v-m)**2/s2 + np.log(s2))
    r = minimize(nll, [np.median(v), np.log(max(np.std(v), .5))], method="Nelder-Mead")
    m, ls = r.x; h = 1e-3; f = lambda x: nll([m, x])
    c = (f(ls+h) - 2*f(ls) + f(ls-h))/h**2
    return np.exp(ls), np.exp(ls)*np.sqrt(1/c) if c > 0 else np.nan

def members(g, s):
    g = g[(g.f_Chi2.astype(str).str.strip() == "0") & np.isfinite(g.Vlos) & (g.e_Vlos < 5)].copy()
    g["star"] = np.where(g.Gaia.notna(), g.Gaia.astype(str),
                         g.RAJ2000.round(5).astype(str) + "_" + g.DEJ2000.round(5).astype(str))
    S = []
    for st, h in g.groupby("star"):
        w = 1/h.e_Vlos**2; vm = np.sum(w*h.Vlos)/np.sum(w); n = len(h)
        chi = np.sum((h.Vlos-vm)**2*w)
        S.append(dict(star=st, v=vm, e=1/np.sqrt(np.sum(w)), n=n, p=chi2d.sf(chi, n-1) if n > 1 else np.nan,
                      logg=h.logg.median(), plx=h.plx.median(), eplx=h.e_plx.median(), pmra=h.pmRA.median(),
                      pmde=h.pmDE.median(), ra=h.RAJ2000.median(), de=h.DEJ2000.median(),
                      first=h.iloc[0].Vlos, efirst=h.iloc[0].e_Vlos))
    S = pd.DataFrame(S)
    S = S[((S.logg.isna()) | (S.logg < 4)) & ((S.plx.isna()) | (S.plx/S.eplx < 3))]
    dra = (S.ra-s.ra)*np.cos(np.radians(s.dec))*60; dde = (S.de-s.dec)*60
    pa = np.radians(s.position_angle if np.isfinite(s.position_angle) else 0)
    el = s.ellipticity if np.isfinite(s.ellipticity) else 0
    x = dra*np.sin(pa) + dde*np.cos(pa); y = -dra*np.cos(pa) + dde*np.sin(pa)
    S = S[np.sqrt(x**2 + (y/(1-el))**2)/s.rhalf < 5]
    if np.isfinite(s.pmra) and np.isfinite(s.pmdec):
        S = S[(S.pmra.isna()) | (np.hypot(S.pmra-s.pmra, S.pmde-s.pmdec) < 1)]
    m = S[np.abs(S.v - s.vlos_systemic) < max(4*s.vlos_sigma, 6)]
    for _ in range(10):
        if len(m) < 3: break
        med = np.median(m.v); sd = max(1.4826*np.median(np.abs(m.v-med)), 1)
        m2 = S[np.abs(S.v-med) < np.maximum(3*np.sqrt(sd**2 + S.e**2), 3)]
        if len(m2) == len(m): break
        m = m2
    return m

def fit(T, fixn=None):
    def nll(p):
        lV, n, le = (p if fixn is None else (p[0], fixn, p[1]))
        pred = np.log(T.sl) + 0.5*np.log1p((np.exp(lV)/T.Vl)**n)
        s2 = T.lerr**2 + le**2
        return 0.5*np.sum((np.log(T.sig)-pred)**2/s2 + np.log(s2))
    best = None
    for lV0 in np.log([5, 10, 20]):
        for n0 in ([1, 1.6, 2.5] if fixn is None else [0]):
            x0 = [lV0, n0, .2] if fixn is None else [lV0, .2]
            r = minimize(nll, x0, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-7, fatol=1e-9))
            if best is None or r.fun < best.fun: best = r
    return best

def report(lab, T):
    r = fit(T); r2 = fit(T, 2.0)
    print(f"{lab:40s} N={len(T)} V*={np.exp(r.x[0]):.1f} n={r.x[1]:.2f} | n=2 : 2ΔlnL={2*(r2.fun-r.fun):.2f}")

if __name__ == "__main__":
    d, selfile = sys.argv[1], sys.argv[2]
    W = pd.concat([load(f"{d}/J_ApJS_268_19_{t}.tsv") for t in ("m2fshi", "m2fsmed", "hectocat")], ignore_index=True)
    for c in ["Vlos", "e_Vlos", "logg", "plx", "e_plx", "pmRA", "pmDE", "RAJ2000", "DEJ2000"]:
        W[c] = pd.to_numeric(W[c], errors="coerce")
    W["Target"] = W.Target.astype(str).str.strip()
    sel = pd.read_csv(selfile); keys = set(sel.key)
    rows = []
    for tgt, g in W.groupby("Target"):
        k = tgt.lower()
        if k not in keys: continue
        s = sel[sel.key == k].iloc[0]; m = members(g, s)
        if len(m) < 5: continue
        mult = m[m.n > 1]; binr = mult[mult.p < 0.01]; cl = m[~m.star.isin(binr.star)]
        sc, ec = mlsig(cl.v.values, cl.e.values); s1, _ = mlsig(m["first"].values, m.efirst.values)
        rows.append(dict(key=k, Nmem=len(m), Nmulti=len(mult), Nbin=len(binr), sig_clean=sc, err=ec, sig_1ep=s1))
    R = pd.DataFrame(rows); print(R.round(2).to_string(index=False))
    k4 = (4/81)**0.25
    le = ((sel.vlos_sigma_em.fillna(.2*sel.vlos_sigma) + sel.vlos_sigma_ep.fillna(.2*sel.vlos_sigma))/2/sel.vlos_sigma)
    T = pd.DataFrame(dict(key=sel.key, Vl=sel.Vl, sl=k4*sel.Vl, sig=sel.vlos_sigma.astype(float), lerr=le.astype(float)))
    report("85 naines, littérature", T)
    T2 = T.copy()
    for _, r in R.iterrows():
        if r.sig_clean > .1 and np.isfinite(r.err):
            i = T2.index[T2.key == r.key]
            T2.loc[i, "sig"] = r.sig_clean; T2.loc[i, "lerr"] = r.err/r.sig_clean
    report("85 naines, Walker 2023 substitué", T2)
    com = [k for k in R.key if k in set(T.key) and R.set_index("key").loc[k, "sig_clean"] > .1]
    report("communes, littérature", T[T.key.isin(com)])
    report("communes, Walker 2023 nettoyé", T2[T2.key.isin(com)])
