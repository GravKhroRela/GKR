"""1287 (b) — Effet du champ extérieur sur SPARC avec un champ tiré des voisins de Kourkchi & Tully 2017
(ApJ 843, 16 ; VizieR J/ApJ/843/16/table3). Formule algébrique de Chae et al. 2020 (ApJ 904, 51),
e -> lambda*e, rapport masse-lumière libre par galaxie (a priori 0,1 dex autour de 0,5).

Usage : python e1287_champ_exterieur.py SPARC_Lelli2016c.mrt Rotmod_LTG.zip J_ApJ_843_16_table3.tsv
Données non incluses dans le dépôt.
"""
import sys, io, re, zipfile, numpy as np, pandas as pd
from scipy.optimize import minimize, minimize_scalar

G = 4.30091e-6; conv = 1e6/3.0857e19; A0REF = 1.2e-10

def load(fn):
    L = [l for l in open(fn, errors="replace").read().splitlines() if l and not l.startswith("#")]
    return pd.read_csv(io.StringIO("\n".join(L[3:])), sep="\t", names=L[0].split("\t"), low_memory=False)

def norm(s):
    s = str(s).upper().replace(" ", "").replace("-", "").replace("_", "")
    return re.sub(r"^(NGC|UGC|IC|DDO|ESO|KK|UGCA|PGC|F)0+(\d)", r"\1\2", s)

def xyz(l, b, D):
    l, b = np.radians(l), np.radians(b)
    return np.c_[D*np.cos(b)*np.cos(l), D*np.cos(b)*np.sin(l), D*np.sin(b)]

def nu_e(z, e):
    A = e*(1+e/2)/(1+e); B = 1+e
    return 0.5 - A/z + np.sqrt((0.5 - A/z)**2 + B/z)

def gal_nll(P, e, A0, sig):
    def f(lu):
        gb = P["gg"] + 0.5*10**lu*P["gs"]
        if np.any(gb <= 0): return 1e9
        pred = np.log10(gb*nu_e(gb/A0, np.full_like(gb, e)))
        s2 = P["el"]**2 + sig**2
        return 0.5*np.sum((np.log10(P["go"]) - pred)**2/s2 + np.log(s2)) + 0.5*(lu/0.1)**2
    return minimize_scalar(f, bounds=(-.5, .5), method="bounded").fun

if __name__ == "__main__":
    mrt, zf, k3 = sys.argv[1:4]
    txt = open(mrt).read().splitlines(); i0 = max(i for i, l in enumerate(txt) if l.startswith("----"))
    cols = ["Galaxy","T","D","e_D","f_D","Inc","e_Inc","L36","e_L36","Reff","SBeff","Rdisk","SBdisk","MHI","RHI","Vflat","e_Vflat","Q"]
    SP = pd.DataFrame([l.split()[:18] for l in txt[i0+1:] if l.strip()], columns=cols)
    for c in cols[1:]: SP[c] = pd.to_numeric(SP[c])
    Z = zipfile.ZipFile(zf)
    RC = {n.split("/")[-1].replace("_rotmod.dat", ""): np.loadtxt(io.StringIO(Z.read(n).decode()), comments="#")
          for n in Z.namelist() if n.endswith(".dat")}
    K = load(k3)
    for c in ["PGC", "SGLON", "SGLAT", "logK", "Dist", "VLS"]: K[c] = pd.to_numeric(K[c], errors="coerce")
    K["nn"] = K.Name.map(norm); SP["nn"] = SP.Galaxy.map(norm)
    M = SP.merge(K[["nn", "PGC", "SGLON", "SGLAT"]], on="nn", how="left")
    M = M[M.PGC.notna() & (M.Q <= 2) & (M.Inc >= 30)]
    K["Dn"] = K.Dist.where(K.Dist.notna(), K.VLS/75.)
    K = K[np.isfinite(K.Dn) & (K.Dn > 0) & np.isfinite(K.logK)]
    XK = xyz(K.SGLON.values, K.SGLAT.values, K.Dn.values)*1e3; MK = 0.8*10**K.logK.values
    parts, E = [], []
    for _, r in M.iterrows():
        a = RC[r.Galaxy]; R, V, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
        gbar = (Vg*np.abs(Vg) + .5*Vd**2 + .7*Vb**2)/R*conv; ok = (gbar > 0) & (eV/V < .2)
        dv = XK - xyz(r.SGLON, r.SGLAT, r.D)[0]*1e3; dist = np.linalg.norm(dv, axis=1)
        s = (K.PGC.values != r.PGC) & (dist > 3*R.max()) & (dist < 5000)
        eN = np.linalg.norm((G*MK[s][:, None]*dv[s]/dist[s][:, None]**3).sum(0))*conv/A0REF
        E.append(dict(gal=r.Galaxy, e=eN/2 + np.sqrt(eN**2/4 + eN)))
        parts.append(dict(gg=(Vg*np.abs(Vg))[ok]/R[ok]*conv, gs=(Vd**2 + 1.4*Vb**2)[ok]/R[ok]*conv,
                          go=(V**2/R*conv)[ok], el=(2*eV/V/np.log(10))[ok]))
    E = pd.DataFrame(E); print("N =", len(E)); print(E.e.describe())
    tot = lambda lam, a0f, sg, mask=None: sum(gal_nll(P, lam*E.e.values[i]*A0REF/(a0f*1e-10), a0f*1e-10, sg)
                                             for i, P in enumerate(parts) if mask is None or mask[i])
    b = minimize(lambda p: tot(0, p[0], abs(p[1])), [1., .08], method="Nelder-Mead",
                 options=dict(maxiter=200, xatol=1e-3, fatol=1e-2))
    a0f, sg = b.x[0], abs(b.x[1]); print("lambda=0 : a0 = %.3f e-10, dispersion %.3f dex" % (a0f, sg))
    lams = [0, .25, .5, 1, 1.5, 2, 3]
    for lab, mask in [("toutes", None), ("sans les 3 plus exposées", ~E.e.rank(ascending=False).le(3).values)]:
        L = [tot(l, a0f, sg, mask) for l in lams]
        print(lab, "2ΔlnL contre lambda=0 :", [round(2*(L[0]-x), 2) for x in L])
