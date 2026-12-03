# Verificateur independant V -- protocole 812 (super-spirales bis)
import numpy as np, csv, sys, io
from scipy.special import i0, i1, k0, k1, i0e, i1e, k0e, k1e
from scipy.optimize import brentq
from scipy.integrate import quad

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
a0 = 1.132e-10; B = 6 * a0
H0 = 67.4; h = 0.674
H0SI = H0 * 1e3 / (1e3 * KPC)  # km/s/Mpc -> 1/s
RHOC = 3 * H0SI**2 / (8 * np.pi * G)
FC = 0.84; FB = 0.157
VSEUIL = 243.5 * np.sqrt(2)
LOGM1, NM, BETA, GAMMA = 11.590, 0.0351, 1.376, 0.608
BULBES = {"NGC1167", "NGC1324", "NGC2713", "NGC5635", "UGC08179"}

# ---------- donnees ----------
def lire(path):
    lignes = [l for l in open(path) if not l.startswith("#") and l.strip()]
    rd = csv.DictReader(io.StringIO("".join(lignes)))
    out = []
    for r in rd:
        d = {k: (r[k] if k == "name" else float(r[k])) for k in r}
        out.append(d)
    return out

# ---------- baryons ----------
def v2_freeman(r, M, Rd):
    """V^2 (m^2/s^2) disque exponentiel mince, r,Rd en m, M en kg."""
    y = r / (2 * Rd)
    # I0K0 - I1K1 via fonctions mises a l'echelle (stables)
    f = i0e(y) * k0e(y) - i1e(y) * k1e(y)
    return 2 * G * M / Rd * y**2 * f

def v2_hernquist(r, M, a):
    return G * M * r / (r + a)**2

def v2_bar(r, Ms, Mg, Rd, BT):
    Mb_bulbe = Ms * BT
    v2 = v2_freeman(r, Ms * (1 - BT), Rd) + v2_freeman(r, Mg, 2 * Rd)
    if BT > 0:
        v2 = v2 + v2_hernquist(r, Mb_bulbe, 0.1 * Rd)
    return v2

# ---------- loi ----------
def D(y):
    return y * (np.sqrt(1 + 9 * y * y) - 3 * y)

def loi_g(gN):
    """resout gN = 2B(y-D(y)) puis g = B(2y-D)."""
    t = gN / (2 * B)
    hi = 1.0
    while (hi - D(hi)) < t:
        hi *= 2
    y = brentq(lambda yy: yy - D(yy) - t, 0.0, hi, xtol=1e-300, rtol=1e-14, maxiter=500)
    return B * (2 * y - D(y))

# ---------- Moster & NFW ----------
def moster_ms(logM):
    M = 10**logM; M1 = 10**LOGM1
    return 2 * NM * M / ((M / M1)**(-BETA) + (M / M1)**GAMMA)

def moster_inv(logMs):
    return brentq(lambda lm: np.log10(moster_ms(lm)) - logMs, 10.0, 16.0, xtol=1e-12)

def conc(logM200):
    return 10**(0.905 - 0.101 * (logM200 + np.log10(h) - 12))

def r200(logM200):
    M = 10**logM200 * MSUN
    return (3 * M / (4 * np.pi * 200 * RHOC))**(1 / 3)

def v2_nfw(r, logM200):
    M = 10**logM200 * MSUN; R = r200(logM200); c = conc(logM200)
    rs = R / c; x = r / rs
    m = lambda u: np.log1p(u) - u / (1 + u)
    return G * M / r * m(x) / m(c)

# ---------- predictions ----------
def rayons(Rd, fen):
    return np.linspace(fen[0] * Rd, fen[1] * Rd, 41)

def vpred_loi(Ms, Mg, Rd, BT, fen):
    r = rayons(Rd, fen)
    v2b = v2_bar(r, Ms, Mg, Rd, BT)
    v = [np.sqrt(loi_g(vb / rr) * rr) for vb, rr in zip(v2b, r)]
    return np.mean(v) / 1e3

def vpred_fige(Ms, Mg, Rd, BT, fen, logM200):
    r = rayons(Rd, fen)
    v2 = v2_bar(r, Ms, Mg, Rd, BT) + FC * v2_nfw(r, logM200)
    return np.mean(np.sqrt(v2)) / 1e3

def famille_F(Ms, Mg, Rd, BT, fen, Vflat):
    Mb = (Ms + Mg) / MSUN
    lo = np.log10(Mb / FB); hi = 15.0
    vlo = vpred_fige(Ms, Mg, Rd, BT, fen, lo); vhi = vpred_fige(Ms, Mg, Rd, BT, fen, hi)
    # verif monotonie sur grille
    grille = np.linspace(lo, hi, 60)
    vv = [vpred_fige(Ms, Mg, Rd, BT, fen, g) for g in grille]
    mono = bool(np.all(np.diff(vv) > 0))
    if vlo > Vflat:
        return "trop rapide", np.nan, lo, mono
    if vhi < Vflat:
        return "trop lent", np.nan, lo, mono
    lm = brentq(lambda g: vpred_fige(Ms, Mg, Rd, BT, fen, g) - Vflat, lo, hi, xtol=1e-8)
    return "capable", lm, lo, mono

# ---------- analyse d'une convention ----------
def analyse(data, conv="M1", Rfac=1.0, BT=0.2, fen=(4, 8), exclure=()):
    res = []
    for d in data:
        if d["name"] in exclure:
            continue
        if conv == "M1":
            lMs = d["logMs_dec"]; eMs = d["elogMs_dec"]
        elif conv == "M2":
            lMs = d["logMs_W1"]; eMs = 0.2
        elif conv == "M3":
            lMs = d["logMs_W1"] + np.log10(0.9 / 0.6); eMs = 0.2
        Ms = 10**lMs * MSUN; Mg = 10**d["logMgas"] * MSUN
        Mb = Ms + Mg
        V = d["Vflat"]; eV = d["eVflat"]
        js = 10**d["logjs"]
        Rd_kpc = js / (2 * V) * Rfac
        Rd = Rd_kpc * KPC
        bt = BT if d["name"] in BULBES else 0.0
        VL = vpred_loi(Ms, Mg, Rd, bt, fen)
        lM200M = moster_inv(lMs)
        VM = vpred_fige(Ms, Mg, Rd, bt, fen, lM200M)
        issue, lmF, lo, mono = famille_F(Ms, Mg, Rd, bt, fen, V)
        sL = np.sqrt((eV / (V * np.log(10)))**2 + (0.25 * Ms / Mb)**2 * (eMs**2 + 0.1**2))
        sF = np.sqrt(sL**2 + 0.10**2)
        dL = np.log10(V / VL); dF = np.log10(V / VM)
        zL = abs(dL) / sL; zF = abs(dF) / sF
        loiOK = abs(dL) <= 2 * sL; figOK = abs(dF) <= 2 * sF
        H = V > VSEUIL
        cls = "H" if H else "L"
        if H:
            if figOK and issue == "capable" and zF < zL:
                cl = "passe en fige"
            elif loiOK and zL < zF:
                cl = "decrit par la loi"
            else:
                cl = "aucun"
        else:
            cl = "decrit par la loi" if (loiOK and zL < zF) else "non"
        res.append(dict(name=d["name"], V=V, eV=eV, Rd=Rd_kpc, Mb=np.log10(Mb / MSUN),
                        lMs=lMs, VL=VL, VM=VM, lM200M=lM200M, dL=dL, dF=dF, sL=sL, sF=sF,
                        zL=zL, zF=zF, loiOK=loiOK, figOK=figOK, cls=cls, cl=cl,
                        issue=issue, lmF=lmF, lmFlo=lo, mono=mono,
                        logMh=d["logMh"], elogMh=d["elogMh"]))
    return res

def verdict(res):
    L = [r for r in res if r["cls"] == "L"]; Hs = [r for r in res if r["cls"] == "H"]
    w = np.array([1 / r["sL"]**2 for r in L]); x = np.array([r["dL"] for r in L])
    m = np.sum(w * x) / np.sum(w); e = 1 / np.sqrt(np.sum(w))
    T1 = (abs(m) < 2 * e) or (abs(m) < 0.05)
    T2 = sum(r["cl"] == "passe en fige" for r in Hs)
    T3 = sum(r["cl"] == "decrit par la loi" for r in L)
    nHloi = sum(r["cl"] == "decrit par la loi" for r in Hs)
    nH = len(Hs); nL = len(L)
    # lettre : T2 >= 2/3 lu comme T2/nH >= 2/3 ; T3 >= 9/12 lu comme T3/nL >= 9/12 ;
    # REFUTE : au moins 2 objets H decrits par la loi.
    if T2 / nH >= 2 / 3 - 1e-12 and T1 and T3 / nL >= 0.75 - 1e-12:
        v = "SOUTENU"
    elif nHloi >= 2:
        v = "REFUTE"
    else:
        raisons = []
        if T2 / nH < 2 / 3 - 1e-12: raisons.append(f"T2={T2}/{nH}")
        if not T1: raisons.append("T1 echoue")
        if T3 / nL < 0.75 - 1e-12: raisons.append(f"T3={T3}/{nL}")
        v = "NON SOUTENU (" + ", ".join(raisons) + ")"
    return dict(m=m, e=e, T1=T1, T2=T2, T3=T3, nH=nH, nL=nL, nHloi=nHloi, v=v)

def tableau(res, out):
    out.write("| Objet | Vflat | R_d (kpc) | log M_b | V_loi | log M200(Moster) | V_F(M) | Δ_L | Δ_F | σ_L | σ_F | |Δ_L|/σ_L | |Δ_F|/σ_F | loi OK | figé OK | groupe | classement | famille F | log M200 F | logMh t3 |\n")
    out.write("|" + "---|" * 21 + "\n")
    for r in res:
        lmF = f"{r['lmF']:.2f}" if np.isfinite(r["lmF"]) else f"— (borne {r['lmFlo']:.2f})"
        out.write(f"| {r['name']} | {r['V']:.0f} | {r['Rd']:.2f} | {r['Mb']:.3f} | {r['VL']:.1f} | {r['lM200M']:.2f} | {r['VM']:.1f} | "
                  f"{r['dL']:+.3f} | {r['dF']:+.3f} | {r['sL']:.3f} | {r['sF']:.3f} | {r['zL']:.2f} | {r['zF']:.2f} | "
                  f"{'oui' if r['loiOK'] else 'non'} | {'oui' if r['figOK'] else 'non'} | {r['cls']} | {r['cl']} | {r['issue']} | {lmF} | {r['logMh']:.1f}±{r['elogMh']:.1f} |\n")

def controle_chaine(res):
    n = 0; det = []
    for r in res:
        ok = np.isfinite(r["lmF"]) and abs(r["lmF"] - r["logMh"]) <= 2 * r["elogMh"]
        n += ok
        det.append((r["name"], r["issue"], r["lmF"], r["logMh"], r["elogMh"], ok))
    return n, det

# ---------- controles internes ----------
def controles(out):
    out.write("## Contrôles internes\n\n")
    M = 1e11 * MSUN; Rd = 5 * KPC
    rr = np.linspace(1.5, 3.0, 3001) * Rd
    v = np.sqrt(v2_freeman(rr, M, Rd)); i = np.argmax(v)
    out.write(f"- Freeman : pic à r = {rr[i]/Rd:.4f} R_d, V_max/√(GM/R_d) = {v[i]/np.sqrt(G*M/Rd):.5f} (attendu ≈ 2,15 R_d et 0,6224).\n")
    # integration numerique independante : potentiel du disque mince par integrale de Bessel
    # V^2(R) = R * integral_0^inf  k J1(kR) * 2πG Σ0 Rd^2 k ... formule de Toomre: dPhi/dR = 2πG ∫ S(k) k J1(kR) dk
    # avec S(k) = Σ0 Rd^2 / (1+k^2 Rd^2)^{3/2} (transformee de Hankel de l'exponentielle) -> on teste aussi
    from scipy.special import j1
    S0 = M / (2 * np.pi * Rd**2)
    ecarts = []
    for xR in [0.5, 1.0, 2.2, 4.0, 8.0, 12.0]:
        R = xR * Rd
        f = lambda u: (u / (1 + u * u)**1.5) * j1(u * xR)  # u = k Rd
        I, _ = quad(f, 0, 400, limit=4000)
        v2num = 2 * np.pi * G * S0 * R * I
        ecarts.append((xR, np.sqrt(v2num) / np.sqrt(v2_freeman(R, M, Rd)) - 1))
    out.write("- Freeman vs intégrale de Hankel indépendante (V_num/V_Bessel − 1) : " +
              ", ".join(f"r={a}R_d: {b:+.1e}" for a, b in ecarts) + "\n")
    # Masse : limite Kepler
    R = 200 * Rd
    out.write(f"- Freeman à 200 R_d : V²R/(GM) = {v2_freeman(R, M, Rd)*R/(G*M):.5f} (attendu → 1).\n")
    # NFW
    lm = 12.0; R = r200(lm); c = conc(lm)
    V200 = np.sqrt(G * 1e12 * MSUN / R)
    rr = np.linspace(0.05, 1.0, 20001) * R
    vv = np.sqrt(v2_nfw(rr, lm)); i = np.argmax(vv)
    fc = np.log1p(c) - c / (1 + c)
    vmax_th = V200 * np.sqrt(0.216217 * c / fc)
    out.write(f"- NFW log M200=12 : R200 = {R/KPC:.2f} kpc, V200 = {V200/1e3:.2f} km/s, c = {c:.3f}, "
              f"V(R200) = {np.sqrt(v2_nfw(R, lm))/1e3:.2f} km/s, V_max = {vv[i]/1e3:.2f} km/s à r = {rr[i]/(R/c):.4f} r_s "
              f"(théorie : {vmax_th/1e3:.2f} km/s à 2,1626 r_s). Densité moyenne dans R200 / ρ_c = {1e12*MSUN/(4/3*np.pi*R**3)/RHOC:.2f}.\n")
    # Moster
    for lMs in [10.9, 11.2, 11.6]:
        lm = moster_inv(lMs)
        out.write(f"- Moster : log M* = {lMs} → log M200 = {lm:.3f} (retour : {np.log10(moster_ms(lm)):.4f}).\n")
    # loi : limites
    for gN in [1e-14, 1e-12, 1e-10, 1e-8]:
        g = loi_g(gN)
        out.write(f"- Loi : g_N = {gN:.0e} → g = {g:.4e} ; √(a0 g_N) = {np.sqrt(a0*gN):.4e} ; g_N + a0 = {gN+a0:.4e}.\n")
    yy = np.logspace(-6, 4, 2000); t = yy - D(yy)
    out.write(f"- Monotonie de y − D(y) sur [1e-6 ; 1e4] : {bool(np.all(np.diff(t) > 0))}.\n\n")

def main():
    data = lire("calculs/812_super_spirales_bis/donnees/diteodoro23_ar5iv_2e_extraction.csv")
    out = sys.stdout
    out.write(f"# Sortie brute V 812\n\nV_seuil = {VSEUIL:.2f} km/s ; ρ_c = {RHOC:.4e} kg/m³\n\n")
    controles(out)
    res = analyse(data)
    out.write("## Convention principale (M1, R×1, B/T=0,2, [4;8])\n\n")
    tableau(res, out)
    vp = verdict(res)
    out.write(f"\nT1 : moyenne pondérée Δ_L(L) = {vp['m']:+.4f} ± {vp['e']:.4f} dex → {'satisfait' if vp['T1'] else 'NON satisfait'} "
              f"(|m|/e = {abs(vp['m'])/vp['e']:.2f})\nT2 = {vp['T2']}/{vp['nH']} ; T3 = {vp['T3']}/{vp['nL']} ; H décrits par la loi = {vp['nHloi']}\n"
              f"VERDICT : {vp['v']}\n")
    out.write(f"Monotonie famille F vérifiée pour tous : {all(r['mono'] for r in res)}\n\n")
    n, det = controle_chaine(res)
    out.write(f"## Contrôle de chaîne : {n}/15 (seuil 12)\n\n")
    for d in det:
        out.write(f"- {d[0]} : {d[1]}, log M200F = {d[2]:.2f}, logMh = {d[3]}±{d[4]} → {'OK' if d[5] else 'hors 2σ'}\n")
    out.write("\n## Robustesse\n\n")
    variantes = [("M2", dict(conv="M2")), ("M3", dict(conv="M3")), ("R×1,4", dict(Rfac=1.4)),
                 ("B/T=0", dict(BT=0.0)), ("B/T=0,4", dict(BT=0.4)), ("fenêtre [3;6]", dict(fen=(3, 6))),
                 ("fenêtre [6;12]", dict(fen=(6, 12)))]
    for nom, kw in variantes:
        rv = analyse(data, **kw); vv = verdict(rv)
        Hs = [r for r in rv if r["cls"] == "H"]
        out.write(f"### {nom}\nT1 = {vv['m']:+.4f} ± {vv['e']:.4f} ({'ok' if vv['T1'] else 'échec'}) ; T2 = {vv['T2']}/{vv['nH']} ; T3 = {vv['T3']}/{vv['nL']} ; "
                  f"H loi = {vv['nHloi']} → {vv['v']}\n")
        for r in Hs:
            out.write(f"  - {r['name']} : Δ_L={r['dL']:+.3f} (z={r['zL']:.2f}), Δ_F={r['dF']:+.3f} (z={r['zF']:.2f}), F={r['issue']} {r['lmF']:.2f} → {r['cl']}\n")
        out.write("  - L non décrits par la loi : " + ", ".join(f"{r['name']}(Δ_L={r['dL']:+.3f},zL={r['zL']:.2f},zF={r['zF']:.2f})" for r in rv if r['cls']=='L' and r['cl']!='decrit par la loi') + "\n\n")
        if nom in ("B/T=0", "fenêtre [6;12]", "R×1,4"):
            tableau(rv, out); out.write("\n")
    out.write("## Information : sans NGC5635 et UGC12591\n\n")
    rx = analyse(data, exclure=("NGC5635", "UGC12591")); vx = verdict(rx)
    out.write(f"T1 = {vx['m']:+.4f} ± {vx['e']:.4f} ; T2 = {vx['T2']}/{vx['nH']} ; T3 = {vx['T3']}/{vx['nL']} ; H loi = {vx['nHloi']} → {vx['v']}\n\n")
    out.write("## Information : Δ_L vs V_flat\n\n")
    V = np.array([r["V"] for r in res]); x = np.array([r["dL"] for r in res]); s = np.array([r["sL"] for r in res])
    w = 1 / s**2
    A = np.vstack([np.ones_like(V), (V - 300) / 100]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None])); p = cov @ (A.T @ (w * x))
    chi2 = np.sum(w * (x - A @ p)**2)
    out.write(f"Pente pondérée (15 obj.) : {p[1]:+.4f} ± {np.sqrt(cov[1,1]):.4f} dex par 100 km/s (ordonnée à 300 km/s {p[0]:+.4f}) ; χ² = {chi2:.2f} / 13\n")
    pu = np.polyfit(V, x, 1)
    out.write(f"Pente non pondérée : {pu[0]*100:+.4f} dex par 100 km/s\n")
    Hm = V > VSEUIL
    mH = np.sum(w[Hm] * x[Hm]) / np.sum(w[Hm]); eH = 1 / np.sqrt(np.sum(w[Hm]))
    mL = np.sum(w[~Hm] * x[~Hm]) / np.sum(w[~Hm]); eL = 1 / np.sqrt(np.sum(w[~Hm]))
    out.write(f"Moyennes pondérées : L = {mL:+.4f} ± {eL:.4f}, H = {mH:+.4f} ± {eH:.4f} ; saut H−L = {mH-mL:+.4f} ± {np.hypot(eH,eL):.4f} dex\n")
    A2 = np.vstack([np.ones_like(V), (V - VSEUIL) / 100, Hm.astype(float)]).T
    cov2 = np.linalg.inv(A2.T @ (A2 * w[:, None])); p2 = cov2 @ (A2.T @ (w * x))
    out.write(f"Modèle pente + marche au seuil : pente {p2[1]:+.4f} ± {np.sqrt(cov2[1,1]):.4f} /100 km/s, saut {p2[2]:+.4f} ± {np.sqrt(cov2[2,2]):.4f} dex\n")
    # pente sur L seulement, extrapolee au seuil
    AL = A[~Hm]; wL = w[~Hm]
    covL = np.linalg.inv(AL.T @ (AL * wL[:, None])); pL = covL @ (AL.T @ (wL * x[~Hm]))
    out.write(f"Pente sur L seuls : {pL[1]:+.4f} ± {np.sqrt(covL[1,1]):.4f} /100 km/s\n")
    for r in res:
        out.write(f"  {r['name']} V={r['V']:.0f} Δ_L={r['dL']:+.3f}\n")

if __name__ == "__main__":
    main()
