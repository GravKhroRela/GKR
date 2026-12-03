# Dossier 812 (810bis) -- calcul E. Usage : python3 -I -B e_812.py <csv> > e_812_sortie.txt
import sys, csv
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.optimize import brentq

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; KMS = 1e3
A0 = 1.132e-10; B = 6 * A0
H, H0 = 0.674, 67.4
RHOC = 3 * (H0 * KMS / (1e3 * KPC)) ** 2 / (8 * np.pi * G)
FC, FB = 0.84, 0.157
VSEUIL = 243.5 * np.sqrt(2)
NOMS_EXCLUS = ('NGC5635', 'UGC12591')

def lire(p):
    with open(p) as f:
        return [r for r in csv.DictReader(l for l in f if not l.startswith('#'))]

# ---- baryons ----
def v2_freeman(r, M, Rd):
    y = np.maximum(r / (2 * Rd), 1e-8)
    return 2 * G * M / Rd * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))

def v2_hernquist(r, M, a):
    return G * M * r / (r + a) ** 2

# ---- loi ----
D = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
def g_loi(gN):
    y = brentq(lambda t: 2 * B * (t - D(t)) - gN, 0, 1e9 if gN > 0 else 1, xtol=1e-14, rtol=1e-13, maxiter=500)
    return B * (2 * y - D(y))

# ---- Moster / NFW ----
def mstar_moster(lM):
    m = 10 ** (lM - 11.590)
    return 2 * 0.0351 / (m ** -1.376 + m ** 0.608) * 10 ** lM
def lM200_moster(lMs):
    return brentq(lambda l: np.log10(mstar_moster(l)) - lMs, 10, 16)
def conc(lM):
    return 10 ** (0.905 - 0.101 * (lM + np.log10(H) - 12))
def v2_nfw(r, lM):
    M = 10 ** lM * MSUN
    R200 = (3 * M / (4 * np.pi * 200 * RHOC)) ** (1 / 3)
    c = conc(lM); x = r / (R200 / c)
    mu = lambda t: np.log(1 + t) - t / (1 + t)
    return G * M * mu(x) / mu(c) / r

def modele(g, conv='M1', rfac=1.0, bt=0.2, fen=(4, 8)):
    V = float(g['Vflat']); eV = float(g['eVflat'])
    if conv == 'M1': lMs, e = float(g['logMs_dec']), float(g['elogMs_dec'])
    elif conv == 'M2': lMs, e = float(g['logMs_W1']), float(g['elogMs_dec'])
    else: lMs, e = float(g['logMs_W1']) + np.log10(0.9 / 0.6), float(g['elogMs_dec'])
    Ms = 10 ** lMs; Mg = 10 ** float(g['logMgas']); Mb = Ms + Mg
    js = 10 ** float(g['logjs'])
    Rd = js / (2 * V) * rfac
    btg = bt if g['bulbe'] == '1' else 0.0
    r = np.linspace(fen[0], fen[1], 41) * Rd * KPC
    Rdm = Rd * KPC
    v2b = (v2_freeman(r, Ms * (1 - btg) * MSUN, Rdm) + v2_freeman(r, Mg * MSUN, 2 * Rdm)
           + (v2_hernquist(r, Ms * btg * MSUN, 0.1 * Rdm) if btg > 0 else 0))
    gN = v2b / r
    Vloi = np.mean(np.sqrt(np.array([g_loi(x) for x in gN]) * r)) / KMS
    lMm = lM200_moster(lMs)
    VFm = np.mean(np.sqrt(v2b + FC * v2_nfw(r, lMm))) / KMS
    VF = lambda lM: np.mean(np.sqrt(v2b + FC * v2_nfw(r, lM))) / KMS
    lo, hi = np.log10(Mb / FB), 15.0
    if VF(lo) > V: issueF, lreq = 'trop rapide', np.nan
    elif VF(hi) < V: issueF, lreq = 'trop lent', np.nan
    else: issueF, lreq = 'capable', brentq(lambda l: VF(l) - V, lo, hi, xtol=1e-6)
    sL = np.sqrt((eV / V / np.log(10)) ** 2 + (0.25 * Ms / Mb) ** 2 * (e ** 2 + 0.1 ** 2))
    sF = np.sqrt(sL ** 2 + 0.1 ** 2)
    dL = np.log10(V / Vloi); dF = np.log10(V / VFm)
    return dict(nom=g['name'], V=V, Rd=Rd, lMb=np.log10(Mb), Vloi=Vloi, VFm=VFm, lMm=lMm,
                dL=dL, dF=dF, sL=sL, sF=sF, issueF=issueF, lreq=lreq,
                lMh=float(g['logMh']), elMh=float(g['elogMh']), H=V > VSEUIL)

def classer(m):
    zL, zF = abs(m['dL']) / m['sL'], abs(m['dF']) / m['sF']
    okL, okF = zL <= 2, zF <= 2
    if m['H']:
        if okF and m['issueF'] == 'capable' and zF < zL: return 'passe en fige'
        if okL and zL < zF: return 'decrit par la loi'
        return 'aucun'
    return 'decrit par la loi' if (okL and zL < zF) else ('fige' if (okF and zF < zL) else 'aucun')

def verdict(res):
    L = [m for m in res if not m['H']]; Hh = [m for m in res if m['H']]
    w = np.array([1 / m['sL'] ** 2 for m in L]); d = np.array([m['dL'] for m in L])
    moy = np.sum(w * d) / np.sum(w); err = 1 / np.sqrt(np.sum(w))
    T1 = abs(moy) < 2 * err or abs(moy) < 0.05
    cl = {m['nom']: classer(m) for m in res}
    T2 = sum(cl[m['nom']] == 'passe en fige' for m in Hh)
    T3 = sum(cl[m['nom']] == 'decrit par la loi' for m in L)
    nHloi = sum(cl[m['nom']] == 'decrit par la loi' for m in Hh)
    nH = len(Hh)
    if nH and T2 >= 2 and T1 and T3 >= 0.75 * len(L): v = 'SOUTENU'
    elif nHloi >= 2: v = 'REFUTE'
    else: v = 'NON SOUTENU'
    return dict(moy=moy, err=err, T1=T1, T2=T2, nH=nH, T3=T3, nL=len(L), nHloi=nHloi, v=v, cl=cl)

def main():
    gal = lire(sys.argv[1])
    print('=== Controle Freeman : pic V/sqrt(GM/Rd) attendu 0,6232 a r=2,15 Rd')
    rr = np.linspace(0.1, 6, 6000)
    vv = np.sqrt(v2_freeman(rr, 1 / G, 1.0)); print(f'  pic = {vv.max():.4f} a r = {rr[vv.argmax()]:.3f} Rd')
    print('=== Controle loi : asymptote V^4 = G M a0 pour masse ponctuelle 1e11 Msun a 1 Mpc')
    Mt = 1e11 * MSUN; rt = 1000 * KPC
    print(f'  V_loi^4/(G M a0) = {(g_loi(G*Mt/rt**2)*rt)**2/(G*Mt*A0):.5f}')
    res = [modele(g) for g in gal]
    print('\n=== Convention principale (M1, R x1, B/T=0,2, fenetre [4;8] Rd)')
    print(f"{'nom':9s} cl  V    Rd   logMb  Vloi  VF_M  logM_M  dL     dF     sL    sF    issueF      lMreq  lMh(t3)  classement")
    vp = verdict(res)
    for m in res:
        print(f"{m['nom']:9s} {'H' if m['H'] else 'L'} {m['V']:4.0f} {m['Rd']:5.2f} {m['lMb']:6.3f} {m['Vloi']:5.1f} {m['VFm']:5.1f} {m['lMm']:6.2f} {m['dL']:+.3f} {m['dF']:+.3f} {m['sL']:.3f} {m['sF']:.3f} {m['issueF']:11s} {m['lreq']:6.2f} {m['lMh']:5.1f}+-{m['elMh']:.1f}  {vp['cl'][m['nom']]}")
    print(f"T1 : moyenne dL(L) = {vp['moy']:+.4f} +- {vp['err']:.4f} -> {'OUI' if vp['T1'] else 'NON'}")
    print(f"T2 : {vp['T2']}/{vp['nH']} H passent en fige ; H decrits par la loi : {vp['nHloi']}")
    print(f"T3 : {vp['T3']}/{vp['nL']} L decrits par la loi")
    print(f"VERDICT PRINCIPAL : {vp['v']}")
    ok = sum(m['issueF'] == 'capable' and abs(m['lreq'] - m['lMh']) <= 2 * m['elMh'] for m in res)
    print(f"Controle de chaine : {ok}/15 avec |logM_req - logMh| <= 2 sigma (seuil 12/15) -> {'OK' if ok >= 12 else 'SUSPECTE'}")
    print('\n=== Robustesse (un facteur a la fois)')
    variantes = [('M2', dict(conv='M2')), ('M3', dict(conv='M3')), ('R x1,4', dict(rfac=1.4)),
                 ('B/T=0', dict(bt=0.0)), ('B/T=0,4', dict(bt=0.4)), ('fen [3;6]', dict(fen=(3, 6))), ('fen [6;12]', dict(fen=(6, 12)))]
    for nom, kw in variantes:
        r2 = [modele(g, **kw) for g in gal]; v2 = verdict(r2)
        hs = ', '.join(f"{m['nom']}:{v2['cl'][m['nom']]}(dL{m['dL']:+.2f}/dF{m['dF']:+.2f})" for m in r2 if m['H'])
        print(f"{nom:10s} T1 {v2['moy']:+.4f}+-{v2['err']:.4f} {'OUI' if v2['T1'] else 'NON'} | T2 {v2['T2']}/{v2['nH']} | T3 {v2['T3']}/{v2['nL']} | {v2['v']} | {hs}")
    print('\n=== Information : sans NGC5635 ni UGC12591')
    r3 = [m for m in res if m['nom'] not in NOMS_EXCLUS]; v3 = verdict(r3)
    print(f"  T1 {v3['moy']:+.4f}+-{v3['err']:.4f} | T2 {v3['T2']}/{v3['nH']} | T3 {v3['T3']}/{v3['nL']} | {v3['v']}")
    print('=== Information : dL en fonction de log V_flat (objets L), extrapolation au-dessus du seuil')
    L = [m for m in res if not m['H']]
    x = np.log10([m['V'] for m in L]); y = np.array([m['dL'] for m in L]); w = 1 / np.array([m['sL'] for m in L]) ** 2
    A = np.vstack([np.ones_like(x), x - np.log10(VSEUIL)]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None])); p = cov @ (A.T @ (w * y))
    print(f"  ajustement L : dL = {p[0]:+.3f} (+-{np.sqrt(cov[0,0]):.3f}) + {p[1]:.2f} (+-{np.sqrt(cov[1,1]):.2f}) * log(V/Vseuil)")
    for m in res:
        if m['H']:
            pred = p[0] + p[1] * (np.log10(m['V']) - np.log10(VSEUIL))
            print(f"  {m['nom']} : dL = {m['dL']:+.3f}, extrapolation de la tendance L = {pred:+.3f}, residu = {m['dL']-pred:+.3f} ({(m['dL']-pred)/m['sL']:+.1f} sigma_L)")

main()
