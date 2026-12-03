"""V-832 : calcul des 9 variables pour chaque zone (A1, A2, P1, P2, P3, P4). Sortie : zones.npz"""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from v833_base import *
try:
    trapz = np.trapezoid
except AttributeError:
    trapz = np.trapz

VARS = ['rho_c', 'sigma_c', 'g_b', 'g_N', 'rb_rc', 'Phi_c2', 'rho_sig3', 'z', 'vir']
EXTRA = ['g_c', 'g_D', 'gc_gb', 'gc_gD', 'rb_rc_moy', 'r']
OUT = {}


def phi_int(r, gfun, rmax):
    r = np.atleast_1d(r); res = np.empty(len(r))
    for i, ri in enumerate(r):
        if ri >= rmax:
            res[i] = gfun(np.array([ri]))[0] * ri; continue
        t = np.geomspace(ri, rmax, 800)
        res[i] = trapz(gfun(t) * t, np.log(t)) + gfun(np.array([rmax]))[0] * rmax
    return res


# ======================= A1 : SPARC =======================
rows = {}
for line in open('donnees/sparc/SPARC_Lelli2016c.mrt'):
    p = line.split()
    if len(p) >= 18:
        try:
            rows[p[0]] = dict(D=float(p[2]), L=float(p[7]), MHI=float(p[13]), Q=int(p[17]))
        except ValueError:
            pass
A1 = {k: [] for k in VARS + EXTRA}; ngal = 0; nneg = 0
for f in sorted(glob.glob('donnees/sparc/rotmod/*_rotmod.dat')):
    name = os.path.basename(f).replace('_rotmod.dat', '')
    info = rows[name]
    d = np.loadtxt(f, comments='#')
    R = d[:, 0] * KPC; Vg, Vd, Vb = d[:, 3], d[:, 4], d[:, 5]
    V2 = (0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb) + Vg * np.abs(Vg)) * 1e6
    gb = V2 / R
    Ms = 0.5 * info['L'] * 1e9
    M200 = moster_M200(Ms); c = 10**logc_DM(M200); H = NFW(M200, c)
    fc = 0.843
    Mc = fc * H.M(R); rhoc = fc * H.rho(R); gc = G * Mc / R**2
    # baryons : masse sphérique équivalente M_b = V_b^2 R / G ; densité locale = dM/dR / 4 pi R^2
    Mb = np.maximum(V2, 0) * R / G
    if len(R) > 1:
        dM = np.gradient(Mb, R)
    else:
        dM = Mb / R
    rhob = dM / (4 * np.pi * R**2); nneg += int((rhob <= 0).sum())
    rhob_moy = Mb / (4 * np.pi / 3 * R**3)
    sig = H.sigma(R)
    # variante : Jeans isotrope, traceur NFW, potentiel total (0,843 NFW + baryons, M_b sphérique)
    def gtv(t, R=R, gb=gb, H=H):
        Rl = R[-1]; Mbl = max(np.maximum(gb, 0)[-1] * Rl**2 / G, 0)
        return np.where(t <= Rl, np.interp(t, R, np.maximum(gb, 0)), G * Mbl / t**2) + G * fc * H.M(t) / t**2
    sigv = []
    for ri in R:
        t = np.geomspace(ri, 1e3 * H.R200, 1500)
        sigv.append(np.sqrt(trapz(H.rho(t) * gtv(t) * t, np.log(t)) / H.rho(ri)))
    A1.setdefault('sigma_tot', []).extend(sigv)
    gN = np.maximum(gb, 0) + gc
    # potentiel : baryons (données jusqu'à R_last puis ponctuel) + 0,843 NFW tronqué à 3 R200 (ponctuel au-delà)
    Rl = R[-1]; Mbl = max(Mb[-1], 0)
    Rt = 3 * H.R200
    def gtot(t, R=R, gb=gb, Rl=Rl, Mbl=Mbl, H=H, Rt=Rt):
        gbt = np.where(t <= Rl, np.interp(t, R, np.maximum(gb, 0)), G * Mbl / t**2)
        gct = G * fc * H.M(np.minimum(t, Rt)) / t**2
        return gbt + gct
    Phi = phi_int(R, gtot, 30 * H.R200)
    z = H0 * info['D'] * MPC / CL
    A1['rho_c'] += list(rhoc); A1['sigma_c'] += list(sig); A1['g_b'] += list(gb); A1['g_N'] += list(gN)
    A1['rb_rc'] += list(rhob / rhoc); A1['Phi_c2'] += list(Phi / CL**2); A1['rho_sig3'] += list(rhoc / sig**3)
    A1['z'] += [z] * len(R); A1['vir'] += [1.0] * len(R); A1['r'] += list(R)
    A1['g_c'] += list(gc); A1['g_D'] += list(g_D(np.maximum(gb, 1e-16))); A1['rb_rc_moy'] += list(rhob_moy / (Mc / (4 * np.pi / 3 * R**3)))
    ngal += 1
A1 = {k: np.array(v) for k, v in A1.items()}
A1['gc_gb'] = A1['g_c'] / A1['g_b']; A1['gc_gD'] = A1['g_c'] / A1['g_D']
print(f"A1 : {ngal} galaxies, {len(A1['g_b'])} points ; rho_b local <= 0 en {nneg} points ; g_b <= 0 en {(A1['g_b']<=0).sum()} points")
OUT['A1'] = A1

# ======================= A2 : KiDS =======================
DIR = 'donnees/donnees_astro/contenu/06_lentilles_brouwer_mistele/brouwer/'
A2 = {k: [] for k in VARS + EXTRA}; A2v = {'rho_c': []}
for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
    d = np.loadtxt(DIR + f'Fig-3_Lensing-rotation-curves_Massbin-{k+1}.txt', comments='#')
    R = d[:, 0] * MPC
    Ms = 10**lm; Mb = 1.3 * Ms
    M200 = moster_M200(Ms); c = 10**logc_DM(M200); H = NFW(M200, c)  # rho_crit(0), comme 817
    Rt = 3 * H.R200
    def Mc_of(t, H=H, Rt=Rt, fond=OMC * RHOC0):
        return H.M(np.minimum(t, Rt)) + np.where(t > Rt, 4 * np.pi / 3 * (t**3 - Rt**3) * fond, 0.0)
    rhoc = np.where(R <= Rt, H.rho(R), OMC * RHOC0)
    rhoc_v = np.where(R <= Rt, H.rho(R), OMC * RHOC0 * 1.2**3)
    Mc = Mc_of(R); gc = G * Mc / R**2
    gb = G * Mb * MS / R**2
    sig = np.where(R <= H.R200, H.sigma(R), 0.0)
    def gtot(t, H=H, Rt=Rt, Mb=Mb):
        return G * (Mb * MS + H.M(np.minimum(t, Rt))) / t**2   # fond exclu du potentiel
    Phi = phi_int(R, gtot, 30 * H.R200)
    with np.errstate(divide='ignore'):
        rs3 = np.where(sig > 0, rhoc / np.where(sig > 0, sig, 1)**3, np.inf)
    A2['rho_c'] += list(rhoc); A2['sigma_c'] += list(sig); A2['g_b'] += list(gb); A2['g_N'] += list(gb + gc)
    A2['rb_rc'] += [0.0] * len(R)   # baryons ponctuels (chaîne 801/817) : rho_b local = 0
    A2['Phi_c2'] += list(Phi / CL**2); A2['rho_sig3'] += list(rs3)
    A2['r'] += list(R); A2['z'] += [0.2] * len(R); A2['vir'] += list((R <= H.R200).astype(float))
    A2['g_c'] += list(gc); A2['g_D'] += list(g_D(gb)); A2['rb_rc_moy'] += list(Mb * MS / Mc)
    A2v['rho_c'] += list(rhoc_v)
    print(f"A2 tranche {k+1}: log M200 = {np.log10(M200):.3f}, c = {c:.2f}, R200 = {H.R200/KPC:.0f} kpc, R = {R[0]/KPC:.0f}-{R[-1]/KPC:.0f} kpc ; "
          f"points > R200 : {(R > H.R200).sum()}, > 3R200 : {(R > Rt).sum()}")
A2 = {k: np.array(v) for k, v in A2.items()}
A2['gc_gb'] = A2['g_c'] / A2['g_b']; A2['gc_gD'] = A2['g_c'] / A2['g_D']
A2['rho_c_var_z02'] = np.array(A2v['rho_c'])
OUT['A2'] = A2

# ======================= P1 : univers linéaire =======================
P1 = {k: [] for k in VARS + EXTRA}
for z in [1100, 100, 30, 10]:
    for lam in np.geomspace(0.1, 100, 61):
        delta = 0.8 * (lam / 16.0)**-0.8 / (1 + z)
        r = lam * MPC / (1 + z)
        rhom = OMM * RHOC0 * (1 + z)**3
        gN = 4 * np.pi * G / 3 * rhom * delta * r
        gb = OMB / OMM * gN; gc = OMC / OMM * gN
        rhoc = OMC * RHOC0 * (1 + z)**3 * (1 + delta)
        P1['rho_c'].append(rhoc); P1['sigma_c'].append(0.0); P1['g_b'].append(gb); P1['g_N'].append(gN)
        P1['rb_rc'].append(OMB / OMC); P1['Phi_c2'].append(gN * r / CL**2); P1['rho_sig3'].append(np.inf)
        P1['z'].append(z); P1['vir'].append(0.0); P1['r'].append(r)
        P1['g_c'].append(gc); P1['g_D'].append(g_D(gb)[0]); P1['rb_rc_moy'].append(OMB / OMC)
P1 = {k: np.array(v) for k, v in P1.items()}
P1['gc_gb'] = P1['g_c'] / P1['g_b']; P1['gc_gD'] = P1['g_c'] / P1['g_D']
print(f"P1 : delta de {0.8*(100/16)**-0.8/1101:.2e} à {0.8*(0.1/16)**-0.8/11:.2f}")
OUT['P1'] = P1

# ======================= P2 : forêt Lyman-alpha =======================
P2 = {k: [] for k in VARS + EXTRA}
for z in np.linspace(2, 5, 7):
    for opd in np.geomspace(1, 10, 11):
        for lam in np.geomspace(0.1, 2, 9):
            for sg in [0.0, 1.0, 5.0, 10.0, 20.0]:
                delta = opd - 1; r = lam * MPC / (1 + z)
                rhom = OMM * RHOC0 * (1 + z)**3
                gN = 4 * np.pi * G / 3 * rhom * delta * r
                gb = OMB / OMM * gN; gc = OMC / OMM * gN
                rhoc = OMC * RHOC0 * (1 + z)**3 * opd
                s = sg * 1e3
                P2['rho_c'].append(rhoc); P2['sigma_c'].append(s); P2['g_b'].append(gb); P2['g_N'].append(gN)
                P2['rb_rc'].append(OMB / OMC); P2['Phi_c2'].append(gN * r / CL**2)
                P2['rho_sig3'].append(rhoc / s**3 if s > 0 else np.inf)
                P2['z'].append(z); P2['vir'].append(0.0); P2['r'].append(r)
                P2['g_c'].append(gc); P2['g_D'].append(g_D(max(gb, 1e-300))[0] if gb > 0 else 0.0); P2['rb_rc_moy'].append(OMB / OMC)
P2 = {k: np.array(v) for k, v in P2.items()}
with np.errstate(divide='ignore', invalid='ignore'):
    P2['gc_gb'] = np.where(P2['g_b'] > 0, P2['g_c'] / np.where(P2['g_b'] > 0, P2['g_b'], 1), np.nan)
    P2['gc_gD'] = np.where(P2['g_D'] > 0, P2['g_c'] / np.where(P2['g_D'] > 0, P2['g_D'], 1), np.nan)
OUT['P2'] = P2


# ======================= P3 / P4 : masse requise =======================
def requis(r, Mfun, fbar_fun, Mpt, H, z, nm):
    """r (m), Mfun(r) masse HSE (kg), fbar_fun(r) fraction baryonique diffuse, Mpt masse ponctuelle (kg)."""
    def Mb_of(t): return fbar_fun(t) * Mfun(t) + Mpt
    def Mloi_of(t): return t**2 * g_loi(G * Mb_of(t) / t**2) / G
    def Mc_of(t): return Mfun(t) - Mloi_of(t)
    sc = lambda a: float(np.ravel(a)[0])
    r = sc(r); M = sc(Mfun(r)); Mb = sc(Mb_of(r)); Mloi = sc(Mloi_of(r)); Mc = M - Mloi
    entre = Mc > 0.2 * M
    e = 1e-3
    dMc = sc(Mc_of(r * (1 + e)) - Mc_of(r * (1 - e))) / (2 * e * r)
    dMb = sc(fbar_fun(r) * (Mfun(r * (1 + e)) - Mfun(r * (1 - e)))) / (2 * e * r)
    rhoHSE = sc(Mfun(r * (1 + e)) - Mfun(r * (1 - e))) / (2 * e * r) / (4 * np.pi * r**2)
    rhoc_der = dMc / (4 * np.pi * r**2)
    rhoc = (Mc / M) * rhoHSE; rhob = dMb / (4 * np.pi * r**2)
    gb = G * Mb / r**2; gc = G * Mc / r**2
    sig = H.sigma(r)[0]
    Rt = 3 * H.R200
    def gtot(t):
        tt = np.minimum(t, Rt)
        return G * (Mb_of(tt) + np.maximum(Mc_of(tt), 0.0)) / t**2
    Phi = phi_int(r, gtot, 30 * H.R200)[0]
    return dict(entre=entre, def_frac=Mc / M, rho_c=rhoc, sigma_c=sig, g_b=gb, g_N=gb + gc, rb_rc=rhob / rhoc,
                Phi_c2=Phi / CL**2, rho_sig3=rhoc / sig**3, z=z, vir=1.0, g_c=gc, g_D=g_D(gb)[0],
                rb_rc_moy=Mb / Mc, r=r, nom=nm, rho_c_der=rhoc_der, sig3_der=rhoc_der / sig**3)


P3 = {k: [] for k in VARS + EXTRA}; P3info = []
for line in open('donnees/donnees_astro/contenu/07_amas_groupes_xcop/xcop_eckert19.csv'):
    if line.startswith('#') or line.startswith('name'): continue
    p = line.strip().split(',')
    nm = p[0]; z, c200, R500, R200 = map(float, p[1:5]); M500, M200 = float(p[5]) * 1e14, float(p[6]) * 1e14
    f500, f200 = float(p[7]), float(p[8])
    H = NFW(M200, c200); H.R200 = R200 * MPC; H.rs = H.R200 / c200
    H.rhos = M200 * MS / (4 * np.pi * H.rs**3 * mnfw(c200))
    for lab, r, Mref, rref, fg in [('0,1 R500', 0.1 * R500 * MPC, M500, R500 * MPC, f500),
                                   ('R500', R500 * MPC, M500, R500 * MPC, f500),
                                   ('R200', R200 * MPC, M200, R200 * MPC, f200)]:
        Mfun = lambda t, Mref=Mref, rref=rref, H=H: Mref * MS * H.M(t) / H.M(rref)
        fbf = lambda t, fg=fg: fg + 0.02
        d = requis(r, Mfun, fbf, 0.0, H, z, nm + ' ' + lab)
        P3info.append((nm, lab, d['def_frac'], d['entre']))
        if d['entre']:
            for k in VARS + ['g_c','g_D','rb_rc_moy','rho_c_der','sig3_der','r']: P3.setdefault(k, []).append(d[k])
P3 = {k: np.array(v, float) for k, v in P3.items()}
P3['gc_gb'] = P3['g_c'] / P3['g_b']; P3['gc_gD'] = P3['g_c'] / P3['g_D']
OUT['P3'] = P3
print("P3 : déficits (M_HSE - M_loi)/M_HSE :")
for nm, lab, df, en in P3info: print(f"   {nm:8s} {lab:9s} {df:6.3f} {'entre' if en else 'EXCLU'}")

# z des groupes (NED, valeurs approximatives de mémoire ; n'entre qu'en paire)
ZG = dict(NGC5044=0.0090, NGC1550=0.0124, NGC2563=0.0149, A262=0.0161, NGC533=0.0185, MKW4=0.0200, IC1860=0.0223,
          NGC5129=0.0230, NGC4325=0.0257, ESO5520200=0.0314, AWM4=0.0317, ESO3060170=0.0358, RGH80=0.0379,
          MS0116=0.0452, A2717=0.0498, RXJ1159=0.0810)
P4 = {k: [] for k in VARS + EXTRA}; P4info = []
rhoc70 = 3 * (70e3 / MPC)**2 / (8 * np.pi * G)
for line in open('donnees/donnees_web/gastaldello07_table4.csv'):
    if line.startswith('#') or line.startswith('name'): continue
    p = line.strip().split(',')
    nm = p[0]; Dl, cD, rD, MD, fg, LK = map(float, p[1:7])
    rD *= KPC; MD *= 1e13; rs = rD / cD
    # NFW : M(r) = M_D m(r/rs)/m(c_D) ; R200 (rho_crit H0 = 70) par résolution
    rhos = MD * MS / (4 * np.pi * rs**3 * mnfw(cD))
    from scipy.optimize import brentq
    x200 = brentq(lambda x: 3 * rhos * mnfw(x) / x**3 - 200 * rhoc70, 0.1, 100)
    H = NFW(1e13, 5); H.rs = rs; H.rhos = rhos; H.R200 = x200 * rs
    Mfun = lambda t, H=H: H.M(t)
    d = requis(rD, Mfun, lambda t, fg=fg: fg, LK * 1e11 * MS, H, ZG[nm], nm)
    P4info.append((nm, d['def_frac'], d['entre'], rD / H.R200))
    if d['entre']:
        for k in VARS + ['g_c','g_D','rb_rc_moy','rho_c_der','sig3_der','r']: P4.setdefault(k, []).append(d[k])
P4 = {k: np.array(v, float) for k, v in P4.items()}
P4['gc_gb'] = P4['g_c'] / P4['g_b']; P4['gc_gD'] = P4['g_c'] / P4['g_D']
OUT['P4'] = P4
print("P4 : déficits (M - M_loi)/M à r_D :")
for nm, df, en, x in P4info: print(f"   {nm:11s} {df:6.3f} {'entre' if en else 'EXCLU'}  r_D/R200 = {x:.2f}")

np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'zones833.npz'),
         **{f'{z}__{k}': v for z, d in OUT.items() for k, v in d.items()})
print("ok")
