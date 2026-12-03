"""V-842 : contenu baryonique des petits halos et croissance. Ecrit par V, aucun E/ lu.
Reutilise V/839 (vbase, v837cos, v838.M_loi, v839.Rsp_of) et les fonctions de V/841 (Mdeg, ebar, grow),
recopiees ici a l'identique (v841.py est un script qui s'execute a l'import)."""
import sys
sys.path.insert(0, 'calculs/839_splashback/V')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import vbase as vb
import v837cos as cs
import v839
from v839 import Rsp_of
from v838 import M_loi

# --- seul changement de 841, repris : intervalle R200m elargi
def _R200m_large(H, z):
    rm = 200 * vb.OMM * vb.RHOC0 * (1 + z)**3
    f = lambda r: H.M(np.array([r]))[0] - 4 * np.pi / 3 * rm * r**3
    return brentq(f, 1e-5 * H.R200, 10 * H.R200, rtol=1e-12)
v839.R200m_of = _R200m_large

HB = 1.054571817e-34; G = 6.674e-11; EV = 1.602176634e-19; C = 2.998e8
Z32 = 2.612; MS = vb.MS; KPC = 3.0857e19
m_kg = 3.4 * EV / C**2
SSTAR = Z32 * m_kg**4 / ((2 * np.pi)**1.5 * HB**3)
FB = 0.049 / 0.315; h = 0.674

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

# ---------------- M_deg (V/841)
def rhoc_z(z): return vb.RHOC0 * vb.Ez(z)**2
def halo_deg(M, z, mode='moy'):
    rhb = 200 * rhoc_z(z)
    R = (3 * M * MS / (4 * np.pi * rhb))**(1 / 3)
    sig = np.sqrt(G * M * MS / R / 2)
    if mode == 'moy': rho = rhb
    else:
        c = 10**vb.logc_DM14(M, z)
        rho = rhb * c**2 / (3 * vb.mnfw(c) * (1 + c)**2)
    return rho / sig**3 / SSTAR
def Mdeg(z, mode='moy'):
    return 10**brentq(lambda lm: np.log(halo_deg(10**lm, z, mode)), 4, 20)

# ---------------- modeles de M_b
def Mc_of(z, fac=1.0, zre=6.0):
    if z <= zre: return fac * 6.5e9 / h * np.exp(-0.63 * z)
    return 1e6
def fgas(M200, z, fac=1.0, zre=6.0):
    """fraction (sur f_b) de gaz retenu, forme de Gnedin 2000"""
    return 1.0 / (1 + (2**(1 / 3) - 1) * Mc_of(z, fac, zre) / M200)**3

def Mstar(M200, z, halo_z):
    return vb.moster13_Ms(M200, z) if halo_z else vb.moster_Ms(M200)

def Mb_of(M200, z, model, halo_z=False):
    """model : 'a', 'b', 'b05', 'b2', 'b13' (b avec 1,3 M*), 'bz7' (reionisation a z=7 : variante), 'c'"""
    Ms = Mstar(M200, z, halo_z)
    if model == 'a': return 1.3 * Ms
    if model == 'c': return FB * M200
    fac = {'b': 1.0, 'b05': 0.5, 'b2': 2.0, 'b13': 1.0}[model]
    st = 1.3 * Ms if model == 'b13' else Ms
    return st + FB * M200 * fgas(M200, z, fac)

def eps(M200, z, model, Gam=1.5, halo_z=False):
    if halo_z:
        H = vb.NFW(M200, 10**vb.logc_DM14(M200, z), rhoc_z(z))
    else:
        H = vb.NFW(M200, 10**vb.logc_DM(M200))   # convention 839/841 : halo z=0, rho_c(0)
    Mb = Mb_of(M200, z, model, halo_z)
    Rsp = Rsp_of(H, z, Gam)
    Mph = M_loi(np.array([Rsp]), Mb)[0]; MN = H.M(np.array([Rsp]))[0]
    return Mph / (Mb * MS + MN) - 1, MN / (M200 * MS)

def ebar(z, model, Gam=1.5, Mmin=1e8, halo_z=False, degmode='moy', step=3):
    nu, dn = cs.ST(z)
    Mtop = Mdeg(z, degmode)
    m = (cs.Mg >= Mmin * (1 - 1e-9)) & (cs.Mg <= Mtop)
    idx = np.where(m)[0][::step]
    if idx[-1] != np.where(m)[0][-1]: idx = np.append(idx, np.where(m)[0][-1])
    lnM = cs.lnMg[idx]; M = cs.Mg[idx]
    e = np.empty(len(M)); F = np.empty(len(M))
    for i, Mi in enumerate(M): e[i], F[i] = eps(Mi, z, model, Gam, halo_z)
    w = dn[idx] * M * MS * F / (cs.Om * cs.rhoc0)
    return np.trapezoid(w * e, lnM), np.trapezoid(w, lnM)

def grow(zg, eg):
    zg = np.asarray(zg, float); eg = np.asarray(eg, float); zmax = zg[-1]
    def mu(a):
        z = 1 / a - 1
        return 1.0 if z > zmax else 1 + np.interp(z, zg, eg)
    def rhs(x, u):
        a = np.exp(x); d, dp = u
        return [dp, -(2 + cs.dlnH(a)) * dp + 1.5 * cs.Omega_m(a) * mu(a) * d]
    s = solve_ivp(rhs, [cs.xi, 0], [1e-3, 1e-3], rtol=1e-9, atol=1e-13, dense_output=True, max_step=0.01)
    o = {'s8r': s.y[0, -1] / cs.D1}
    for z in (0.3, 0.5):
        x = np.log(1 / (1 + z)); d, dp = s.sol(x); dl, dpl = cs.solL.sol(x)
        o[z] = dp / dpl
    return o
def ok(o): return abs(o['s8r'] - 1) <= 0.1 and abs(o[0.3] - 1) <= 0.1 and abs(o[0.5] - 1) <= 0.1
def C1(o): return abs(o['s8r'] - 1) <= 0.1
def C2(o): return abs(o[0.3] - 1) <= 0.1 and abs(o[0.5] - 1) <= 0.1

if __name__ == '__main__':
    P(f"f_b = {FB:.5f} ; h = {h} ; s*(3,4 eV) = {SSTAR:.4e}")
    P("M_c(z) [Msun] : " + "  ".join(f"z={z}: {Mc_of(z):.3e}" for z in (0, 0.5, 1, 2, 3, 5, 6, 6.01, 8, 10)))
    # controle continuite 841
    P(f"controle 841 : eps(a, 1e8, z=0) = {eps(1e8, 0, 'a')[0]:+.4f} (V/841 : -0,96) ; eps(a, 10^11,5) = {eps(10**11.5, 0, 'a')[0]:+.4f} (V/841 : +0,96)")
    e_, w_ = ebar(0.5, 'a'); P(f"controle 841 : ebar(a, z=0,5) = {e_:+.4f} (V/841 principal : -0,089)")

    MODS = ['a', 'b', 'b05', 'b2', 'b13', 'c']
    P("\n=== eps(M) a z = 0 (convention 839/841) ===")
    for lm in (8, 9, 10, 11, 12):
        M = 10**lm
        row = f"  logM={lm}: " + "  ".join(f"{md}: {eps(M, 0, md)[0]:+.3f}" for md in MODS)
        Ms = vb.moster_Ms(M); Mg = FB * M * fgas(M, 0)
        row += f" | M*={Ms:.2e} Mgaz(b)={Mg:.2e} f_gaz(b)={Mg/(Mg+Ms):.3f} M_b(b)/(f_b M200)={(Mg+Ms)/(FB*M):.3f}"
        row += f" | f_gaz(b05)={FB*M*fgas(M,0,0.5)/(FB*M*fgas(M,0,0.5)+Ms):.3f} f_gaz(b2)={FB*M*fgas(M,0,2)/(FB*M*fgas(M,0,2)+Ms):.3f}"
        P(row)
    P("eps(M) a z = 0, halo defini a z (Moster13(z), DM14(z), rho_c(z)) -- identique a z = 0 sauf c(DM14) :")
    for lm in (8, 9, 10, 11, 12):
        P(f"  logM={lm}: " + "  ".join(f"{md}: {eps(10**lm, 0, md, halo_z=True)[0]:+.3f}" for md in MODS))
    P("eps(M, z) modele b :")
    for z in (0.5, 1, 2, 3, 5, 6, 8, 10):
        P(f"  z={z}: " + "  ".join(f"logM={lm}: {eps(10**lm, z, 'b')[0]:+.3f}" for lm in (8, 9, 10, 11, 12)) + f"  (log M_deg = {np.log10(Mdeg(z)):.2f})")

    ZG = [0, 0.5, 1, 2, 3, 5, 6, 8, 10]
    LECT = [('(a) etoiles seules', dict(model='a')),
            ('(b) principal', dict(model='b')),
            ('(b) M_c(0) x 0,5', dict(model='b05')),
            ('(b) M_c(0) x 2', dict(model='b2')),
            ('(c) f_b M200', dict(model='c')),
            ('[hors] (b) avec 1,3 M*', dict(model='b13')),
            ('[hors] (b) Gam=0,5', dict(model='b', Gam=0.5)),
            ('[hors] (b) Gam=3', dict(model='b', Gam=3.0)),
            ('[hors] (b) Mmin=1e9', dict(model='b', Mmin=1e9)),
            ('[hors] (b) deg au bord', dict(model='b', degmode='bord')),
            ('[hors] (b) halo a z', dict(model='b', halo_z=True)),
            ('[hors] (a) halo a z', dict(model='a', halo_z=True)),
            ('[hors] (c) halo a z', dict(model='c', halo_z=True))]
    EB = {}
    P("\n=== ebar(z) ===")
    for lab, kw in LECT:
        r = [ebar(z, **kw) for z in ZG]
        EB[lab] = np.array([x[0] for x in r])
        P(f"  {lab:28s}: " + "  ".join(f"z={z}: {x[0]:+.4f}" for z, x in zip(ZG, r)) + "   | poids : " + " ".join(f"{x[1]:.3f}" for x in r))
    # ebar(b) evalue a z = 6+ (avant reionisation) pour la variante marche
    def eb_pre(z, model='b'):
        # M_c = 1e6 : force via zre < z
        global Mc_of
        old = Mc_of
        Mc_of = lambda zz, fac=1.0, zre=6.0: 1e6
        try: return ebar(z, model)[0]
        finally: Mc_of = old
    e6pre = eb_pre(6.0)
    P(f"  (b) a z=6 evalue avant reionisation (M_c = 1e6) : {e6pre:+.4f}")

    P("\n=== Croissance (mu = 1 + ebar(z), interpolation lineaire, mu = 1 au-dela de z = 10) ===")
    RES = {}
    runs = [(lab, ZG, EB[lab]) for lab, _ in LECT]
    zs = ZG[:7] + [6.0001] + ZG[7:]
    runs.append(('[hors] (b) marche a z=6', zs, np.concatenate([EB['(b) principal'][:7], [e6pre], EB['(b) principal'][7:]])))
    runs.append(('[hors] (b) mu=1 au-dela de z=6', ZG[:7] + [6.0001], np.concatenate([EB['(b) principal'][:7], [0.0]])))
    for lab, zg, eg in runs:
        o = grow(zg, eg); RES[lab] = o
        P(f"  {lab:32s}: s8/s8L = {o['s8r']:.4f} ({o['s8r']-1:+.3f}) ; fs8 z=0,3 : {o[0.3]:.4f} ({o[0.3]-1:+.3f}) ; z=0,5 : {o[0.5]:.4f} ({o[0.5]-1:+.3f}) ; C1 {'T' if C1(o) else 'V'} C2 {'T' if C2(o) else 'V'}")
    o = grow([0, 10], [0, 0]); P(f"  temoin ebar=0 : {o['s8r']:.6f} {o[0.3]:.6f} {o[0.5]:.6f}")

    b0, b1, b2 = (ok(RES[k]) for k in ('(b) principal', '(b) M_c(0) x 0,5', '(b) M_c(0) x 2'))
    verdict = 'G-NON' if not b0 else ('G-OUI' if (b1 and b2) else 'G-FRAGILE')
    P(f"\nVERDICT : {verdict}  (b principal {b0}, x0,5 {b1}, x2 {b2})")
    np.savez('calculs/842_baryons_petits_halos/V/res842.npz', ZG=ZG, **{k.replace(' ', '_'): v for k, v in EB.items()})
    open('calculs/842_baryons_petits_halos/V/run_principal.out', 'w').write('\n'.join(out) + '\n')
