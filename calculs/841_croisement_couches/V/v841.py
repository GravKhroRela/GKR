"""V-841 : regle 'rang 3 + degenerescence'. Ecrit par V, aucun E/ lu.
Reutilise : zones833.npz (V/833), v839 (Rsp_of, eps_of_M, M_loi ; V/839), v837cos (BBKS, ST, croissance ; V/837-839), vbase (V/832-834)."""
import sys
sys.path.insert(0, 'calculs/839_splashback/V')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import vbase as vb
import v837cos as cs
from v839 import Rsp_of, eps_of_M, R200m_of, Om_z
from v838 import M_loi
import v839
from scipy.optimize import brentq as _bq
def _R200m_large(H, z):
    rm = 200 * vb.OMM * vb.RHOC0 * (1 + z)**3
    f = lambda r: H.M(np.array([r]))[0] - 4 * np.pi / 3 * rm * r**3
    return _bq(f, 1e-4 * H.R200, 10 * H.R200, rtol=1e-12)
v839.R200m_of = _R200m_large   # seul changement : intervalle de recherche elargi (halos a z eleve)

HB = 1.054571817e-34; G = 6.674e-11; EV = 1.602176634e-19; C = 2.998e8; A0 = 1.132e-10
Z32 = 2.612; MS = vb.MS; KPC = 3.0857e19; MPC = 1e3 * KPC
M_EV = 3.4
m_kg = M_EV * EV / C**2
SSTAR = Z32 * m_kg**4 / ((2 * np.pi)**1.5 * HB**3)

def sstar(meV):
    mk = meV * EV / C**2
    return Z32 * mk**4 / ((2 * np.pi)**1.5 * HB**3)

out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

P(f"m = {M_EV} eV = {m_kg:.4e} kg ; s*(m) = 2,612 m^4/((2pi)^1,5 hbar^3) = {SSTAR:.4e} SI")
P(f"  controle : n lam^3 a rho/sig^3 = s* : {(1e-21/m_kg)*(np.sqrt(2*np.pi)*HB/(m_kg*1e5))**3 * SSTAR/(1e-21/1e15):.4f} (attendu 2,612)")
for mm in (3.2, 3.33, 3.42, 4.67): P(f"  variante m = {mm} eV : s* = {sstar(mm):.3e}")

# ======================= PARTIE B : zones de 832
Z = np.load('calculs/833_critere_epoque/V/zones833.npz')
def zone(n): return {k.split('__')[1]: Z[k] for k in Z.files if k.startswith(n + '__')}
A1, A2, P1, P2, P3, P4 = [zone(n) for n in ['A1', 'A2', 'P1', 'P2', 'P3', 'P4']]

def rs3(rho, sig):
    return np.where(sig > 0, rho / np.where(sig > 0, sig, 1.0)**3, np.inf)

P("\n=== PARTIE B ===")
for mm in (M_EV, 3.2, 4.67):
    s = sstar(mm)
    f1 = np.mean(rs3(A1['rho_c'], A1['sigma_c']) >= s); f1t = np.mean(rs3(A1['rho_c'], A1['sigma_tot']) >= s)
    P(f"[m = {mm} eV, s* = {s:.3e}] SPARC (3391) : frac degeneree = {f1:.5f} (sigma potentiel total : {f1t:.5f}) ; min (rho/s3)/s* = {rs3(A1['rho_c'],A1['sigma_c']).min()/s:.2f}")

def kids(Gam):
    R = A2['r']; n = len(R) // 4; ins = np.zeros(len(R), bool); sigx = np.empty(len(R)); info = []
    for k, lm in enumerate([9.4, 10.45, 10.7, 10.9]):
        sl = slice(k * n, (k + 1) * n)
        M200 = vb.moster_M200(10**lm); H = vb.NFW(M200, 10**vb.logc_DM(M200))
        Rsp = Rsp_of(H, 0.22, Gam); ins[sl] = R[sl] < Rsp; sigx[sl] = H.sigma(R[sl])
        info.append((round(H.R200 / KPC), round(Rsp / KPC)))
    return ins, sigx, info

for Gam in (1.5, 0.5, 3.0):
    ins, sigx, info = kids(Gam)
    a = rs3(A2['rho_c'], A2['sigma_c']); b = rs3(A2['rho_c'], sigx)
    P(f"KiDS Gam={Gam} (R200,R_sp kpc {info}) : r<R_sp {ins.sum()}/60, r>R_sp {(~ins).sum()}/60")
    for mm in (M_EV, 3.2, 4.67):
        s = sstar(mm)
        P(f"   m={mm}: r<R_sp frac degeneree conv.832 = {np.mean(a[ins]>=s):.3f} ; Jeans prolonge = {np.mean(b[ins]>=s):.3f} ; r<=R200 seul = {np.mean(a[ins & (A2['sigma_c']>0)]>=s):.3f}"
          f" ; (info) r>R_sp Jeans prolonge degeneres = {np.mean(b[~ins]>=s):.3f}")
    if Gam == 1.5:
        o = np.argsort(b[ins]); P("   r<R_sp, 5 plus petits (rho/s3)/s* (Jeans prolonge) :", np.round(b[ins][o[:5]] / SSTAR, 3),
                                   " r [kpc] :", np.round(A2['r'][ins][o[:5]] / KPC))
P(f"P1 univers lineaire : {len(P1['z'])} points, sigma = 0 partout : {np.all(P1['sigma_c']==0)} -> rang 0, fige (100 %)")
P(f"P2 Lyman-alpha (points 832) : {len(P2['z'])} points ; z = {np.unique(P2['z'])}")
for mm in (M_EV,):
    s = sstar(mm)
    for nm, Zd in (('P3 X-COP', P3), ('P4 groupes', P4)):
        r = rs3(Zd['rho_c'], Zd['sigma_c']); rd = Zd['rho_c_der'] / np.maximum(Zd['rho_c_der'], 1e-300) * Zd['sig3_der'] if False else Zd['sig3_der']
        P(f"{nm} ({len(r)}) m={mm}: frac NON degeneree = {np.mean(r < s):.3f} (max (rho/s3)/s* = {r.max()/s:.3f}) ; variante rho_c derive : {np.mean(rd < s):.3f} (max {rd.max()/s:.3f})")
    for mm2 in (3.2, 4.67):
        s2 = sstar(mm2)
        P(f"   m={mm2}: X-COP non deg {np.mean(rs3(P3['rho_c'],P3['sigma_c'])<s2):.3f} ; groupes non deg {np.mean(rs3(P4['rho_c'],P4['sigma_c'])<s2):.3f}")

# ---- halos : critere de degenerescence d'un halo
def rhoc_z(z): return vb.RHOC0 * vb.Ez(z)**2
def halo_deg(M, z, mode='moy', s=SSTAR):
    """(rho/sigma^3)/s* pour un halo M200c(z) ; sigma = v_c(R200)/sqrt2"""
    rhb = 200 * rhoc_z(z) if mode != 'moy0' else 200 * vb.RHOC0
    R = (3 * M * MS / (4 * np.pi * rhb))**(1 / 3)
    sig = np.sqrt(G * M * MS / R / 2)
    if mode in ('moy', 'moy0'): rho = rhb
    else:
        c = 10**vb.logc_DM14(M, z); x = c
        rho = rhb * c**2 / (3 * vb.mnfw(c) * (1 + c)**2) if mode == 'bord' else rhb * c**3 / (3 * vb.mnfw(c)) / 4  # 'rs' : rho(r_s)
    return rho / sig**3 / s

def Mdeg(z, mode='moy', s=SSTAR):
    f = lambda lm: np.log(halo_deg(10**lm, z, mode, s))
    return 10**brentq(f, 4, 20)

P("\n--- M_deg(z) : masse ou le halo cesse d'etre degenere (sigma = v_c(R200)/sqrt2) ---")
for z in (0, 0.5, 1, 2, 3, 4, 5):
    P(f"  z = {z}: log M_deg moy(200rho_c(z)) = {np.log10(Mdeg(z)):.3f} ; bord rho_NFW(R200) = {np.log10(Mdeg(z,'bord')):.3f} ; rho(r_s) = {np.log10(Mdeg(z,'rs')):.3f} ; halo sur rho_c(0) = {np.log10(Mdeg(z,'moy0')):.3f}")

P("\n--- Foret Lyman-alpha : fraction de masse en halos (Sheth-Tormen, BBKS, sigma8 = 0,811) ---")
for z in (2, 2.5, 3, 3.5, 4, 4.5, 5):
    nu, dn = cs.ST(z); w = dn * cs.Mg * MS / (cs.Om * cs.rhoc0)
    row = f"  z = {z}:"
    for Mmin in (1e8, 1e9):
        m = cs.Mg >= Mmin; fh = np.trapezoid(w[m], cs.lnMg[m])
        for mode in ('moy', 'bord'):
            md = Mdeg(z, mode); md_ = m & (cs.Mg <= md)
            fd = np.trapezoid(w[md_], cs.lnMg[md_]) / fh
            nn = np.trapezoid(dn[md_], cs.lnMg[md_]) / np.trapezoid(dn[m], cs.lnMg[m])
            row += f" | Mmin={Mmin:.0e} f_halos={fh:.4f} deg[{mode}] masse {fd:.5f} nombre {nn:.6f}"
        row += f" -> rang<=2 fige : {1-np.trapezoid(w[cs.Mg>=Mmin], cs.lnMg[cs.Mg>=Mmin]):.4f}"
    P(row)
P(f"  controle : fraction totale effondree ST (>1e6) z=2 : {cs.fcoll_tot(2):.4f} ; z=5 : {cs.fcoll_tot(5):.4f}")

# ======================= PARTIE C : croissance
P("\n=== PARTIE C ===")
def eps_z(M200, z, Gam=1.5, Mbmode='839'):
    """variante : halo defini a z (Moster 2013(z), DM14(z), rho_c(z))"""
    c = 10**vb.logc_DM14(M200, z); H = vb.NFW(M200, c, rhoc_z(z))
    Mb = 1.3 * vb.moster13_Ms(M200, z) if Mbmode == '839' else (cs.Ob / cs.Om) * M200
    Rsp = Rsp_of(H, z, Gam)
    Mph = M_loi(np.array([Rsp]), Mb)[0]; MN = H.M(np.array([Rsp]))[0]
    return Mph / (Mb * MS + MN) - 1, MN / (M200 * MS)

def eps_839_fb(M200, z, Gam=1.5):
    c = 10**vb.logc_DM(M200); H = vb.NFW(M200, c); Mb = (cs.Ob / cs.Om) * M200
    Rsp = Rsp_of(H, z, Gam); Mph = M_loi(np.array([Rsp]), Mb)[0]; MN = H.M(np.array([Rsp]))[0]
    return Mph / (Mb * MS + MN) - 1, MN / (M200 * MS)

def ebar(z, Gam=1.5, Mmin=1e8, degmode='moy', var='839', Mmax=None, step=3):
    nu, dn = cs.ST(z)
    Mtop = Mdeg(z, degmode) if Mmax is None else Mmax
    m = (cs.Mg >= Mmin * (1 - 1e-9)) & (cs.Mg <= Mtop)
    idx = np.where(m)[0][::step]
    if idx[-1] != np.where(m)[0][-1]: idx = np.append(idx, np.where(m)[0][-1])
    lnM = cs.lnMg[idx]; M = cs.Mg[idx]
    e = np.empty(len(M)); F = np.empty(len(M))
    for i, Mi in enumerate(M):
        if var == '839': e[i], F[i], _ = eps_of_M(Mi, z, Gam)
        elif var == 'z': e[i], F[i] = eps_z(Mi, z, Gam)
        elif var == 'fb': e[i], F[i] = eps_839_fb(Mi, z, Gam)
    w = dn[idx] * M * MS * F / (cs.Om * cs.rhoc0)
    return np.trapezoid(w * e, lnM), np.trapezoid(w, lnM), M, e, F

ZG = [0, 0.5, 1, 2, 3, 5]
P("eps(M, z), principal (convention 839 : Moster z=0, DM, rho_c(0) ; Mb = 1,3 M* ; Gam = 1,5)")
for z in ZG:
    P(f"  z={z}: " + "  ".join(f"logM={lm}: {eps_of_M(10**lm, z, 1.5)[0]:+.3f}" for lm in (8, 9, 10, 10.5, 11, 11.5, 12, 12.5, 13)))
P("eps(M, z), variante halo a z (Moster 2013(z), DM14(z), rho_c(z))")
for z in ZG:
    P(f"  z={z}: " + "  ".join(f"logM={lm}: {eps_z(10**lm, z)[0]:+.3f}" for lm in (8, 9, 10, 10.5, 11, 11.5, 12, 12.5, 13)))

EB = {}
VARS = [('principal', dict()), ('Mmin=1e9', dict(Mmin=1e9)), ('Gam=0,5', dict(Gam=0.5)), ('Gam=3', dict(Gam=3.0)),
        ('deg bord', dict(degmode='bord')), ('halo a z', dict(var='z')), ('Mb=f_b M200', dict(var='fb')),
        ('sans coupure deg (Mmax=1e15)', dict(Mmax=1e15))]
for lab, kw in VARS:
    row = []
    for z in ZG:
        eb, ws, *_ = ebar(z, **kw); row.append((eb, ws))
    EB[lab] = np.array([r[0] for r in row])
    P(f"ebar(z) [{lab}] : " + "  ".join(f"z={z}: {r[0]:+.4f} (poids {r[1]:.3f}, <eps> {r[0]/r[1]:+.3f})" for z, r in zip(ZG, row)))
# z supplementaires pour la variante 'au-dela de 5'
ext = [7, 10, 15]
EBext = np.array([ebar(z)[0] for z in ext])
P("ebar principal a z = 7, 10, 15 : " + ", ".join(f"{x:+.4f}" for x in EBext))
# grille fine principal
ZF = [0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 4, 5]
EBF = np.array([ebar(z)[0] for z in ZF])
P("ebar principal grille fine : " + ", ".join(f"z={z}: {x:+.4f}" for z, x in zip(ZF, EBF)))

def grow(zg, eg, zcut=None, hold=False):
    zg = np.asarray(zg, float); eg = np.asarray(eg, float); zmax = zg[-1]
    def mu(a):
        z = 1 / a - 1
        if z > zmax:
            return 1 + eg[-1] if (hold and (zcut is None or z <= zcut)) else 1.0
        return 1 + np.interp(z, zg, eg)
    def rhs(x, u):
        a = np.exp(x); d, dp = u
        return [dp, -(2 + cs.dlnH(a)) * dp + 1.5 * cs.Omega_m(a) * mu(a) * d]
    s = solve_ivp(rhs, [cs.xi, 0], [1e-3, 1e-3], rtol=1e-9, atol=1e-13, dense_output=True, max_step=0.01)
    o = {'s8r': s.y[0, -1] / cs.D1}
    for z in (0.3, 0.5):
        x = np.log(1 / (1 + z)); d, dp = s.sol(x); dl, dpl = cs.solL.sol(x)
        o[z] = dp / dpl
    return o

def crit(o): return abs(o['s8r'] - 1) <= 0.1 and abs(o[0.3] - 1) <= 0.1 and abs(o[0.5] - 1) <= 0.1

P("\nCroissance, mu(z) = 1 + ebar(z) (interpolation lineaire en z ; mu = 1 au-dela de z = 5 sauf mention)")
runs = [('principal', ZG, EB['principal'], {})]
for lab, _ in VARS[1:]: runs.append((lab, ZG, EB[lab], {}))
runs += [('principal, grille fine', ZF, EBF, {}),
         ('principal, ebar(5) maintenu jusqu a z=10', ZG, EB['principal'], dict(hold=True, zcut=10)),
         ('principal, prolonge z=7,10,15', ZG + ext, np.concatenate([EB['principal'], EBext]), {}),
         ('principal, seulement z<=1 (mu=1 au-dela)', [0, 0.5, 1, 1.0001], np.concatenate([EB['principal'][:3], [0]]), {})]
RES = {}
for lab, zg, eg, kw in runs:
    o = grow(zg, eg, **kw); RES[lab] = o
    P(f"  {lab:45s}: s8/s8L = {o['s8r']:.4f} ({o['s8r']-1:+.3f}) ; fs8 z=0,3 : {o[0.3]:.4f} ({o[0.3]-1:+.3f}) ; z=0,5 : {o[0.5]:.4f} ({o[0.5]-1:+.3f}) ; C {'TENU' if crit(o) else 'VIOLE'}")
# temoin
o = grow([0, 5], [0, 0]); P(f"  temoin ebar=0 : s8r = {o['s8r']:.6f}, fs8 {o[0.3]:.6f} {o[0.5]:.6f}")
np.savez('calculs/841_croisement_couches/V/C_res.npz', ZG=ZG, **{k.replace(' ', '_'): v for k, v in EB.items()})

# ======================= PARTIE D : naines
P("\n=== PARTIE D ===")
import csv
rows = [r for r in open('donnees/donnees_astro/dsph_822.csv') if not r.startswith('#')]
hdr = rows[0].strip().split(','); data = [dict(zip(hdr, r.strip().split(','))) for r in rows[1:] if r.strip()]
P("colonnes :", hdr)
for d in data:
    sig = float(d['sigma_kms']) * 1e3; b = float(d['b_pc']) * 3.0857e16; Ms = float(d['Mstar_1e6']) * 1e6
    rho150 = float(d['rho150']) * 1e7 * MS / KPC**3; gam = float(d['gamma'])
    rhob = rho150 * (float(d['b_pc']) / 150)**(-gam)
    # Wolf 2010 : M(r_1/2 = 4/3 b) = 4 sigma^2 b / G (b projete) ; densite moyenne
    r12 = 4 / 3 * b; Mw = 4 * sig**2 * b / G; rhow = Mw / (4 * np.pi / 3 * r12**3)
    sig_pred = (4 / 81 * G * Ms * MS * A0)**0.25
    sig_pred2 = (4 / 81 * G * 2 * Ms * MS * A0)**0.25
    gN = G * Ms * MS / 2 / r12**2
    P(f"  {d['nom']:10s} sig_obs={sig/1e3:5.1f} b={d['b_pc']:>4s}pc M*={Ms:.2e} | deg: rho150/s3/s*={rho150/sig**3/SSTAR:.2e} rho(b)/s3/s*={rhob/sig**3/SSTAR:.2e} "
      f"rhoWolf/s3/s*={rhow/sig**3/SSTAR:.2e} | sig_pred(M*)={sig_pred/1e3:5.2f} (Y*x2: {sig_pred2/1e3:5.2f}) km/s, obs/pred={sig/sig_pred:.2f} | gN(r1/2)/a0={gN/A0:.3f}")

open('calculs/841_croisement_couches/V/run_principal.out', 'w').write('\n'.join(out) + '\n')
