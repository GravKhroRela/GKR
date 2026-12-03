"""Dossier 817 -- verificateur V. Base commune : constantes du protocole, loi a deux niveaux,
Delta P_pol fermee, critere de paroi GKR-0 (c_self = 1), halos NFW, Dutton-Maccio, Moster,
balayage de tenue (couverture, R_eq). Ecrit par V seul (E non lu)."""
import numpy as np

G = 6.674e-11
MSUN = 1.989e30
KPC = 3.0857e19
PC = KPC / 1e3
MPC = KPC * 1e3
A0 = 1.132e-10
B = 6 * A0
W0P = 3.625e-14
H0 = 67.4e3 / MPC
h = 0.674
RHOC = 3 * H0**2 / (8 * np.pi * G)
OMC, OMM, FB = 0.264, 0.315, 0.157


def sigma_w(lw_pc):
    return 16.0 / 3.0 * W0P * lw_pc * PC


# ---------------- loi (formes stables) ----------------
def _s(y):
    return np.sqrt(1 + 9 * y * y)


def Dy(y):
    """D(y) = y(sqrt(1+9y^2) - 3y), ecrite y/(s + 3y)"""
    return y / (_s(y) + 3 * y)


def gN_y(y):
    """g_N = 2B(y - D) ; y - D = y[3y - 9y^2/(s+1)]"""
    s = _s(y)
    return 2 * B * y * (3 * y - 9 * y * y / (s + 1))


def y_of_gN(gn):
    gn = np.atleast_1d(np.asarray(gn, float))
    lo = np.full(gn.shape, np.log(1e-18)); hi = np.full(gn.shape, np.log(1e14))
    lg = np.log(gn)
    for _ in range(110):
        mid = 0.5 * (lo + hi)
        f = np.log(gN_y(np.exp(mid))) - lg
        hi = np.where(f > 0, mid, hi)
        lo = np.where(f > 0, lo, mid)
    return np.exp(0.5 * (lo + hi))


def dP_y(y):
    """Delta P_pol = 2B^2[((1+9y^2)^{3/2}-1)/27 - y^3 - D^2/2], reecrite sans compensation"""
    s = _s(y)
    return 2 * B**2 * (y**3 * (3 * s - 1) + y**4 * (3 * (2 * s + 1) / (2 * (s + 1)**2) - 9))


def dP_raw(y):
    """forme du protocole, telle quelle (controle)"""
    return 2 * B**2 * (((1 + 9 * y * y)**1.5 - 1) / 27 - y**3 - Dy(y)**2 / 2)


def law(gb):
    """renvoie (Delta P_pol, g_D, g) pour g_b (m/s^2)"""
    y = y_of_gN(gb)
    return dP_y(y), B * Dy(y), B * (2 * y - Dy(y))


def g_law(gb):
    return law(gb)[2]


def RM(Mb_msun):
    return np.sqrt(G * Mb_msun * MSUN / A0)


# ---------------- critere GKR-0 ----------------
def f_crit(R, gb, pc, lw_pc):
    """f(R) = [dP - g_b p_c]/4piG - 2 sigma_w/R si p_c <= g_D ; -inf sinon (Pa)"""
    dP, gD, _ = law(gb)
    f = (dP - gb * pc) / (4 * np.pi * G) - 2 * sigma_w(lw_pc) / R
    return np.where(pc <= gD, f, -np.inf), dP, gD


# ---------------- halos ----------------
def mnfw(x):
    return np.log1p(x) - x / (1 + x)


def logc_DM(M200):
    """Dutton & Maccio 2014, z = 0, 200 rho_c, h = 0,674"""
    return 0.905 - 0.101 * np.log10(M200 * h / 1e12)


def R200_of(M200):
    return (3 * M200 * MSUN / (4 * np.pi * 200 * RHOC))**(1 / 3)


def Mnfw_enc(R, M200, c):
    """masse NFW (kg) dans R (m)"""
    return M200 * MSUN * mnfw(c * R / R200_of(M200)) / mnfw(c)


def Mc_halo(R, M200, c, delta=1.0, frac=1.0):
    """condensat : frac x NFW jusqu'a 3 R200, puis masse a 3 R200 + fond delta Omega_c rho_crit (kg)"""
    R200 = R200_of(M200); Rt = 3 * R200
    Mh = frac * Mnfw_enc(np.minimum(R, Rt), M200, c)
    fond = np.where(R > Rt, 4 * np.pi / 3 * (R**3 - Rt**3) * delta * OMC * RHOC, 0.0)
    return Mh + fond


def moster_Mstar(M):
    M1 = 10**11.590; N = 0.0351; b = 1.376; gm = 0.608
    x = M / M1
    return 2 * N * M / (x**(-b) + x**gm)


def moster_M200(Ms):
    lo, hi = 8.0, 22.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if moster_Mstar(10**mid) < Ms:
            lo = mid
        else:
            hi = mid
    return 10**(0.5 * (lo + hi))


# ---------------- balayage de tenue ----------------
def tenue(gb_fun, Mc_fun, Rmin, Rmax, lw_pc, npt=4000):
    """f sur [Rmin ; Rmax] (grille log de npt points).
    Renvoie dict : couvert, R1 (premier R qui tient), R_eq (fin du premier intervalle continu f > 0,
    raffinee par bissection), cap (f > 0 jusqu'a Rmax), fmax, Ropt, et la cause de l'echec."""
    R = np.geomspace(Rmin, Rmax, npt)
    gb = gb_fun(R); pc = G * Mc_fun(R) / R**2
    f, dP, gD = f_crit(R, gb, pc, lw_pc)
    ok = f > 0
    out = dict(couvert=bool(ok.any()), R1=np.nan, R_eq=0.0, cap=False)
    # diagnostics : marge = p_lim / p_c, p_lim = min(g_D, (dP - 8piG sigma/R)/g_b)
    Q = dP - 8 * np.pi * G * sigma_w(lw_pc) / R
    plim = np.minimum(gD, np.where(Q > 0, Q / gb, 0.0))
    m = plim / pc
    k = int(np.argmax(m))
    out.update(marge_max=float(m[k]), Ropt=float(R[k]),
               n_gD=int((pc > gD).sum()), n_f=int(((pc <= gD) & ~ok).sum()), npt=npt,
               pc_gD_min=float(np.min(pc / gD)), pc_gc_min=float(np.min(pc / (dP / gb))))
    if not ok.any():
        return out
    i1 = int(np.argmax(ok))
    out['R1'] = float(R[i1])
    rest = np.where(~ok[i1:])[0]
    if len(rest) == 0:
        out['R_eq'] = float(R[-1]); out['cap'] = True
        return out
    j = i1 + int(rest[0])
    a, b = np.log(R[j - 1]), np.log(R[j])
    for _ in range(60):
        mid = 0.5 * (a + b); r = np.array([np.exp(mid)])
        fm = f_crit(r, gb_fun(r), G * Mc_fun(r) / r**2, lw_pc)[0][0]
        if fm > 0:
            a = mid
        else:
            b = mid
    out['R_eq'] = float(np.exp(a))
    return out
