"""Dossier 1264 - V. Bibliotheque commune : profil D froid (1255, lecture seule), loi de la v27,
normalisation du spin des halos de galaxies (Bullock et al. 2001), profils de moment specifique.
Convention de signe : c(r) = acceleration centrifuge radiale (vers l'exterieur) ;
equilibre de la charge (v27 l. 385, note sec. 11 et sec. 60) : V'(q) = g_b - c  (moyenne spherique, cohesion negligee).
"""
import sys
import numpy as np
sys.path.insert(0, '/home/claude/gkr/dossier_1255/V')
import lib1255 as L  # lecture seule

G, KPC, MSUN, A0, HBAR, EV, C = L.G, L.KPC, L.MSUN, L.A0, L.HBAR, L.EV, L.C_LIGHT
GYR = 1e3 * L.MYR
U = L.Units(1.0)
MB = L.MB
RB = L.RB_KPC * KPC
H0 = 67.4e3 / (1e3 * KPC)
RHOC = 3 * H0**2 / (8 * np.pi * G)
OM_M = 0.315

_d = np.load('/home/claude/gkr/dossier_1255/V/prof_D.npz')
x_D = _d['x']
r_D = x_D * U.L                                  # m
Mc_D = _d['M'] * A0 * U.L**2 / G                 # masse cumulee de la charge (kg) : M(<r) = q r^2 / G
MC = Mc_D[-1]
iedge = np.argmax(Mc_D >= MC * (1 - 1e-12))
R_EDGE = r_D[iedge]


def gb(r):
    return G * MB * r / (r**2 + RB**2)**1.5


def vp(q):
    return A0 * L.vp(q / A0)


def vpp(q):
    return L.vpp(q / A0)


def qlaw(g):
    """q tel que V'(q) = g (branche algebrique, cohesion negligee)"""
    g = np.atleast_1d(np.asarray(g, float))
    out = np.zeros_like(g)
    ok = g > 0
    out[ok] = A0 * L.w_law(g[ok] / A0)
    return out


def Iz_profile():
    dM = np.diff(Mc_D)
    rm = 0.5 * (r_D[1:] + r_D[:-1])
    return (2 / 3) * np.sum(rm**2 * dM)


def virial(delta_crit):
    Mt = MC + MB
    R = (3 * Mt / (4 * np.pi * delta_crit * RHOC))**(1 / 3)
    V = np.sqrt(G * Mt / R)
    return Mt, R, V


def jbar(lam, delta_crit=200.0):
    """moment specifique moyen sqrt(2) lambda' V R (meme j pour charge et baryons)"""
    Mt, R, V = virial(delta_crit)
    return np.sqrt(2) * lam * V * R


ETA_JSTAR = 7.7928e66  # J* (1262, recontrole) ; recalcule dans v1


# ---------- profils de moment ----------
def rho_D():
    """densite de la charge D sur les noeuds (kg/m^3)"""
    dM = np.gradient(Mc_D, r_D)
    rr = np.where(r_D > 0, r_D, r_D[1])
    rho = dM / (4 * np.pi * rr**2)
    rho[r_D > R_EDGE] = 0.0
    return np.maximum(rho, 0.0)


def cyl_mass(rgrid, rho, varpi):
    """masse dans le cylindre de rayon varpi pour une sphere de densite rho(r)"""
    # M_cyl(w) = M_tot - int_{r>w} rho 4 pi r^2 sqrt(1 - w^2/r^2) dr
    out = np.empty_like(varpi)
    dr = np.gradient(rgrid)
    shell = rho * 4 * np.pi * rgrid**2 * dr
    Mt = shell.sum()
    for k, w in enumerate(varpi):
        m = rgrid > w
        out[k] = Mt - np.sum(shell[m] * np.sqrt(1 - (w / rgrid[m])**2))
    return out, Mt


def bullock_jofm(f, mu, jtot_spec):
    """inverse du profil universel M(<j)/M = mu j/(j0+j) ; normalise a <j> = jtot_spec
    <j>/j_max = 1 - mu[1 - (mu-1) ln(mu/(mu-1))]"""
    b = 1 - mu * (1 - (mu - 1) * np.log(mu / (mu - 1)))
    jmax = jtot_spec / b
    j0 = jmax * (mu - 1)
    return j0 * f / (mu - f)
