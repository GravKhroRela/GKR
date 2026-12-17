"""Dossier 1198 / E: can a charge toll (delta_mu > 0 per unit charge mass in the polarised phase) dilute the excess h > p?

Q2: favourable volume motor -> delta_mu_max(rho_c) = (25.1 - 6.3) rhobar sigma*^2 / (rho_c - rhobar);
    dilution of a thermalised charge exp(-dmu/sigma^2), of a contact condensate drho = dmu/(4 pi G kappa).
Q2bis: collisionless charge; a constant offset inside the domain exerts no force; only orbits reaching the wall R_w
    can be affected. Upper bound: fraction of charge mass inside R with relative energy eps <= psi(R_w)
    (isotropic Eddington DF of the charge in the total potential). Units: kpc, km/s, Msun.
"""
import sys
import numpy as np
from scipy.integrate import cumulative_trapezoid

sys.path.insert(0, "/home/claude/gkr/dossier_1197/E")
import e1197 as H7  # noqa: E402

E5 = H7.E
G, A0 = H7.G, H7.A0
RHOBAR = H7.RHO_MEAN_C
SIG_STAR = 248.0
KAPPA = 0.1


def excess_table(m200):
    Hh = H7.halo(m200)
    r = np.logspace(-1, np.log10(3 * Hh["r200"]), 1500)
    b, h, rho = Hh["prof"](r)
    p = E5.pstar(b)
    vc2 = A0 * r * (b + h)
    sig2 = vc2 / 2
    ex = h > p
    dmu = (25.1 - 6.3) * RHOBAR * SIG_STAR ** 2 / np.maximum(rho - RHOBAR, 1e-30)
    dil_thermal = np.exp(-dmu / sig2)
    drho_cond = dmu / (4 * np.pi * G * KAPPA)
    return dict(H=Hh, r=r, b=b, h=h, p=p, rho=rho, ex=ex, dmu=dmu, dil=dil_thermal, need=p / h,
                drho=drho_cond)


def potential(Hh, rmax_fac=20.0, n=6000):
    r = np.logspace(-3, np.log10(rmax_fac * Hh["r200"]), n)
    b, h, rho = Hh["prof"](r)
    g = A0 * (b + h)  # (km/s)^2/kpc
    m_tot = g[-1] * r[-1] ** 2 / G
    # psi = -Phi, Phi(r) = -G M_tot / r_max - int_r^rmax g dr
    tail = np.concatenate([cumulative_trapezoid(g[::-1], r[::-1], initial=0.0)[::-1]])
    tail = -tail  # integral from r to rmax of g dr (positive)
    psi = G * m_tot / r[-1] + tail
    return r, psi, rho


def affected_fraction(Hh, Rw, Rlist):
    """Upper bound on the fraction of charge mass inside R that can reach the wall R_w (eps <= psi(R_w))."""
    r, psi, rho = potential(Hh)
    # rho as a function of psi (psi decreasing with r)
    order = np.argsort(psi)
    ps, rs = psi[order], rho[order]
    drdpsi = np.gradient(rs, ps)
    psi_w = np.interp(Rw, r, psi[::1]) if False else np.interp(np.log(Rw), np.log(r), psi)
    # I(eps) = 2 int_0^sqrt(eps) drho/dpsi(eps - t^2) dt
    eps_grid = np.linspace(0, psi.max(), 3000)[1:]

    def I_of(eps):
        t = np.linspace(0, np.sqrt(eps), 400)
        return 2 * np.trapezoid(np.interp(eps - t ** 2, ps, drdpsi), t)
    Ig = np.array([I_of(e) for e in eps_grid])
    pref = 4 * np.pi / (np.sqrt(8) * np.pi ** 2)

    def rho_part(psi_r, psi_cut):
        cut = min(psi_cut, psi_r)
        e = eps_grid[eps_grid < cut]
        Ie = Ig[eps_grid < cut]
        Icut = np.interp(cut, eps_grid, Ig)
        integ = np.trapezoid(Ie / np.sqrt(2 * (psi_r - e)), e) if len(e) > 1 else 0.0
        return pref * (Icut * np.sqrt(2 * max(psi_r - cut, 0.0)) + integ)

    rr = np.logspace(np.log10(0.02 * Hh["r500"]), np.log10(max(Rlist)), 160)
    psi_rr = np.interp(np.log(rr), np.log(r), psi)
    rho_all = np.array([rho_part(pr, pr) for pr in psi_rr])
    rho_aff = np.array([rho_part(pr, psi_w) for pr in psi_rr])
    rho_true = Hh["prof"](rr)[2]
    out = {}
    for R in Rlist:
        m = rr <= R
        w = 4 * np.pi * rr[m] ** 2
        out[R] = dict(frac_mass=np.trapezoid(rho_aff[m] * w, rr[m]) / np.trapezoid(rho_all[m] * w, rr[m]),
                      check=np.median(rho_all[m] / rho_true[m]))
    return out
