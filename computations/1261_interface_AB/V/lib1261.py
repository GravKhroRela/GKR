"""V1261 - modele D + terme de paroi dependant du champ : E_s = c B int g(lam) w^2 x^2 dx  (reduit),
soit (c/C) g(lam) q^2 en physique (C = 4 pi G), g(0) = g(1) = 0 -> phases pures, loi, Newton hors domaine et fond inchanges.
Aussi terme de volume (bulk) g = -lam pour comparaison.  Lecture seule de dossier_1255."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *
import lib_dipole as LD

G_FUNCS = {
    'wall': (lambda l: l * (1 - l), lambda l: 1 - 2 * l, lambda l: -2 + 0 * l),
    'wall2': (lambda l: l**2 * (1 - l)**2, lambda l: 2 * l * (1 - l) * (1 - 2 * l), lambda l: 2 - 12 * l + 12 * l**2),
    'bulk': (lambda l: -l, lambda l: -1 + 0 * l, lambda l: 0 * l),
}


class ModelS(Model):
    def __init__(self, *a, cS=0.0, gname='wall', **k):
        super().__init__(*a, **k)
        self.cS = cS
        self.g, self.gp, self.gpp = G_FUNCS[gname]

    def energy(self, u, M, parts=False):
        P = super().energy(u, M, parts=True)
        lam, lu, luu, w = self.fields(u, M)
        Es = self.cS * self.U.B * np.sum(self.Vn * self.g(lam) * w**2)
        P['E'] += Es; P['Es'] = Es
        return P if parts else P['E']

    def grad(self, u, M, frozen=None):
        gu, gM = super().grad(u, M, frozen)
        lam, lu, luu, w = self.fields(u, M)
        cB = self.cS * self.U.B
        gu = gu + cB * self.Vn * self.gp(lam) * w**2 * lu
        gM = gM + cB * self.Vn * self.g(lam) * 2 * w * self.xi2
        return gu, gM


def R_extra(Pr, cS, gname, n=400001, xmax=6.0):
    """contribution du terme a la courbure R de la note (deplacement xi_note, matiere figee)"""
    g, gp, gpp = G_FUNCS[gname]
    B = Pr.m.U.B
    x = np.linspace(1e-4, xmax, n)
    u1 = Pr.us(x, 1); lam, lu, _ = lam_of_u(Pr.us(x)); lp = lu * u1
    w = np.minimum(Pr.wfield(x), 0.99); X = LD.xi_note(x)
    N = np.trapezoid(x**2 * u1**2 * X**2, x)
    return np.trapezoid(x**2 * (2 * B * w * lp / x) * (2 * cS * gp(lam) * w) * X**2, x) / N


def H1_min(Pr, cS, gname):
    """min H_1 (matiere figee, champ propre fixe) avec le terme ajoute (V2 += cB w^2 (g' lam_uu + g'' lam_u^2))"""
    from scipy.linalg import eigh
    g, gp, gpp = G_FUNCS[gname]
    KU, KP, Mm, Mf, Dm, V2 = Pr.l1_ops()
    m = Pr.m; idx = np.arange(1, m.N)
    lam, lu, luu, w = Pr.lam, Pr.lu, Pr.luu, Pr.w
    dV2 = cS * m.U.B * w**2 * (gp(lam) * luu + gpp(lam) * lu**2)
    K = KU + np.diag(m.Vn[idx] * dV2[idx])
    ev = eigh(K, Mm, eigvals_only=True, subset_by_index=[0, 1])
    return ev, K, Mm
