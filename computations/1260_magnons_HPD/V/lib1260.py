"""V1260 - modele D + piege de frequence Omega_T(r) (analogue de la frequence de Larmor locale du HPD).
Lagrangien de phase : chi f (thdot - Omega_T)^2/2 + eta h rho thdot ; a J = 0 et phase uniforme :
E_rot = (sqrt(zeta) I_h + I_T)^2 / I_f - I_T2,  I_T = int f T, I_T2 = int f T^2  (unites reduites,
Omega en sqrt(2 Pi0/chi)) ; frequence reduite w_r = (sqrt(zeta) I_h + I_T)/I_f ; gain local (w_r - T)^2."""
import sys; sys.dont_write_bytecode = True
sys.path.insert(0, "/home/claude/gkr/dossier_1255/V")
import numpy as np
from lib1255 import *


class TrapModel(Model):
    def __init__(self, *a, T=None, **k):
        super().__init__(*a, **k)
        self.Tn = np.zeros_like(self.x) if T is None else T

    def _rot(self, u, M):
        lam = lam_of_u(u)[0]
        A = self.U.A
        dM = np.diff(M); hn = self.h(lam); hc = 0.5 * (hn[1:] + hn[:-1])
        Ih = A * np.sum(dM * hc)
        fn = self.f(lam)
        If = np.sum(self.Vn * fn); IT = np.sum(self.Vn * fn * self.Tn); IT2 = np.sum(self.Vn * fn * self.Tn**2)
        sz = np.sqrt(self.zeta)
        wr = (sz * Ih + IT) / If
        return Ih, If, IT, IT2, wr

    def energy(self, u, M, parts=False):
        P = super().energy(u, M, parts=True)
        Ih, If, IT, IT2, wr = self._rot(u, M)
        Er = (np.sqrt(self.zeta) * Ih + IT)**2 / If - IT2
        E = P['E'] - P['Er'] + Er
        if not parts:
            return E
        P.update(E=E, Er=Er, wr=wr, p=(wr - self.Tn)**2, d=2 * np.sqrt(self.zeta) * wr, bf=wr / np.sqrt(self.zeta),
                 p0=wr**2)
        return P

    def grad(self, u, M, frozen=None):
        if frozen is None:
            Ih, If, IT, IT2, wr = self._rot(u, M)
            frozen = (2 * np.sqrt(self.zeta) * wr, (wr - self.Tn)**2)
        return super().grad(u, M, frozen)

    def grads_I(self, u, M):
        ghu, ghM, gfu, gfM = super().grads_I(u, M)
        Ih, If, IT, IT2, wr = self._rot(u, M)
        return ghu, ghM, gfu * (wr - self.Tn) / wr, gfM
