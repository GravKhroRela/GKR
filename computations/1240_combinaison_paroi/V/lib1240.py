"""Dossier 1240 - verifier V. Helpers.

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2/kpc^3.
Re-uses constants and the track-C shooting of 1237 (lib1237 -> lib1229/1230/1234).
New here:
  * own re-implementation of the 1106 satellite-in-host stability problem (joint vector rotor cost, P1),
    with the stiffness as a parameter (k = K_u/K_u,v27), w = r u substitution, Legendre expansion in cos(theta);
  * isolated (free-rotor) Hardy threshold of a truncated satellite.
Quadratic form (energy x 4 pi G / pi^2), u_s = 0 on the sphere R:
    joint (host displaced, Lambda = 1):  4 G K |grad u|^2 + (1/4) U1'(q_h) (q_s cos th - q_h) u^2
    free rotors (host untouched):        2 G K |grad u|^2 - (1/4) sig*^2 4 pi G rho_s u^2
s_crit = factor on the gain needed to destabilise u_s = 0  (> 1: dust is the global minimum / stable).
s_crit is linear in K, so k_min = 1 / s_crit(k = 1).
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq
from lib1237 import (G, FOURPIG, A0, SIGS, PI0, KU, q_law, U1, V, dV, NFW, RHOCRIT0, h, Hernquist,
                     mw_law_profile, shoot_K, domain_terms, ell_of_K, vinf_of_K, m_of)


def dU1(p):
    """U1'(p) = p + V'(p)"""
    return np.asarray(p, float) + dV(p)


def s_crit(qh, qs_of_r, rho_of_r, R, k=1.0, mode='joint', N=600, L=14):
    """largest-eigenvalue form; returns the stability factor s_crit."""
    h_ = R / N
    r = np.arange(1, N) * h_                # interior nodes, w(0) = w(R) = 0
    n = len(r)
    Kc = (4 * G * k * KU / np.pi) if mode == 'joint' else (2 * G * k * KU / np.pi)
    main = 2 * np.ones(n) / h_
    off = -np.ones(n - 1) / h_
    T = sp.diags([main, off, off], [0, 1, -1])
    Mh = sp.diags(h_ * np.ones(n))
    ang = [2.0 / (2 * l + 1) for l in range(L)]
    S = sp.block_diag([Kc * ang[l] * (T + l * (l + 1) * sp.diags(h_ / r**2)) for l in range(L)]).tocsr()
    if mode == 'joint':
        A = -dU1(qh) * qh / 4 * np.ones(n)
        B = dU1(qh) * qs_of_r(r) / 4
    else:
        A = -SIGS**2 * FOURPIG * rho_of_r(r) / 4
        B = np.zeros(n)
    Vb = sp.block_diag([ang[l] * sp.diags(A * h_) for l in range(L)]).tolil()
    if np.any(B != 0):
        Bm = sp.diags(B * h_).tocsr()
        Vb = Vb.tocsr()
        rows = []
        for l in range(L - 1):
            m = 2.0 * (l + 1) / ((2 * l + 1) * (2 * l + 3))
            blk = sp.lil_matrix((n * L, n * L))
            blk[l * n:(l + 1) * n, (l + 1) * n:(l + 2) * n] = m * Bm
            blk[(l + 1) * n:(l + 2) * n, l * n:(l + 1) * n] = m * Bm
            rows.append(blk.tocsr())
        for b in rows:
            Vb = Vb + b
    Vb = sp.csc_matrix(Vb)
    mu = spla.eigsh(-Vb, k=1, M=S.tocsc(), which='LA', return_eigenvectors=False)[0]
    return np.inf if mu <= 0 else 1.0 / mu


# ---------------- satellite models ----------------
class IsoSat:
    """cored isothermal charge (V^2 r^2/(r^2+rc^2) enclosed-mass law), optional Hernquist baryons removed from q_s"""
    def __init__(self, Vs, rc, Mb=0.0, ab=1.0):
        self.Vs, self.rc, self.Mb, self.ab = Vs, rc, Mb, ab
    def Mtot(self, r):
        return self.Vs**2 * r**3 / (r**2 + self.rc**2) / G
    def qs(self, r):
        q = self.Vs**2 * r / (r**2 + self.rc**2) - G * self.Mb / (r + self.ab)**2
        return np.maximum(q, 0.0)
    def rho(self, r):
        return self.Vs**2 * (r**2 + 3 * self.rc**2) / (r**2 + self.rc**2)**2 / FOURPIG


class HernSat:
    """Hernquist total mass M, scale a; charge = total - Hernquist baryons (Mb, ab)"""
    def __init__(self, M, a, Mb=0.0, ab=1.0):
        self.M, self.a, self.Mb, self.ab = M, a, Mb, ab
    def Mtot(self, r):
        return self.M * r**2 / (r + self.a)**2
    def qs(self, r):
        q = G * (self.Mtot(r) - self.Mb * r**2 / (r + self.ab)**2) / r**2
        return np.maximum(q, 0.0)
    def rho(self, r):
        return (self.M - self.Mb) * self.a / (2 * np.pi * r * (r + self.a)**3)


def jacobi(sat, D, Vh):
    """r_J^3 = G M_s(<r_J) D^2 / (2 Vh^2)  (host with flat rotation curve at D)"""
    f = lambda r: r**3 - G * sat.Mtot(r) * D**2 / (2 * Vh**2)
    return brentq(f, 1e-3, 10 * D)


def hern_a_from_V(M, Vc, r):
    """scale a such that the Hernquist circular speed at r equals Vc"""
    return np.sqrt(G * M * r) / Vc - r
