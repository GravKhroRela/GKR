"""Dossier 1250 - verifier V. Helpers for the 'trapped labelled charge' question.

Everything physical is imported (not copied) from the earlier V libraries:
  lib1229 (constants, rotor potential V, U1, law), lib1230 (MW baryons, trial wall family, charge equilibrium),
  lib1237 (ell(K)), lib1249 (generalised balance, shooting with an arbitrary charge profile, objects).
Units: kpc, km/s, Msun ; energy densities in Msun (km/s)^2/kpc^3 (PI0 = 5.10e7 in these units).
"""
import sys
for p in ('/home/claude/gkr/dossier_1249/V', '/home/claude/gkr/dossier_1237/V', '/home/claude/gkr/dossier_1234/V',
          '/home/claude/gkr/dossier_1232/V', '/home/claude/gkr/dossier_1230/V', '/home/claude/gkr/dossier_1229/V'):
    if p not in sys.path:
        sys.path.append(p)
import numpy as np
from scipy.integrate import simpson
from lib1229 import (G, FOURPIG, A0, A0_SI, SIGS, PI0, KU, q_law, U1, V, dV, Ez, Pi0, KPC_M, MSUN, G_SI, UNIT_P,
                     RHOCRIT0)
from lib1230 import Hernquist, MW, REX, N_MW, step_fields, charge_equilibrium
from lib1237 import ell_of_K
from lib1249 import galaxy, law_profile, shoot_g, ZERO, Gain, wall_balance_g, dPi

RHO_NAIS = PI0 / SIGS**2           # Msun/kpc^3
MSUN_KPC3_SI = MSUN / KPC_M**3     # kg/m^3 per Msun/kpc^3


def area_radius(N):
    """loi d'aire: 4piG|P_c| <= a0 and Gauss  =>  R >= sqrt(G N / a0)  (kpc)"""
    return np.sqrt(G * N / A0)


def path_terms(r0, w, N=N_MW, bar=MW, K=KU):
    """Trial wall (lam = 1 to r0, C^2 step of width w) with the labelled inventory N held fixed and the charge in
    exact static equilibrium (lib1230.charge_equilibrium, which includes the latent-heat force sig*^2|lam'|).
    Returns, in units of PI0:
      L   = int sig*^2 rho |lam'| dr      (latent-heat push on the charge sitting in the wall: the protocol's mechanism)
      Jc  = int rho (V'(q) - g_b) dr      (over-support: the pressure that the trapped charge exerts on the wall)
      C   = uncompensated own-field constraint (inward), B = 2K int u'^2/r (Laplace, inward)
      F   = Pi0/2 + B + C - Jc             (net inward pressure; v27 'Bilan complet')
      FJ  = int (-lam') J dr               (independent local evaluation; must equal F)
    plus the charge edge r_c, the own field at the charge edge q(r_c)/a0, and V_c/V_law at 100 and 150 kpc."""
    rmax = r0 + w + 4000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 40000),
                                  np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    gb = bar.gb(r)
    B = simpson(2 * K * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG
    Jc = simpson(rho * (dV(q) - gb), x=r)
    L = simpson(SIGS**2 * rho * np.abs(lamp), x=r)
    F = PI0 / 2 + B + C - Jc
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(q) + (1 - lam) * q**2) / FOURPIG
    J = np.where(mid, dPi(lam) - SIGS**2 * rho + Pq - K * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    FJ = simpson(-lamp * J, x=r)
    # pieces of FJ (each int(-lam') x dr): penalty, field, gradient, latent
    fP = simpson(-lamp * np.where(mid, dPi(lam), 0), x=r)
    fQ = simpson(-lamp * np.where(mid, Pq, 0), x=r)
    fK = simpson(-lamp * np.where(mid, -K * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0), x=r)
    Mb = bar.Mb * r**2 / (r + bar.ab)**2
    Vc = np.sqrt(G * (M + Mb) / r)
    return dict(r0=r0, w=w, Rh=r0 + w / 2, rc=r[i_c], qmax=q[i_c] / A0, L=L / PI0, Jc=Jc / PI0, C=C / PI0,
                B=B / PI0, F=F / PI0, FJ=FJ / PI0, fP=fP / PI0, fQ=fQ / PI0, fK=fK / PI0,
                r=r, Vc=Vc, lam=lam, rho=rho, q=q)
