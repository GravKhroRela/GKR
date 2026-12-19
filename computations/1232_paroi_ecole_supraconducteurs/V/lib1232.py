"""Dossier 1232 - verifier V. Helpers (own code; constants and wall family re-used from lib1229/lib1230).

Units: kpc, km/s, Msun. Energy densities in Msun (km/s)^2/kpc^3 ; stiffness K in Msun (km/s)^2/kpc.
PI0 = (P/2) lam_kh 9 H0^2/c^2 = 3.45e-15 J/m^3 = 5.10e7 in these units.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1230/V')
sys.path.insert(0, '/home/claude/gkr/dossier_1229/V')
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq
from lib1230 import (G, FOURPIG, A0, SIGS, C_KMS, PI0, KU, MW, REX, N_MW, V, dV, U1, q_law, d2V,
                     charge_equilibrium, step_fields, wall_balance, V_inf, KPC_M, MSUN)

KAPPA = 0.1                                   # rotor cohesion, kpc^2 (article, [A])
B_ROT = 6 * A0                                # rotor scale B = 6 a0
EPS_L = B_ROT**2 / FOURPIG                    # vacuum energy B^2/4piG (article identification)
KAPPA_1173 = (2 / 27) * SIGS**2 * V_inf()**2 / A0**2


def K_coh(lam, q, kappa=KAPPA):
    """effective state-field stiffness from the cohesion term (kappa/2) 4piG lam |D X|^2 with X = lam P_c,
    |P_c| = q/4piG, keeping only the |P_c|^2 |grad lam|^2 piece and (grad lam)^2 = pi^2 lam(1-lam) (grad u)^2:
        K_eff (grad u)^2 / 2 = kappa lam q^2 (grad lam)^2 / 8piG  ->  K_eff = pi^2 kappa lam^2 (1-lam) q^2 / 4piG"""
    return np.pi**2 * kappa * lam**2 * (1 - lam) * q**2 / FOURPIG


def U1_star(g):
    """co-energy max_p [p g - U1(p)] (energy the vacuum can supply at field g), vectorised"""
    g = np.atleast_1d(np.asarray(g, float))
    out = np.zeros_like(g)
    for i, gi in enumerate(g):
        if gi <= 0:
            continue
        p = brentq(lambda p: p + dV(p) - gi, 0.0, A0 * (1 - 1e-14), xtol=1e-12)
        out[i] = p * gi - U1(p)
    return out


def wall_profile(r0, w, N=N_MW, bar=MW, npts=60000):
    """same construction as lib1230.wall_balance, but returns the radial arrays.
    lam = 1 for r < r0, C^2 step to 0 over [r0, r0+w]; cold labelled charge in exact equilibrium up to N."""
    rmax = r0 + w + 3000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, npts),
                                  np.geomspace(r0 + w + 5, rmax, 3000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2)
    rho[i_c:] = 0
    gb = bar.gb(r)
    return dict(r=r, lam=lam, u=u, up=up, upp=upp, lamu=lamu, lamp=lamp, q=q, rho=rho, gb=gb, M=M, rc=r[i_c])


def required_gain(P):
    """local extra gain J(r) that would make lam(r) stationary (lib1230 convention, Pi(lam) = Pi0 lam/(1+lam) of v27)"""
    lam, q, rho, up, upp, lamu, r = P['lam'], P['q'], P['rho'], P['up'], P['upp'], P['lamu'], P['r']
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(q) + (1 - lam) * q**2) / FOURPIG
    dPi = PI0 / (1 + lam)**2
    J = np.where(mid, dPi - SIGS**2 * rho + Pq - KU * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    return J, Pq
