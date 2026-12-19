"""1240 / V - Q2: orders of magnitude for conserved activity written in the action (track C, local form).

Lagrangian density per label (1234 / 1227 notation), theta = pi u, lam = sin^2(theta/2):
   L = 2 s_B lam phi_dot  +  (K_u/2 pi^2 c^2)(theta_dot^2 + sin^2 theta phi_dot^2)  -  (K_u/2 pi^2)(grad theta)^2 - ...
Noether density of phi -> phi + a:  q = 2 s_B lam + (K_u/pi^2 c^2) sin^2(theta) phi_dot.
(a) Berry part must dominate (otherwise the charge lives only in the wall and does not measure a volume):
    eps_KG = K_u mu / (4 pi^2 c^2 s_B^2) << 1   <=>   s_B >> s_hold = sqrt(K_u mu)/(2 pi c).
(b) Hamiltonian birth from lam = 0 with D = -e'(0) > 0:  I m'' + s_B J m' - (D/2) m = 0, I = K_u/(pi^2 c^2)
    -> growth iff s_B^2 < 2 I D  => eps_KG > mu/(8 D).  (checked by the eigenvalues below)
(c) 'Activity = label' at one hbar of phi-charge per quantum of charge: activity volume per quantum hbar/(2 s_B).
(d) Catalysis Gamma_t ~ rho_0^n by unlabelled charge: exponent needed so that leakage at the wall is slower than birth.
Run: python3 -I v2_action.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1240/V')
import numpy as np
from lib1240 import PI0, KU, SIGS, ell_of_K
HBAR, C, EV, MSUN, KPC = 1.054571817e-34, 2.99792458e8, 1.602176634e-19, 1.98847e30, 3.0856775814913673e19
PI0_SI = 3.45e-15
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

P('=== (a) Berry term must dominate the Noether density ===')
for k in (1.0, 0.2, 0.12):
    K = k * 4e29
    ell = np.sqrt(K / PI0_SI)
    for muf in (0.7, 0.84):
        mu = muf * PI0_SI
        s_hold = np.sqrt(K * mu) / (2 * np.pi * C)
        P('  k=%.2f ell=%.0f kpc mu=%.2f Pi0: s_hold = %.2e J s/m^3 = hbar x %.2e m^-3 ; Pi0 ell/c = %.2e ;'
          ' with s_B = 10 s_hold: omega = mu/2s_B = %.2e /s, 2pi/omega = %.2e yr, omega ell/c = %.3f'
          % (k, ell / KPC, muf, s_hold, s_hold / HBAR, PI0_SI * ell / C, mu / (20 * s_hold),
             2 * np.pi / (mu / (20 * s_hold)) / 3.156e7, mu / (20 * s_hold) * ell / C))

P('\n=== (b) Hamiltonian birth vs Berry-dominated holding ===')
# numerical check of the growth criterion on the 2x2 linear system
for sB2_over_2ID in (0.5, 0.99, 1.01, 2.0):
    I, D = 1.0, 1.0
    sB = np.sqrt(sB2_over_2ID * 2 * I * D)
    # state (m, p): m' = v ; I v' = -sB J v + (D/2) m
    Jm = np.array([[0, -1], [1, 0]])
    A = np.block([[np.zeros((2, 2)), np.eye(2)], [D / 2 / I * np.eye(2), -sB / I * Jm]])
    P('  s_B^2/(2 I D) = %.2f : max Re(eigenvalue) = %+.4f' % (sB2_over_2ID, np.linalg.eigvals(A).real.max()))
P('  => birth by instability needs eps_KG > mu/(8D): for eps_KG < 0.01 the birth site needs D > 12.5 mu ~ 10 Pi0,'
  ' i.e. sig*^2 rho > ~11 Pi0 (rho > 11 rho_nais ~ 280 rhobar): possible only deep in the charge.')
P('  but with an exact U(1) the instability conserves Q (= 0 from lam = 0): the KG part carries -Q ; no net domain'
  ' without a U(1)-breaking channel (Gamma_t) [1234].')

P('\n=== (c) activity tied to the label at one hbar per quantum ===')
N_MW = 1.21e12
for k, Qneed in ((0.2, 3.4e8), (0.12, 2.5e8)):
    K = k * 4e29
    nstar_need = N_MW / Qneed                     # Msun/kpc^3
    for m_eV in (6e-3, 1.2e-2, 1.0, 4.5):
        m = m_eV * EV / C**2
        mu = 0.84 * PI0_SI
        s_min = 10 * np.sqrt(K * mu) / (2 * np.pi * C)   # Berry-dominated (eps_KG ~ 1e-2)
        vq = HBAR / (2 * s_min)                          # m^3 of activity per quantum (upper bound)
        nstar = m / vq / (MSUN / KPC**3)                 # Msun/kpc^3 (lower bound)
        P('  k=%.2f m=%.3g eV: activity per quantum <= %.2e m^3 -> n_* >= %.2e Msun/kpc^3 ; need %.2e ;'
          ' Q(labels)/Q_need <= %.1e' % (k, m_eV, vq, nstar, nstar_need, nstar_need / nstar))
    P('  needed exchange rate n_* = N/Q = %.2e Msun/kpc^3 = %.2f rho_nais ; energy per mass mu/n_* = %.2e (km/s)^2'
      ' = %.2f sig*^2' % (nstar_need, nstar_need / (PI0 / SIGS**2), 0.84 * PI0 / nstar_need, 0.84 * PI0 / nstar_need / SIGS**2))

P('\n=== (d) catalysis by unlabelled charge, Gamma_t ~ rho_0^n ===')
P('  births where rho_0 >= rho_b ~ 25 rhobar (far) ; the wall sits in unlabelled dust rho_w ; leak/birth rate ratio (rho_w/rho_b)^n')
for rw in (1.0, 5.0, 10.0, 20.0):
    P('  rho_w = %4.1f rhobar : n >= %5.1f (ratio 1e2) ; %5.1f (1e3) ; %5.1f (1e4)'
      % (rw, *(np.log(R) / np.log(25.0 / rw) for R in (1e2, 1e3, 1e4))))
open('/home/claude/gkr/dossier_1240/V/v2_action_out.txt', 'w').write('\n'.join(out) + '\n')
