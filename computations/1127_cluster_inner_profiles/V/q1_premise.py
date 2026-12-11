"""Dossier 1127, verifier V, task 1: is the frozen cluster charge cold collisionless matter at >= 1 kpc?"""
import numpy as np

G = 6.674e-11; hbar = 1.0546e-34; c = 2.998e8; eV = 1.602e-19
Msun = 1.989e30; kpc = 3.0857e19; yr = 3.156e7
out = []
P = lambda s='': (print(s), out.append(s))

masses_eV = [2e-20, 1e-3, 6e-3, 1.2e-2, 1.8]          # article window 2e-20..1.8 eV; protocol >= 6e-3
rhos = [1e6, 3e7, 2e9]                                 # Msun/kpc^3: ~300 kpc, 10 kpc, 1 kpc (contracted)
sigma = 1.0e6                                          # m/s, cluster dispersion ~1000 km/s

P('## Quantum Jeans length lambda_J = 2 pi (hbar^2 / (16 pi G rho m^2))^(1/4)  [kpc]')
P('| m c^2 [eV] | ' + ' | '.join('rho=%.0e Msun/kpc^3' % r for r in rhos) + ' | de Broglie hbar/(m sigma), sigma=1000 km/s [kpc] |')
P('|---|' + '---|' * (len(rhos) + 1))
for m_eV in masses_eV:
    m = m_eV * eV / c ** 2
    lj = []
    for r in rhos:
        rho = r * Msun / kpc ** 3
        kJ = (16 * np.pi * G * rho * m ** 2 / hbar ** 2) ** 0.25
        lj.append(2 * np.pi / kJ / kpc)
    ldb = hbar / (m * sigma) / kpc
    P('| %.1e | ' % m_eV + ' | '.join('%.2e' % x for x in lj) + ' | %.2e |' % ldb)
P()

P('## Soliton core radius (Schive et al. 2014 core-halo relation, M_h = 1e15)')
for m_eV in masses_eV:
    rc = 1.6 * (m_eV / 1e-22) ** -1 * (1e15 / 1e9) ** (-1 / 3)
    P('- m = %.1e eV: r_sol ~ %.2e kpc' % (m_eV, rc))
P()

P('## Gravitational (wave-granule) relaxation time, Levkov et al. 2018: tau = b sqrt2 m^3 v^6 / (12 pi^3 G^2 rho^2 hbar^3 lnL), b=1')
for m_eV in masses_eV:
    m = m_eV * eV / c ** 2
    rho = 2e9 * Msun / kpc ** 3
    lnL = np.log(m * sigma * 10 * kpc / hbar)
    tau = np.sqrt(2) * m ** 3 * sigma ** 6 / (12 * np.pi ** 3 * G ** 2 * rho ** 2 * hbar ** 3 * max(lnL, 1))
    P('- m = %.1e eV: tau ~ %.1e yr (rho = 2e9 Msun/kpc^3)' % (m_eV, tau / yr))
P()

P('## Phase-space occupation n lambda_dB^3 (classical-field validity), rho = 3e7 Msun/kpc^3, sigma = 1000 km/s')
for m_eV in masses_eV:
    m = m_eV * eV / c ** 2
    n = 3e7 * Msun / kpc ** 3 / m
    lam = 2 * np.pi * hbar / (m * sigma)
    P('- m = %.1e eV: n lambda^3 ~ %.1e' % (m_eV, n * lam ** 3))
P()

P('## Contact coupling g = 4 pi G kappa lambda^3 m^2: with lambda = 0 in a non-polarisable core, g = 0 exactly.')
P('   For a residual lambda (e.g. a thin wall or a polarised BCG domain), g scales as lambda^3; s-wave a = G kappa lambda^3 m^3 / hbar^2.')
with open('out_q1.txt', 'w') as f:
    f.write('\n'.join(out) + '\n')
