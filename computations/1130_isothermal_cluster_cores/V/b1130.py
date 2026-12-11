"""Dossier 1130, Part B (verifier V): degeneracy, collisions."""
import numpy as np

H = 6.62607015e-34        # J s
MSUN = 1.98892e30         # kg
KPC = 3.0857e19           # m
EVC2 = 1.78266192e-36     # kg
G_SI = 6.674e-11
GYR = 3.156e16            # s
ZETA32 = 2.612
tH = 13.8 * GYR
rho_cgs = MSUN * 1e3 / (KPC * 1e2) ** 3   # Msun/kpc^3 -> g/cm^3


def D(rho, sig, m):
    """n lambda_T^3, rho in Msun/kpc^3, sig (1D) km/s, m in eV."""
    r = rho * MSUN / KPC ** 3
    mk = m * EVC2
    return r * H ** 3 / ((2 * np.pi) ** 1.5 * mk ** 4 * (sig * 1e3) ** 3)


def m_crit(rho, sig):
    """m [eV] above which D < 2.612."""
    r = rho * MSUN / KPC ** 3
    return (r * H ** 3 / ((2 * np.pi) ** 1.5 * (sig * 1e3) ** 3 * ZETA32)) ** 0.25 / EVC2


def sig_over_m(m, lam=1.0):
    return 1.48e15 * m ** 5 * lam ** 6       # cm^2/g


def coll(rho, sig, m, lam=1.0, rcore=15.0):
    rc = rho * rho_cgs
    vrel = 4 / np.sqrt(np.pi) * sig * 1e5        # cm/s
    s = sig_over_m(m, lam)
    if s == 0:
        return dict(t=np.inf, N=0.0, mfp=np.inf, Kn=np.inf, tcond=np.inf)
    gam = rc * s * vrel                          # 1/s
    mfp = 1 / (rc * s) / (KPC * 1e2)             # kpc
    Hj = np.sqrt((sig * 1e3) ** 2 / (4 * np.pi * G_SI * rho * MSUN / KPC ** 3)) / KPC   # kpc
    # short-mfp conduction: chi ~ (1/3) mfp v ; t_cond ~ rcore^2 / chi
    chi = mfp * KPC * sig * 1e3 / 3              # m^2/s
    tcond = (rcore * KPC) ** 2 / chi
    return dict(t=1 / gam, N=gam * tH, mfp=mfp, Kn=mfp / Hj, tcond=tcond, Hj=Hj)


if __name__ == '__main__':
    out = []
    P = out.append
    P('# B1 degeneracy D = n lambda_T^3 ; m_crit: D = 2.612')
    sites = [('cluster core', 1e7, 300), ('cluster core', 1e7, 450), ('cluster core', 1e8, 300),
             ('cluster core', 1e8, 450), ('cluster core (iso solution rho0 ~ 1.4e8, s=500)', 1.4e8, 500),
             ('cluster core (iso solution rho0 ~ 6e8, s=300)', 6e8, 300),
             ('MW corotation, sigma/V=0.7', 9e6, 150), ('MW corotation, sigma/V=0.12 (bound)', 9e6, 26),
             ('dwarf centre', 1e8, 10), ('dwarf centre', 1e8, 20), ('dwarf mean', 1e7, 10)]
    ms = [2e-20, 1e-3, 6e-3, 1e-2, 0.3, 1.8]
    P('| site | rho [Msun/kpc^3] | sigma [km/s] | m_crit [eV] | ' + ' | '.join('D(m=%g)' % m for m in ms) + ' |')
    for name, rho, s in sites:
        P('| %s | %.1e | %g | %.3g | ' % (name, rho, s, m_crit(rho, s)) + ' | '.join('%.2g' % D(rho, s, m) for m in ms) + ' |')
    P('')
    P('# B2 collisions, sigma/m = 1.48e15 (m/eV)^5 lam^6 cm^2/g ; v_rel = 4 sigma/sqrt(pi); t_H = 13.8 Gyr; r_core = 15 kpc')
    P('| m [eV] | lambda | rho | sigma | sigma/m [cm2/g] | t_coll [yr] | N_coll(t_H) | mfp [kpc] | Jeans length [kpc] | Kn | t_cond(15 kpc) [Gyr] |')
    for m in (6e-3, 1e-2, 1.8):
        for lam in (1.0, 0.0):
            for rho, s in ((1e7, 450), (1e8, 300), (1e8, 450), (1e9, 400)):
                c = coll(rho, s, m, lam)
                if lam == 0:
                    P('| %g | 0 | %.0e | %g | 0 | inf | 0 | inf | - | inf | inf |' % (m, rho, s))
                    break
                P('| %g | %g | %.0e | %g | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g | %.3g |' % (
                    m, lam, rho, s, sig_over_m(m, lam), c['t'] / 3.156e7, c['N'], c['mfp'], c['Hj'], c['Kn'], c['tcond'] / GYR))
    P('')
    P('# lambda needed for given sigma/m (cm^2/g): lam = (target/1.48e15/m^5)^(1/6)')
    for m in (6e-3, 1e-2, 1.8):
        P('m=%g: sigma/m(lam=1)=%.3g ; lam for 1 cm2/g = %.3g ; lam for 0.1 cm2/g = %.3g ; lam for N_coll=1 (rho=1e8,s=400) = %.3g' % (
            m, sig_over_m(m), (1 / 1.48e15 / m ** 5) ** (1 / 6), (0.1 / 1.48e15 / m ** 5) ** (1 / 6),
            (1 / coll(1e8, 400, m)['N']) ** (1 / 6)))
    P('')
    # gravitational (wave) relaxation, Hui et al. 2017 scaling (from memory): t ~ 1e10 yr (m/1e-22)^3 (v/100)^2 (r/5 kpc)^4
    for m in (2e-20, 1e-3):
        t = 1e10 * (m / 1e-22) ** 3 * (400 / 100) ** 2 * (15 / 5) ** 4
        P('wave-granule relaxation, m=%g eV, v=400 km/s, r=15 kpc: t ~ %.2g yr' % (m, t))
    open('out_b1130.txt', 'w').write('\n'.join(out) + '\n')
    print('\n'.join(out))
