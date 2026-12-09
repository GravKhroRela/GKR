"""T2 (V, dossier 1094): linear growth of DM perturbations with mean-field pressure
c_s^2 = 4 pi G kappa rho_c (non-relativistic), capped at c^2/3.
Units: Mpc, km/s. kappa in Mpc^2, k comoving in 1/Mpc.
Equation in N = ln a:
  d'' + (2 + dlnH/dN) d' = 1.5*Om_c(a)*d_c [+ 1.5*Om_b(a)*d_b] - (c_s^2 k^2 / (a^2 H^2)) d_c
Baryon options:
  'smooth'  : baryons never cluster (source = Om_c only)
  'follow'  : baryons follow DM (source = Om_m * d_c)
  'decouple': baryons smooth before z_dec=1100, then pressureless second fluid with d_b(z_dec)=0
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

c = 299792.458
h = 0.674
H0 = 100 * h
Oc = 0.12 / h**2
Ob = 0.022 / h**2
Om = Oc + Ob
Or = 4.18e-5 / h**2          # photons + 3.046 massless nu
OL = 1 - Om - Or
CAP = 1.0 / 3.0             # relativistic cap on c_s^2 / c^2 (radiation-like phase)
KPC2 = 1e-6                  # 1 kpc^2 in Mpc^2
z_eq = Om / Or - 1


def E2(a):
    return Or / a**4 + Om / a**3 + OL


def dlnH(a):
    return 0.5 * (-4 * Or / a**4 - 3 * Om / a**3) / E2(a)


def cs2(a, kappa):
    """sound speed^2 in (km/s)^2, NR formula capped at c^2/3"""
    # 4 pi G rho_c = 1.5 H0^2 Oc a^-3
    v = 1.5 * H0**2 * Oc / a**3 * kappa
    return np.minimum(v, CAP * c**2)


def rhs(N, y, k, kappa, mode, a_dec):
    a = np.exp(N)
    e2 = E2(a)
    oc = Oc / a**3 / e2
    ob = Ob / a**3 / e2
    fric = 2 + dlnH(a)
    press = cs2(a, kappa) * k**2 / (a**2 * H0**2 * e2)
    dc, dcp, db, dbp = y
    if mode == 'smooth':
        src = 1.5 * oc * dc
        dbpp = 0.0
    elif mode == 'follow':
        src = 1.5 * (oc + ob) * dc
        dbpp = 0.0
    else:  # decouple
        if a < a_dec:
            src = 1.5 * oc * dc
            dbpp = 0.0
            dbp = 0.0
        else:
            src = 1.5 * (oc * dc + ob * db)
            dbpp = -fric * dbp + 1.5 * (oc * dc + ob * db)
    dcpp = -fric * dcp + src - press * dc
    return [dcp, dcpp, dbp, dbpp]


def grow(k, kappa, z_i=1e6, z_f=0.0, mode='decouple', ic='meszaros', z_dec=1100.):
    a_i = 1 / (1 + z_i)
    a_f = 1 / (1 + z_f)
    a_dec = 1 / (1 + z_dec)
    # horizon entry a_hk: k = a H  (radiation era approx)
    a_hk = H0 * np.sqrt(Or) / (k * c)
    if ic == 'meszaros':
        d0, dp0 = np.log(max(a_i / a_hk, np.e)), 1.0
    else:
        d0, dp0 = 1.0, 0.0
    Ns = [np.log(a_i)]
    if mode == 'decouple' and a_dec > a_i:
        Ns.append(np.log(a_dec))
    Ns.append(np.log(a_f))
    y = [d0, dp0, 0.0, 0.0]
    for N0, N1 in zip(Ns[:-1], Ns[1:]):
        sol = solve_ivp(rhs, (N0, N1), y, args=(k, kappa, mode, a_dec),
                        method='DOP853', rtol=1e-8, atol=1e-12)
        y = sol.y[:, -1]
    dc, db = y[0], y[2]
    if mode == 'smooth':
        dm = (Oc * dc) / Om
    elif mode == 'follow':
        dm = dc
    else:
        dm = (Oc * dc + Ob * db) / Om
    return dc, dm


def T2(k, kappa, **kw):
    dc0, dm0 = grow(k, 0.0, **kw)
    dc, dm = grow(k, kappa, **kw)
    return (dm / dm0)**2


def khalf(kappa, kmin=0.01, kmax=3000., **kw):
    f = lambda lk: T2(10**lk, kappa, **kw) - 0.5
    lks = np.linspace(np.log10(kmin), np.log10(kmax), 40)
    vals = [f(l) for l in lks]
    for i in range(len(lks) - 1):
        if vals[i] > 0 and vals[i + 1] <= 0:
            return 10**brentq(f, lks[i], lks[i + 1], xtol=1e-4)
    return np.nan


def viel_khalf(m_keV, Owdm=Oc, hh=h):
    nu = 1.12
    alpha = 0.049 * m_keV**-1.11 * (Owdm / 0.25)**0.11 * (hh / 0.7)**1.22  # Mpc/h
    x = 2**(nu / 10) - 1
    return x**(1 / (2 * nu)) / alpha   # h/Mpc


if __name__ == '__main__':
    print(f"Oc={Oc:.4f} Ob={Ob:.4f} Or={Or:.3e} z_eq={z_eq:.0f}")
    for mk in [3.3, 5.3]:
        print(f"Viel05 WDM m={mk} keV: k1/2 = {viel_khalf(mk):.2f} h/Mpc = {viel_khalf(mk)*h:.2f} 1/Mpc")
    # sanity: no-pressure equality
    print("CDM self-check T2(k=10,kappa=0) =", T2(10., 0.))
    # scan kappa
    kL = 40 * h   # 1/Mpc
    print(f"\nLy-a target k1/2 >= 40 h/Mpc = {kL:.2f} /Mpc")
    print("kappa[kpc^2]  k1/2(z=0,decouple)[h/Mpc]  T2(kL) z=0  | k1/2 z=5 | k1/2 follow | k1/2 smooth | k1/2 ic=still | k1/2 z_i=1e5")
    res = []
    for kap_kpc2 in [1e-1, 1e-2, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6]:
        kap = kap_kpc2 * KPC2
        kh = khalf(kap)
        kh5 = khalf(kap, z_f=5.)
        khf = khalf(kap, mode='follow')
        khs = khalf(kap, mode='smooth')
        khi = khalf(kap, ic='still')
        khz = khalf(kap, z_i=1e5)
        t = T2(kL, kap)
        res.append((kap_kpc2, kh))
        print(f"{kap_kpc2:9.1e}  {kh/h:10.3f}  {t:10.3e} | {kh5/h:8.3f} | {khf/h:8.3f} | {khs/h:8.3f} | {khi/h:8.3f} | {khz/h:8.3f}")
    # solve kappa_max for k1/2 = 40 h/Mpc
    g = lambda lkap: khalf(10**lkap * KPC2) / h - 40.
    lk = brentq(g, -7, -2, xtol=1e-3)
    print(f"\nkappa_max (k1/2=40 h/Mpc, z=0, decouple) = {10**lk:.3e} kpc^2  -> sqrt = {np.sqrt(10**lk)*1e3:.2f} pc")
    g5 = lambda lkap: khalf(10**lkap * KPC2, z_f=5.) / h - 40.
    lk5 = brentq(g5, -7, -2, xtol=1e-3)
    print(f"kappa_max (z=5) = {10**lk5:.3e} kpc^2")
    # scaling check k1/2 * sqrt(kappa)
    for kap_kpc2, kh in res:
        print(f"  kappa={kap_kpc2:.0e}: k1/2*sqrt(kappa) = {kh*np.sqrt(kap_kpc2*KPC2):.3e}")
    # relativistic onset z_nr where NR cs^2 = c^2/3, and Delta N_eff estimate
    for kap_kpc2 in [1e-1, 10**lk]:
        kap = kap_kpc2 * KPC2
        a_nr = (1.5 * H0**2 * Oc * kap * 3 / c**2)**(1 / 3)
        frac = Oc * a_nr**-3 / (Or * a_nr**-4)  # rho_psi/rho_r at a_nr
        dNeff = frac * (1 + 3.046 * 0.2271) / 0.2271
        print(f"kappa={kap_kpc2:.2e} kpc^2: z_nr={1/a_nr-1:.3e}, rho_psi/rho_r(z_nr)={frac:.3e}, DeltaNeff~{dNeff:.3f}")
