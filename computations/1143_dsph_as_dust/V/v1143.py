"""Dossier 1143, verifier V.
Satellite dSphs as cold collisionless dust: inherited NFW halo (pre-infall M200 of Read+2019),
Dutton-Maccio 2014 concentration, tidal truncation at pericentre (Pace+2022), Jeans dispersions,
and the energy budget for coring Fornax.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

G = 4.30091e-6  # kpc (km/s)^2 / Msun
h = 0.7
H0 = 100 * h / 1000.0  # km/s/kpc
rho_crit0 = 3 * H0**2 / (8 * np.pi * G)  # Msun/kpc^3
Om, OL = 0.3, 0.7
KPC_KM = 3.0857e16
MSUN_G = 1.989e33
ERG_PER_MSUN_KMS2 = MSUN_G * 1e10  # 1 Msun (km/s)^2 in erg

DATA = '/home/claude/depot_gkr/data/astro/'


def read_csv(path):
    rows = []
    hdr = None
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        parts = line.strip().split(',')
        if hdr is None:
            hdr = parts
            continue
        d = {}
        for k, v in zip(hdr, parts):
            try:
                d[k] = float(v)
            except ValueError:
                d[k] = v
        rows.append(d)
    return rows


read = {r['name']: r for r in read_csv(DATA + 'read2019_table1.csv')}
lvdb = {r['nom']: r for r in read_csv(DATA + 'dsph_847.csv')}
alias = {'UMi': 'UrsaMinor', 'Draco': 'Draco', 'Sculptor': 'Sculptor', 'Sextans': 'Sextans',
         'LeoI': 'LeoI', 'LeoII': 'LeoII', 'Carina': 'Carina', 'Fornax': 'Fornax'}
names = ['UMi', 'Draco', 'Sculptor', 'Sextans', 'LeoI', 'LeoII', 'Carina', 'Fornax']


# ---------------- cosmology helpers ----------------
def Ez(z):
    return np.sqrt(Om * (1 + z)**3 + OL)


def age(z):
    # flat LCDM age in Gyr
    tH = 977.8 / (100 * h)  # Gyr
    return tH * 2 / (3 * np.sqrt(OL)) * np.arcsinh(np.sqrt(OL / Om) * (1 + z)**-1.5)


T0 = age(0.0)


def z_of_lookback(tlb):
    if tlb <= 0:
        return 0.0
    return brentq(lambda z: T0 - age(z) - tlb, 0, 50)


def c_dm14(M200, z=0.0, dlog=0.0):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    b = -0.101 + 0.026 * z
    return 10**(a + b * np.log10(M200 / (1e12 / 0.671)) + dlog)


# ---------------- NFW ----------------
def mu(x):
    return np.log1p(x) - x / (1 + x)


class NFW:
    def __init__(self, rs, rhos, rt=np.inf):
        self.rs, self.rhos, self.rt = rs, rhos, rt

    @classmethod
    def from_M200(cls, M200, c, z=0.0):
        rhoc = rho_crit0 * Ez(z)**2
        r200 = (3 * M200 / (800 * np.pi * rhoc))**(1 / 3)
        rs = r200 / c
        rhos = M200 / (4 * np.pi * rs**3 * mu(c))
        return cls(rs, rhos)

    def rho(self, r):
        x = r / self.rs
        return np.where(r < self.rt, self.rhos / (x * (1 + x)**2), 0.0)

    def slope(self, r):
        x = r / self.rs
        return -(1 + 3 * x) / (1 + x)

    def M(self, r):
        r = np.minimum(r, self.rt)
        return 4 * np.pi * self.rhos * self.rs**3 * mu(r / self.rs)

    def vmax_rmax(self):
        rmax = 2.16258 * self.rs
        return np.sqrt(G * 4 * np.pi * self.rhos * self.rs**3 * mu(2.16258) / rmax), rmax

    @classmethod
    def from_vmax_rmax(cls, vmax, rmax):
        rs = rmax / 2.16258
        rhos = vmax**2 * rmax / (G * 4 * np.pi * rs**3 * mu(2.16258))
        return cls(rs, rhos)


# ---------------- Milky Way (for Jacobi radius) ----------------
MW_M200, MW_c = 1.0e12, 10.0
MW_halo = NFW.from_M200(MW_M200, MW_c)
MW_bary = 6.5e10  # disc + bulge, treated as point mass at r >= 40 kpc


def M_MW(r):
    return MW_halo.M(r) + MW_bary


def dlnM_MW(r):
    e = 1e-4
    return (np.log(M_MW(r * (1 + e))) - np.log(M_MW(r * (1 - e)))) / (np.log(1 + e) - np.log(1 - e))


def r_jacobi(sub_M, rp):
    fac = 3 - dlnM_MW(rp)
    f = lambda r: r - rp * (sub_M(r) / (fac * M_MW(rp)))**(1 / 3)
    return brentq(f, 1e-3, rp)


def tidal_track(halo0, x):
    """Penarrubia+2010 tidal track for a gamma=1 cusp, x = bound mass fraction."""
    v0, r0 = halo0.vmax_rmax()
    gv = 2**0.4 * x**0.3 / (1 + x)**0.4
    gr = 2**-0.3 * x**0.4 / (1 + x)**-0.3
    return NFW.from_vmax_rmax(v0 * gv, r0 * gr)


def stripped_halo(halo0, M200, rp, mode, Mstar=0.0, rplum=0.3, npass=1):
    """mode: 'none' (untruncated), 'sharp' (truncate at r_J), 'track1' (one tidal-track step),
    'trackN' (iterate npass passages)."""
    if mode == 'none':
        return halo0
    Ms = lambda r: Mstar * r**3 / (r**2 + rplum**2)**1.5
    if mode == 'sharp':
        rt = r_jacobi(lambda r: halo0.M(r) + Ms(r), rp)
        return NFW(halo0.rs, halo0.rhos, rt)
    h_ = halo0
    xb = 1.0
    n = 1 if mode == 'track1' else npass
    for _ in range(n):
        rt = r_jacobi(lambda r: h_.M(r) + Ms(r), rp)
        xb = min(xb, h_.M(rt) / M200)
        h_ = tidal_track(halo0, xb)
    rt = r_jacobi(lambda r: h_.M(r) + Ms(r), rp)
    return NFW(h_.rs, h_.rhos, rt), xb


# ---------------- Jeans ----------------
def plummer_nu(r, a):
    return 3 / (4 * np.pi * a**3) * (1 + r**2 / a**2)**-2.5


def plummer_Sigma(R, a):
    return 1 / (np.pi * a**2) * (1 + R**2 / a**2)**-2


def jeans_sigma(Mfun, a, beta):
    """Returns sigma_los(R) function, global luminosity-weighted sigma, and sigma within R<a."""
    rr = np.logspace(-4, 2.5, 1500) * a
    lr = np.log(rr)
    nu = plummer_nu(rr, a)
    integrand = rr**(2 * beta) * nu * G * np.array([Mfun(r) for r in rr]) / rr**2 * rr  # d ln r
    # cumulative integral from r to infinity
    cum = np.zeros_like(rr)
    seg = 0.5 * (integrand[1:] + integrand[:-1]) * np.diff(lr)
    cum[:-1] = np.cumsum(seg[::-1])[::-1]
    nusr2 = cum / rr**(2 * beta)  # nu sigma_r^2

    def nusr2_f(r):
        return np.interp(np.log(r), lr, nusr2)

    def sig_los2(R):
        # project with substitution r = R cosh(t)
        f = lambda t: (1 - beta / np.cosh(t)**2) * nusr2_f(R * np.cosh(t)) * R * np.cosh(t)
        tmax = np.arccosh(rr[-1] / R)
        val = quad(f, 0, tmax, limit=200)[0]
        return 2 * val / plummer_Sigma(R, a)

    Rg = np.logspace(-2.5, 1.5, 90) * a
    s2 = np.array([sig_los2(R) for R in Rg])
    w = plummer_Sigma(Rg, a) * 2 * np.pi * Rg * Rg  # d ln R weight
    glob = np.sqrt(np.trapezoid(w * s2, np.log(Rg)) / np.trapezoid(w, np.log(Rg)))
    m = Rg <= a
    inner = np.sqrt(np.trapezoid(w[m] * s2[m], np.log(Rg[m])) / np.trapezoid(w[m], np.log(Rg[m])))
    m2 = Rg <= 3 * a
    ap3 = np.sqrt(np.trapezoid(w[m2] * s2[m2], np.log(Rg[m2])) / np.trapezoid(w[m2], np.log(Rg[m2])))
    sRh = np.sqrt(sig_los2(a))
    return glob, inner, ap3, sRh


def main():
    out = []
    P = lambda *s: (print(*s), out.append(' '.join(str(x) for x in s)))
    P('rho_crit0 =', round(rho_crit0, 2), 'Msun/kpc^3; T0 =', round(T0, 2), 'Gyr')
    r150 = 0.15
    res = {}
    P('\n=== Q1: rho(150 pc) [1e8 Msun/kpc^3] and slope, inherited NFW (DM14 c, z=0) ===')
    P(f"{'name':9s} {'M200':>6s} {'c':>5s} {'rs':>5s} | {'rho_NFW':>7s} {'lo-0.1dex':>9s} {'hi+0.1dex':>9s} {'g_NFW':>6s} | "
      f"{'rJ_sh':>5s} {'x1':>5s} {'rho_t1':>6s} {'xN':>6s} {'rho_tN':>6s} {'g_tN':>5s} | {'rho_obs':>7s} {'g_obs':>5s} {'dlog':>6s} {'dlog_t1':>7s}")
    for n in names:
        R = read[n]
        L = lvdb[alias[n]]
        M200 = R['M200'] * 1e9
        Mstar = R['Mstar'] * 1e6
        a = R['R12']
        rp = L['rperi']
        c = c_dm14(M200)
        h0 = NFW.from_M200(M200, c)
        hl = NFW.from_M200(M200, c_dm14(M200, dlog=-0.1))
        hh = NFW.from_M200(M200, c_dm14(M200, dlog=+0.1))
        hs = stripped_halo(h0, M200, rp, 'sharp', Mstar, a)
        # number of pericentric passages: time since infall / radial period (approx)
        rmean = 0.5 * (rp + L['rapo'])
        Tr = 2 * np.pi * rmean / np.sqrt(G * M_MW(rmean) / rmean) * KPC_KM / 3.156e16 * 0.8
        npass = max(1, int(R['ttrunc'] / Tr))
        h1, x1 = stripped_halo(h0, M200, rp, 'track1', Mstar, a)
        hN, xN = stripped_halo(h0, M200, rp, 'trackN', Mstar, a, npass=npass)
        rho0 = h0.rho(r150) / 1e8
        rho_obs = R['rho150']
        res[n] = dict(M200=M200, c=c, h0=h0, hs=hs, h1=h1, hN=hN, hl=hl, hh=hh, Mstar=Mstar, a=a,
                      npass=npass, x1=x1, xN=xN)
        P(f"{n:9s} {M200/1e9:6.2f} {c:5.1f} {h0.rs:5.2f} | {rho0:7.2f} {hl.rho(r150)/1e8:9.2f} {hh.rho(r150)/1e8:9.2f} {h0.slope(r150):6.2f} | "
          f"{hs.rt:5.2f} {x1:5.2f} {h1.rho(r150)/1e8:6.2f} {xN:6.3f} {hN.rho(r150)/1e8:6.2f} {hN.slope(r150):5.2f} | "
          f"{rho_obs:7.2f} {R['gamma150']:5.2f} {np.log10(rho0/rho_obs):+6.2f} {np.log10(h1.rho(r150)/1e8/rho_obs):+7.2f}  (npass={npass})")

    # infall-redshift variant: halo defined at z_infall ~ z(ttrunc)
    P('\n--- variant: M200 and c evaluated at z_inf = z(t_trunc lookback) ---')
    for n in names:
        R = read[n]
        zi = z_of_lookback(R['ttrunc'])
        M200 = R['M200'] * 1e9
        hz = NFW.from_M200(M200, c_dm14(M200, zi), zi)
        P(f"{n:9s} z_inf={zi:4.2f} c={c_dm14(M200, zi):5.2f} rs={hz.rs:5.3f} rho150={hz.rho(r150)/1e8:6.2f} "
          f"slope={hz.slope(r150):5.2f} dlog={np.log10(hz.rho(r150)/1e8/R['rho150']):+5.2f}")
        res[n]['hz'] = hz

    # M200 +-1 sigma
    P('\n--- M200 +-1 sigma (DM14 z=0) : dlog rho150 ---')
    for n in names:
        R = read[n]
        out_ = []
        for s in (-1, 1):
            M = (R['M200'] + s * R['M200_err']) * 1e9
            out_.append(np.log10(NFW.from_M200(M, c_dm14(M)).rho(r150) / 1e8 / R['rho150']))
        P(f"{n:9s} -1sig {out_[0]:+5.2f}  +1sig {out_[1]:+5.2f}")

    # ---------------- Q2 ----------------
    P('\n=== Q2: Jeans sigma_los [km/s], Plummer stars a=R12(Read), DM + stars ===')
    P(f"{'name':9s} {'model':6s} {'beta':>4s} {'glob':>6s} {'<Rh':>6s} {'<3Rh':>6s} {'@Rh':>6s} | {'obs':>5s} {'err':>4s}")
    for n in names:
        d = res[n]
        L = lvdb[alias[n]]
        Mstar, a = d['Mstar'], d['a']
        for lab, hal in (('NFW', d['h0']), ('sharp', d['hs']), ('track1', d['h1']), ('trackN', d['hN'])):
            for beta in (0.0, 0.5):
                Mf = lambda r, hal=hal: hal.M(r) + Mstar * r**3 / (r**2 + a**2)**1.5
                g, i_, a3, sr = jeans_sigma(Mf, a, beta)
                d[(lab, beta)] = (g, i_, a3, sr)
                P(f"{n:9s} {lab:6s} {beta:4.1f} {g:6.2f} {i_:6.2f} {a3:6.2f} {sr:6.2f} | {L['sig']:5.2f} {L['sig_ep']:4.2f}")
    P('\n--- Q2 variant: a = rh_sph (LVDB), NFW untruncated and track1, beta=0 ---')
    for n in names:
        d = res[n]
        L = lvdb[alias[n]]
        a = L['rh_sph'] / 1000
        for lab, hal in (('NFW', d['h0']), ('track1', d['h1'])):
            Mf = lambda r, hal=hal: hal.M(r) + d['Mstar'] * r**3 / (r**2 + a**2)**1.5
            g, i_, a3, sr = jeans_sigma(Mf, a, 0.0)
            P(f"{n:9s} {lab:6s} a={a:5.3f} glob={g:6.2f} <3Rh={a3:6.2f} | obs {L['sig']:5.2f}")
    P('\n--- Q2 variant: c +-0.1 dex, NFW untruncated, beta=0, <3Rh aperture ---')
    for n in names:
        d = res[n]
        L = lvdb[alias[n]]
        a = d['a']
        vals = []
        for hal in (d['hl'], d['hh']):
            Mf = lambda r, hal=hal: hal.M(r) + d['Mstar'] * r**3 / (r**2 + a**2)**1.5
            vals.append(jeans_sigma(Mf, a, 0.0)[2])
        P(f"{n:9s} c-0.1dex {vals[0]:6.2f}  c+0.1dex {vals[1]:6.2f} | obs {L['sig']:5.2f}")

    # what density at 150 pc would the observed sigma require? (scale NFW rho_s at fixed rs)
    P('\n--- Q2 inverse: rho150 implied by sigma_obs (NFW shape of DM14, scale rho_s; beta=0, <3Rh) ---')
    for n in names:
        d = res[n]
        L = lvdb[alias[n]]
        a = d['a']
        h0 = d['h0']

        def sig_of(fs):
            hal = NFW(h0.rs, h0.rhos * fs)
            Mf = lambda r: hal.M(r) + d['Mstar'] * r**3 / (r**2 + a**2)**1.5
            return jeans_sigma(Mf, a, 0.0)[2]
        try:
            fs = brentq(lambda f: sig_of(f) - L['sig'], 0.05, 20, xtol=1e-3)
            P(f"{n:9s} factor={fs:5.2f} rho150_impl={fs*h0.rho(0.15)/1e8:5.2f} obs(Read)={read[n]['rho150']:5.2f}")
        except ValueError:
            P(f"{n:9s} no root")

    # ---------------- Q3 ----------------
    P('\n=== Q3: Fornax energy budget ===')
    d = res['Fornax']
    R = read['Fornax']
    h0 = d['h0']
    a = d['a']
    Mstar = d['Mstar']
    rt = d['hs'].rt
    rc = 1.75 * a
    for nexp in (1.0,):
        Mcore = lambda r: h0.M(r) * np.tanh(r / rc)**nexp

        def rho_from_M(Mf, r, e=1e-4):
            return (Mf(r * (1 + e)) - Mf(r * (1 - e))) / (2 * e * r) / (4 * np.pi * r**2)
        rc150 = rho_from_M(Mcore, 0.15)
        e = 1e-3
        slope_c = (np.log(rho_from_M(Mcore, 0.15 * (1 + e))) - np.log(rho_from_M(Mcore, 0.15 * (1 - e)))) / (2 * e)
        P(f"coreNFW (Read+2016, r_c=1.75 R12={rc:.3f} kpc, n=1): rho150={rc150/1e8:.2f}e8 slope={slope_c:.2f} "
          f"vs obs {R['rho150']}e8, {R['gamma150']}; cusp NFW: {h0.rho(0.15)/1e8:.2f}e8, {h0.slope(0.15):.2f}")

    def W_of(Mf, rmax):
        # W = -int G M(r) dM/dr / r dr for self-gravitating mass distribution truncated at rmax
        rr = np.logspace(-4, np.log10(rmax), 4000)
        M = np.array([Mf(r) for r in rr])
        dM = np.gradient(M, rr)
        return -np.trapezoid(G * M * dM / rr, rr)

    Mcusp = lambda r: h0.M(r)
    Mcore = lambda r: h0.M(r) * np.tanh(r / rc)
    for rmax in (rt, 3.0):
        Wcu, Wco = W_of(Mcusp, rmax), W_of(Mcore, rmax)
        dE = 0.5 * (Wco - Wcu)  # virial: E = W/2
        P(f"truncation {rmax:.2f} kpc: W_cusp={Wcu*ERG_PER_MSUN_KMS2:.3e} erg, W_core={Wco*ERG_PER_MSUN_KMS2:.3e} erg, "
          f"Delta E (cusp->core, virial) = {dE*ERG_PER_MSUN_KMS2:.3e} erg")
    # binding energy of the inner kpc of the cusp, in the full halo potential
    def phi_halo(r):
        return -4 * np.pi * G * h0.rhos * h0.rs**3 * np.log1p(r / h0.rs) / r
    Mphi_rt = h0.M(rt)
    # potential for halo truncated at rt (shift)
    def phi_tr(r):
        return phi_halo(r) - phi_halo(rt) - G * Mphi_rt / rt
    Eb_in = quad(lambda r: 4 * np.pi * r**2 * h0.rho(r) * (-phi_tr(r)) * 0.5, 1e-6, 1.0, limit=200)[0]
    Min = h0.M(1.0)
    P(f"cusp mass within 1 kpc = {Min:.3e} Msun; within 150 pc = {h0.M(0.15):.3e}")
    P(f"0.5*int rho|Phi| dV (<1 kpc, halo truncated at rJ) = {Eb_in*ERG_PER_MSUN_KMS2:.3e} erg")
    # simple estimate: mass moved times potential difference
    Mloss = h0.M(rc) - Mcore(rc)
    P(f"mass displaced out of r_c by coring: {Mloss:.3e} Msun ({Mloss/h0.M(rc):.2f} of cusp mass in r_c)")
    for fret, nsn in ((0.6, 1.0 / 100), (0.6, 1.0 / 130)):
        Mform = Mstar / fret
        Nsn = Mform * nsn
        Esn = Nsn * 1e51
        P(f"M*={Mstar:.2e}, formed={Mform:.2e}, N_SN={Nsn:.2e}, E_SN={Esn:.2e} erg")
    Wcu, Wco = W_of(Mcusp, rt), W_of(Mcore, rt)
    dE = 0.5 * (Wco - Wcu) * ERG_PER_MSUN_KMS2
    Esn = Mstar / 0.6 / 100 * 1e51
    P(f"coupling efficiency needed eps = DeltaE/E_SN = {dE/Esn:.4f}")
    # time-scale argument: dynamical time at r_c vs SF duration
    tdyn = 2 * np.pi * np.sqrt(rc**3 / (G * (h0.M(rc) + Mstar * rc**3 / (rc**2 + a**2)**1.5))) * KPC_KM / 3.156e16
    P(f"orbital time at r_c = {tdyn:.3f} Gyr; t_SF(Fornax) ~ 12 Gyr (Read: n = tanh(0.04 t_SF/t_dyn) = "
      f"{np.tanh(0.04*12/ (tdyn/(2*np.pi)*2*np.pi)):.2f} with t_dyn = orbital time)")
    # the same for the short-SF dwarfs: energy that would be needed vs their E_SN
    P('\n--- same budget for the other dSphs (cusp->core with r_c=1.75 R12) ---')
    for n in names:
        dd = res[n]
        hh = dd['h0']
        rc_ = 1.75 * dd['a']
        W1 = W_of(lambda r: hh.M(r), dd['hs'].rt)
        W2 = W_of(lambda r: hh.M(r) * np.tanh(r / rc_), dd['hs'].rt)
        dEn = 0.5 * (W2 - W1) * ERG_PER_MSUN_KMS2
        Es = dd['Mstar'] / 0.6 / 100 * 1e51
        P(f"{n:9s} DeltaE={dEn:.2e} erg  E_SN={Es:.2e} erg  ratio={dEn/Es:.3f}  t_trunc(ago)={read[n]['ttrunc']}")
    open('/home/claude/gkr/dossier_1143/V/sortie_v1143.txt', 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
