"""Dossier 1128, verifier V: polarised BCG domain at the centre of a cluster.

Readings R1 / R2 per PROTOCOLE.md.  python3 -I v1128.py  -> out_v1128.txt
"""
import itertools
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import cumulative_trapezoid
from model import NFW, Hernquist, BetaGas, FB, A0, G
TRAPZ = getattr(np, "trapezoid", None) or np.trapz
from law import q_of_g, U1, phantom_density, SIGSTAR, FOURPIG, PEN

MASSES = [0.4e15, 1e15, 2e15]
MSTARS = [0.7e12, 1.5e12, 3e12]
RES = [20.0, 40.0]
GRID = list(itertools.product(MASSES, MSTARS, RES))
RR = np.logspace(-2, 3.3, 4000)          # kpc, working grid

out = []


def P(s=''):
    print(s)
    out.append(s)


def verdict(dev, t1, t2):
    return 'OUI' if dev <= t1 else ('PARTIEL' if dev <= t2 else 'NON')


# ---------------------------------------------------------------- system
class System:
    def __init__(self, M200, Ms, Re, gas=True):
        self.halo = NFW(M200)
        self.bcg = Hernquist(Ms, Re)
        self.gas = BetaGas(self.halo) if gas else None
        self.M200, self.Ms, self.Re = M200, Ms, Re

    def Mb(self, r):
        m = self.bcg.M(r)
        if self.gas is not None:
            m = m + self.gas.M(r)
        return m

    def rhob(self, r):
        x = self.bcg.rho(r)
        if self.gas is not None:
            x = x + self.gas.rho(r)
        return x

    def Mcl(self, r):          # frozen cluster charge (1-fb) NFW
        return (1 - FB) * self.halo.M(r)

    def rhocl(self, r):
        return (1 - FB) * self.halo.rho(r)


def find_wall(r, D):
    """first radius where D goes from <0 to >=0 (domain = D<0 from the centre)."""
    if D[0] >= 0:
        return np.nan
    i = np.where(D >= 0)[0]
    if len(i) == 0:
        return np.inf
    i = i[0]
    # linear interpolation
    return np.exp(np.interp(0.0, [D[i - 1], D[i]], [np.log(r[i - 1]), np.log(r[i])]))


def domain(sys_, reading, gain='own', r=RR):
    """Return dict with q(r), rho_ph(r), Delta(r), r_d, r_ret.
    reading 'R2': source g_b (BCG + gas).  'R1': source g_b + g_cluster charge.
    'R1lit': source g_b only (protocol literal).
    gain 'own': rho_W = rho_ph ; 'total': rho_W = rho_ph + rho_cluster (R1 only)."""
    gb = G * sys_.Mb(r) / r ** 2
    if reading == 'R1':
        gsrc = gb + G * sys_.Mcl(r) / r ** 2
    else:
        gsrc = gb
    q = q_of_g(gsrc)
    rho = phantom_density(r, q)
    rhoW = rho + (sys_.rhocl(r) if gain == 'total' else 0.0)
    D = U1(q) / FOURPIG - rhoW * SIGSTAR ** 2 + PEN
    Bq = q ** 2 / (2 * FOURPIG)
    rd = find_wall(r, D)
    rret = find_wall(r, D - Bq)
    return dict(q=q, rho=rho, D=D, rd=rd, rret=rret, gsrc=gsrc)


# ---------------------------------------------------------------- Eddington DF
class Eddington:
    """Isotropic DF of the tracer (1-fb) NFW in the potential NFW(total) + BCG."""
    def __init__(self, sys_):
        h, b = sys_.halo, sys_.bcg
        rhos = h.M200 / (4 * np.pi * h.rs ** 3 * h.mc)
        self.r = np.logspace(-4, 7, 3000)
        r = self.r
        x = r / h.rs
        psi = 4 * np.pi * G * rhos * h.rs ** 3 * np.log1p(x) / r + G * b.Ms / (r + b.a)
        self.psi = psi
        rho = (1 - FB) * h.rho(r)
        self.rho = rho
        lr = np.log(r)
        drho = np.gradient(rho, lr)
        dpsi = np.gradient(psi, lr)
        d1 = drho / dpsi
        d2 = np.gradient(d1, lr) / dpsi
        # as functions of psi (psi decreasing with r) -> reverse for interp
        self._lpsi = np.log(psi[::-1])
        self._d2 = d2[::-1]
        self.eps = np.logspace(np.log10(psi.min() * 1.01), np.log10(psi.max() * 0.9999), 600)
        f = np.empty_like(self.eps)
        for k, e in enumerate(self.eps):
            u = np.linspace(0, np.sqrt(e), 800)[:-1]
            ps = e - u ** 2
            ps = np.maximum(ps, psi.min())
            hh = np.interp(np.log(ps), self._lpsi, self._d2)
            f[k] = 2 * TRAPZ(hh, u)
        self.f = f / (np.sqrt(8) * np.pi ** 2)
        self.fneg = np.any(self.f < 0)
        self._le, self._lf = np.log(self.eps), np.log(np.maximum(self.f, 1e-300))

    def Psi(self, r):
        return np.exp(np.interp(np.log(r), np.log(self.r), np.log(self.psi)))

    def F(self, e):
        e = np.asarray(e)
        val = np.exp(np.interp(np.log(np.maximum(e, 1e-300)), self._le, self._lf))
        return np.where(e > self.eps[0], val, 0.0)

    def moments(self, r, rd=None, n=600):
        """density, surviving density (r_peri > rd), sigma_1D^2, mean eps of captured."""
        ps = self.Psi(r)
        v = np.linspace(0, np.sqrt(2 * ps), n)[1:]
        e = ps - v ** 2 / 2
        fv = self.F(e)
        rho = 4 * np.pi * TRAPZ(fv * v ** 2, v)
        s2 = 4 * np.pi * TRAPZ(fv * v ** 4, v) / 3 / rho
        if rd is None or r <= rd:
            return rho, 0.0 if rd is not None else rho, s2, np.nan
        Lc2 = 2 * rd ** 2 * (self.Psi(rd) - e)
        s = np.clip(Lc2 / (r ** 2 * v ** 2), 0, 1)
        surv = np.sqrt(1 - s)
        rdep = 4 * np.pi * TRAPZ(fv * v ** 2 * surv, v)
        cap = 4 * np.pi * TRAPZ(fv * v ** 2 * (1 - surv), v)
        ecap = 4 * np.pi * TRAPZ(fv * v ** 2 * (1 - surv) * e, v) / cap if cap > 0 else np.nan
        return rho, rdep, s2, ecap


# ---------------------------------------------------------------- fits
def fit_gnfw(rho_fn, rs, r1=3.0, r2=100.0, n=120):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    y = np.log(rho_fn(r))
    x = r / rs
    def res(p):
        return p[0] - p[1] * np.log(x) + (p[1] - 3) * np.log1p(x) - y
    best = None
    for b0 in (0.2, 1.0, 1.8):
        s = least_squares(res, [y[n // 2], b0], bounds=([-60, -3.0], [80, 2.99]))
        if best is None or s.cost < best.cost:
            best = s
    return best.x[1], np.sqrt(np.mean(best.fun ** 2))


def fit_cnfw(rho_fn, rs, r1=3.0, r2=100.0, n=120):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    y = np.log(rho_fn(r))
    def res(p):
        rc = np.exp(p[1])
        return p[0] - np.log(rc + r) - 2 * np.log(rs + r) - y
    best = None
    for l0 in (-2.0, 1.0, 3.0, 5.0):
        s = least_squares(res, [y[n // 2] + 20, l0], bounds=([-80, np.log(1e-3)], [120, np.log(1e5)]))
        if best is None or s.cost < best.cost:
            best = s
    return np.log10(np.exp(best.x[1])), np.sqrt(np.mean(best.fun ** 2))


def fit_gamma(rho_fn, r1, r2, n=200):
    r = np.logspace(np.log10(r1), np.log10(r2), n)
    return -np.polyfit(np.log(r), np.log(rho_fn(r)), 1)[0]


def interp_log(r, x):
    lr, lx = np.log(r), np.log(np.maximum(x, 1e-300))
    return lambda s: np.exp(np.interp(np.log(s), lr, lx))


# ================================================================ main
def main():
    P('# V1128 output (verifier V)')
    P('a0 = %.4g (km/s)^2/kpc = 1.132e-10 m/s^2; sigma* = %.0f km/s; pen/sigma*^2 = %.0f Msun/kpc^3 (12.6 x mean charge density, z=0)' % (A0, SIGSTAR, PEN / SIGSTAR ** 2))
    P('U1(a0) = 13/6 a0^2 -> density threshold U1(a0)/(4piG sigma*^2) = %.3e Msun/kpc^3' % (U1(A0) / FOURPIG / SIGSTAR ** 2))
    P('Area-law wall: (12/13) sigma*^2/a0 = %.2f kpc' % (12 / 13 * SIGSTAR ** 2 / A0))
    P()

    # ------------------------------------------------ Part A: R2 domain
    P('## A. R2 domain wall (source g_b = BCG + ICM gas; rho_W = rho_phantom)')
    P('| M200 | M* | Re | r_d [kpc] | q(r_d)/a0 | g_b(r_d)/a0 | rho_ph(r_d) | rho_NFWch(r_d) | jump rho_ph/rho_NFW | M_ph(<r_d) | M_NFWch(<r_d) | r_ret (Delta=B_q) [kpc] | r_d no gas | max q/a0 in domain |')
    P('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    A = {}
    for M, Ms, Re in GRID:
        S = System(M, Ms, Re)
        d = domain(S, 'R2')
        d0 = domain(System(M, Ms, Re, gas=False), 'R2')
        rd = d['rd']
        qd = np.interp(rd, RR, d['q'])
        gbd = G * S.Mb(rd) / rd ** 2
        rph = np.interp(rd, RR, d['rho'])
        Mph = rd ** 2 * qd / G
        inside = RR < rd
        A[(M, Ms, Re)] = dict(S=S, d=d, rd=rd, Mph=Mph, rret=d['rret'])
        P('| %.1e | %.1e | %.0f | %.2f | %.3f | %.3f | %.3e | %.3e | %.2f | %.3e | %.3e | %.2f | %.2f | %.3f |' % (
            M, Ms, Re, rd, qd / A0, gbd / A0, rph, S.rhocl(rd), rph / S.rhocl(rd), Mph, S.Mcl(rd),
            d['rret'], d0['rd'], d['q'][inside].max() / A0))
    rds = np.array([A[k]['rd'] for k in GRID])
    P()
    P('r_d over grid: %.2f-%.2f kpc (mean %.2f). Spread with M200 at fixed BCG: max %.3f kpc.' % (
        rds.min(), rds.max(), rds.mean(),
        max(np.ptp([A[(M, Ms, Re)]['rd'] for M in MASSES]) for Ms in MSTARS for Re in RES)))
    P()

    # analytic generalisation: wall where U1(q)/4piG = rho sigma*^2 with rho = (2q + r q')/(4 pi G r)
    P('Analytic: with rho_ph = q (2 + dlnq/dlnr)/(4 pi G r), Delta = 0 gives r_d = sigma*^2 q (2 + n)/U1(q), n = dlnq/dlnr.')
    P('| q/a0 | n | r_d [kpc] |')
    P('|---|---|---|')
    for qa in [1.0, 0.9, 0.8, 0.7, 0.6]:
        for n in [0.0, -0.3, -0.6]:
            q = qa * A0
            P('| %.1f | %.1f | %.2f |' % (qa, n, SIGSTAR ** 2 * q * (2 + n) / U1(q)))
    P()

    # ------------------------------------------------ Part B: R1 domain
    P('## B. R1 domain wall (BCG own phantom charge; frozen cluster charge not in the domain)')
    P('Variants: source g_b + g_cl (domain charge feels the cluster-charge gravity, support only its own q) or g_b only (protocol literal);')
    P('gain rho_W = own phantom only, or total (own + cluster charge, "le gain lit la densite totale", art. l.211/215).')
    P('| M200 | M* | Re | r_d [src gb+gcl, gain own] | [gb+gcl, gain total] | [gb only, gain own] | [gb only, gain total] | q(r_d)/a0 (main) | M_ph(<r_d) main |')
    P('|---|---|---|---|---|---|---|---|---|')
    B = {}
    for M, Ms, Re in GRID:
        S = A[(M, Ms, Re)]['S']
        d1 = domain(S, 'R1', 'own')
        d2 = domain(S, 'R1', 'total')
        d3 = domain(S, 'R1lit', 'own')
        d4 = domain(S, 'R1lit', 'total')
        rd = d2['rd']
        qd = np.interp(rd, RR, d2['q'])
        B[(M, Ms, Re)] = dict(main=d2, own=d1, lit=d3, littot=d4)
        P('| %.1e | %.1e | %.0f | %.2f | %.2f | %.2f | %.2f | %.3f | %.3e |' % (
            M, Ms, Re, d1['rd'], rd, d3['rd'], d4['rd'], qd / A0, rd ** 2 * qd / G))
    P()

    # ------------------------------------------------ Part C: C1, thermalisation, capture, radiator
    P('## C. Contact thermalisation inside the R2 domain, capture of cluster charge, radiator budget')
    P('sigma/m = 1.48e15 (m/eV)^5 cm^2/g (lambda = 1).  t_coll = 1/(rho (sigma/m) v), v = sqrt(3) sigma_1D of the cluster charge at r_d.')
    MSUN_KPC3 = 1.989e33 / (3.0857e21) ** 3
    KPC = 3.0857e21
    YR = 3.156e7
    ms = [6e-3, 1e-2, 1.8]
    P('| M200 | M* | Re | r_d | sigma_1D(r_d) km/s | rho_ph(r_d/2) | ' + ' | '.join('t_coll m=%g [yr] / tau_domain' % m for m in ms) + ' |')
    P('|---|---|---|---|---|---|' + '---|' * len(ms))
    C = {}
    for M, Ms, Re in GRID:
        S = A[(M, Ms, Re)]['S']; rd = A[(M, Ms, Re)]['rd']; d = A[(M, Ms, Re)]['d']
        ed = Eddington(S)
        _, _, s2, _ = ed.moments(rd)
        v = np.sqrt(3 * s2)
        rho_half = np.interp(rd / 2, RR, d['rho'])
        sel = RR < rd
        col = TRAPZ(d['rho'][sel], RR[sel]) * MSUN_KPC3 * KPC   # g/cm^2 centre->wall
        cells = []
        for m in ms:
            sm = 1.48e15 * m ** 5
            t = 1 / (rho_half * MSUN_KPC3 * sm * v * 1e5) / YR
            tau = col * sm
            cells.append('%.2e / %.1e' % (t, tau))
        C[(M, Ms, Re)] = dict(ed=ed, v=v, s2=s2)
        P('| %.1e | %.1e | %.0f | %.1f | %.0f | %.2e | %s |' % (M, Ms, Re, rd, np.sqrt(s2), rho_half, ' | '.join(cells)))
    P()

    P('### Capture of cluster charge on orbits with r_peri < r_d (isotropic Eddington DF, potential NFW(total) + BCG)')
    P('Energy bound: condensed charge ends at rest at -Psi(r) - sigma*^2; non-condensed excess must reach E >= 0 (the only exit in a static')
    P('spherical potential: a quantum leaving from r < r_d keeps r_peri < r_d and returns).  Minimal condensed mass allowed by energy:')
    P('M_cond,min = M_capt <eps_capt> / (<Psi_in> + sigma*^2).  Feasible only if M_cond,min <= M_ph(<r_d).')
    P('| M200 | M* | Re | DF>=0 | M_capt(<r200) | M_capt/M_ph | <eps_capt>/(Psi(r_d)+sigma*^2) | M_cond,min / M_ph | ejected fraction needed | ejected fraction allowed by energy | Psi(0)^0.5 km/s |')
    P('|---|---|---|---|---|---|---|---|---|---|---|')
    for M, Ms, Re in GRID:
        S = A[(M, Ms, Re)]['S']; rd = A[(M, Ms, Re)]['rd']; Mph = A[(M, Ms, Re)]['Mph']
        ed = C[(M, Ms, Re)]['ed']
        rr = np.logspace(np.log10(rd * 1.0001), np.log10(S.halo.r200), 160)
        cap, ecap, rdep = [], [], []
        for r in rr:
            rho, rde, _, ec = ed.moments(r, rd)
            cap.append(rho - rde); ecap.append(ec); rdep.append(rde)
        cap, ecap, rdep = np.array(cap), np.nan_to_num(np.array(ecap)), np.array(rdep)
        dm = 4 * np.pi * rr ** 2 * cap
        Mcap = TRAPZ(dm, rr) + S.Mcl(rd)
        epsm = (TRAPZ(dm * ecap, rr) + S.Mcl(rd) * ed.Psi(rd / 2)) / Mcap
        # mean Psi of the phantom inside r_d
        d = A[(M, Ms, Re)]['d']; sel = RR < rd
        w = 4 * np.pi * RR[sel] ** 2 * d['rho'][sel]
        psin = TRAPZ(w * ed.Psi(RR[sel]), RR[sel]) / TRAPZ(w, RR[sel])
        Mcmin = Mcap * epsm / (psin + SIGSTAR ** 2)
        need = 1 - Mph / Mcap
        allow = 1 - epsm / (psin + SIGSTAR ** 2)
        C[(M, Ms, Re)].update(rr=rr, rdep=rdep, Mcap=Mcap)
        P('| %.1e | %.1e | %.0f | %s | %.2e | %.0f | %.2f | %.0f | %.4f | %.2f | %.0f |' % (
            M, Ms, Re, 'yes' if not ed.fneg else 'NO', Mcap, Mcap / Mph, epsm / (ed.Psi(rd) + SIGSTAR ** 2),
            Mcmin / Mph, need, allow, np.sqrt(ed.Psi(1e-3))))
    P()
    # DF sanity
    S = A[(1e15, 1.5e12, 20.0)]['S']; ed = C[(1e15, 1.5e12, 20.0)]['ed']
    P('DF check (1e15, 1.5e12, 20): rho_DF/rho_true at 3, 30, 300 kpc = ' + ', '.join(
        '%.3f' % (ed.moments(r)[0] / S.rhocl(r)) for r in (3.0, 30.0, 300.0)))
    # orbital period of captured orbits
    P('Radial period scale 2pi r/V_c at 50/200/1000 kpc (1e15, 1.5e12, 20): ' + ', '.join(
        '%.2f Gyr' % (2 * np.pi * r / np.sqrt(G * (S.halo.M(r) + S.bcg.M(r)) / r) * 3.0857e16 / 3.156e16)
        for r in (50.0, 200.0, 1000.0)))
    P()

    # ------------------------------------------------ Part D: profiles and fits
    P('## D. Profiles and fits (charge density 3-100 kpc, r_s fixed; gamma_tot on rho_charge + rho_BCG + rho_gas, 0.003-0.03 r200)')
    variants = ['R1', 'R1own', 'R1lit', 'R2', 'R2dep', 'R2shell', 'R2_16', 'NFW']
    VN = {'R1': 'R1 main: NFW + phantom (src gb+gcl, gain total)',
          'R1own': 'R1: NFW + phantom (src gb+gcl, gain own)',
          'R1lit': 'R1: NFW + phantom (src gb only, gain total)',
          'R2': 'R2 main: phantom < r_d, NFW (1-fb) outside',
          'R2dep': 'R2 depleted: phantom < r_d, NFW minus orbits r_peri<r_d',
          'R2shell': 'R2 + mass-conserving shell: excess M_NFW(<r_d)-M_ph spread r_d..2r_d',
          'R2_16': 'R2 with the wall forced at the protocol estimate 16.25 kpc (phantom inside, NFW outside)',
          'NFW': 'reference: NFW (1-fb), no domain (1127 (i))'}
    res = {v: [] for v in variants}
    rows = []
    for M, Ms, Re in GRID:
        S = A[(M, Ms, Re)]['S']
        h = S.halo
        rhocl = S.rhocl(RR)
        prof = {}
        # R1
        for v, dd in (('R1', B[(M, Ms, Re)]['main']), ('R1own', B[(M, Ms, Re)]['own']), ('R1lit', B[(M, Ms, Re)]['littot'])):
            rd = dd['rd']
            prof[v] = rhocl + np.where(RR < rd, dd['rho'], 0.0)
        # R2
        d = A[(M, Ms, Re)]['d']; rd = A[(M, Ms, Re)]['rd']
        prof['R2'] = np.where(RR < rd, d['rho'], rhocl)
        cc = C[(M, Ms, Re)]
        dep = np.interp(np.log(RR), np.log(cc['rr']), cc['rdep'], left=0.0, right=np.nan)
        dep = np.where(RR > cc['rr'][-1], rhocl, dep)
        dep = np.maximum(dep, 1e-6 * rhocl)       # floor for logs (hole at r_d)
        prof['R2dep'] = np.where(RR < rd, d['rho'], dep)
        Mex = max(S.Mcl(rd) - A[(M, Ms, Re)]['Mph'], 0.0)
        shell = np.where((RR >= rd) & (RR < 2 * rd), Mex / (4 * np.pi * rd * rd), 0.0) / RR  # rho ∝ 1/r, mass Mex
        prof['R2shell'] = np.where(RR < rd, d['rho'], rhocl + shell)
        prof['NFW'] = rhocl
        prof['R2_16'] = np.where(RR < 12 / 13 * SIGSTAR ** 2 / A0, d['rho'], rhocl)
        r1, r2 = 0.003 * h.r200, 0.03 * h.r200
        row = dict(M=M, Ms=Ms, Re=Re)
        for v in variants:
            fc = interp_log(RR, prof[v])
            ftot = lambda r, fc=fc: fc(r) + S.rhob(r)
            g = fit_gamma(ftot, r1, r2)
            b, rmsb = fit_gnfw(fc, h.rs)
            lc, rmsc = fit_cnfw(fc, h.rs)
            res[v].append((g, b, lc))
            row[v] = (g, b, rmsb, lc, rmsc)
        rows.append(row)

    for v in variants:
        P('### %s' % VN[v])
        P('| M200 | M* | Re | gamma_tot | beta gNFW | rms | log r_core cNFW | rms |')
        P('|---|---|---|---|---|---|---|---|')
        for row in rows:
            g, b, rb, lc, rc = row[v]
            P('| %.1e | %.1e | %.0f | %.3f | %.3f | %.3f | %.2f | %.3f |' % (row['M'], row['Ms'], row['Re'], g, b, rb, lc, rc))
        P()

    P('### Verdicts (means over the 18-point grid; C2 |beta-0.50|<=0.17/0.34, C3 |log rc-1.14|<=0.22/0.44, C4 |gamma-1.16|<=0.09/0.18)')
    P('| variant | <gamma_tot> (min-max) | C4 | <beta> (min-max) | C2 | <log r_core> (min-max) | C3 | worst |')
    P('|---|---|---|---|---|---|---|---|')
    order = {'OUI': 0, 'PARTIEL': 1, 'NON': 2}
    for v in variants:
        a = np.array(res[v])
        g, b, lc = a[:, 0], a[:, 1], a[:, 2]
        c4 = verdict(abs(g.mean() - 1.16), 0.09, 0.18)
        c2 = verdict(abs(b.mean() - 0.50), 0.17, 0.34)
        c3 = verdict(abs(lc.mean() - 1.14), 0.22, 0.44)
        worst = max([c2, c3, c4], key=lambda s: order[s])
        P('| %s | %.3f (%.3f-%.3f) | %s | %.3f (%.3f-%.3f) | %s | %.2f (%.2f-%.2f) | %s | %s |' % (
            v, g.mean(), g.min(), g.max(), c4, b.mean(), b.min(), b.max(), c2, lc.mean(), lc.min(), lc.max(), c3, worst))
    P()

    # local log-slope of the R2 charge just inside/outside the wall, and slope in 5-20 kpc
    P('### Local charge slopes (1e15 cluster): -dln rho/dln r of the charge at 5 and 10 kpc, mean over 5-20 kpc')
    P('| M* | Re | variant | s(5) | s(10) | mean 5-20 |')
    P('|---|---|---|---|---|---|')
    for Ms, Re in itertools.product(MSTARS, RES):
        for v in ('R1', 'R2', 'R2dep'):
            S = A[(1e15, Ms, Re)]['S']
            # recompute profile quickly
            d = A[(1e15, Ms, Re)]['d']; rd = A[(1e15, Ms, Re)]['rd']
            rhocl = S.rhocl(RR)
            if v == 'R1':
                dd = B[(1e15, Ms, Re)]['main']; pr = rhocl + np.where(RR < dd['rd'], dd['rho'], 0.0)
            elif v == 'R2':
                pr = np.where(RR < rd, d['rho'], rhocl)
            else:
                cc = C[(1e15, Ms, Re)]
                dep = np.interp(np.log(RR), np.log(cc['rr']), cc['rdep'], left=0.0)
                dep = np.where(RR > cc['rr'][-1], rhocl, np.maximum(dep, 1e-6 * rhocl))
                pr = np.where(RR < rd, d['rho'], dep)
            sl = -np.gradient(np.log(pr), np.log(RR))
            f = interp_log(RR, pr)
            P('| %.1e | %.0f | %s | %.2f | %.2f | %.2f |' % (Ms, Re, v, np.interp(5, RR, sl), np.interp(10, RR, sl),
                                                         -np.log(f(20.0) / f(5.0)) / np.log(4)))
    P()

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_v1128.txt'), 'w') as fh:
        fh.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
