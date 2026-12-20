"""V 1254 -- Volet A, Q1: what do the weak-lensing data demand of the activity profile lambda(r)?

Data (public, read with python3 -I):
  * Mistele et al. 2024 (ApJL 969 L3; arXiv:2406.09685) Table 1: circular velocities from KiDS-1000
    lensing, 4 baryonic-mass bins, samples All/LTG/ETG; errors stat (+) syst; no covariance public.
  * Brouwer et al. 2021 (A&A 650 A113) Fig. 3: ESD profiles of isolated lenses in 4 stellar-mass bins
    with the full covariance matrix (KiDS public release).

Models (baryons = point mass M_b, FREE in every fit so that only the SHAPE is tested):
  M0  : law forever (lambda = 1, unlimited charge)              [no wall]
  Wk  : law inside R_w, no charge beyond (Keplerian)          [wall + charge confined, or exhausted]
  Wn  : law inside R_w, unsupported dust beyond with rho ~ r^-3 continuous at R_w (NFW-like tail)
Output: chi2 tables, lower limits on R_w (Delta chi2 = 4 and 9 w.r.t. M0), and the lambda reconstruction
in the 'charge at rest' reading:  lam V'(x) - (1-lam)^2 x = y.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1254/V')
import numpy as np
from scipy.optimize import minimize_scalar
from lib1254 import *

OUT = '/home/claude/gkr/dossier_1254/V/v1_lensing_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

RW = np.array([100, 150, 200, 250, 300, 400, 500, 700, 1000, 1500, 2000.])

# ---------------------------------------------------------------- Part A: Mistele V_c
P('=== Part A: Mistele+24 circular velocities (diag errors stat+syst; indicative chi2) ===')
rows = load_mistele()
P(f'rows read: {len(rows)}')

def vmodel(R, Mb, Rw=None, mode='law'):
    rr = np.asarray(R, float)
    if mode == 'law':
        Mc = Mc_law(Mb, rr)
    else:
        Mc = Mc_wall(Mb, Rw, mode, rr)
    return np.sqrt(G * (Mb + Mc) / rr)

def fitV(R, V, e, Rw=None, mode='law'):
    f = lambda lM: np.sum(((V - vmodel(R, 10 ** lM, Rw, mode)) / e) ** 2)
    r = minimize_scalar(f, bounds=(8.5, 12.8), method='bounded', options=dict(xatol=1e-6))
    return r.fun, r.x

summaryA = []
for sample, bins in [('All', (1, 2, 3, 4)), ('LTG', (1, 2, 3, 4)), ('ETG', (2, 3, 4))]:
    for b in bins:
        R, V, es, ey = mistele_bin(rows, sample, b)
        e = np.hypot(es, ey)
        for Rmax in (1000.0, 3000.0):
            m = (R <= Rmax * 1.0001) & (R >= 30)
            if m.sum() < 4:
                continue
            c0, lM0 = fitV(R[m], V[m], e[m])
            lMe = MB_EFF[sample][b - 1]
            ratio = 10 ** (lM0 - lMe) if np.isfinite(lMe) else np.nan
            P(f'\n[{sample} bin{b}  R<= {Rmax:.0f} kpc, N={m.sum()}]  M0 (law forever): chi2={c0:.2f}, '
              f'best log Mb={lM0:.2f} (published Mb,eff {lMe}; ratio {ratio:.2f})')
            # fixed published Mb : mean V_obs/V_law
            if np.isfinite(lMe):
                vr = V[m] / vmodel(R[m], 10 ** lMe)
                P(f'   with published Mb,eff: <V_obs/V_law> = {np.average(vr, weights=1/e[m]**2):.3f}; '
                  f'per R: ' + ' '.join(f'{x:.2f}' for x in vr))
            lim = {}
            for mode in ('kep', 'nfw'):
                cs = []
                for Rw in RW:
                    c, lM = fitV(R[m], V[m], e[m], Rw, mode)
                    cs.append(c)
                cs = np.array(cs)
                d = cs - c0
                P(f'   {mode}: Delta chi2(R_w) = ' + ' '.join(f'{int(x)}:{y:+.1f}' for x, y in zip(RW, d)))
                for thr in (4, 9):
                    # smallest R_w with d < thr, interpolated in log R
                    ok = np.where(d < thr)[0]
                    if len(ok) == 0:
                        lim[(mode, thr)] = np.inf
                    else:
                        i = ok[0]
                        if i == 0:
                            lim[(mode, thr)] = RW[0]
                        else:
                            # log-interp between RW[i-1] (d>=thr) and RW[i]
                            t = (d[i - 1] - thr) / (d[i - 1] - d[i])
                            lim[(mode, thr)] = 10 ** (np.log10(RW[i - 1]) + t * (np.log10(RW[i]) - np.log10(RW[i - 1])))
            P(f'   lower limit on R_w: kep {lim[("kep",4)]:.0f} (2sig) / {lim[("kep",9)]:.0f} (3sig) kpc ; '
              f'nfw tail {lim[("nfw",4)]:.0f} / {lim[("nfw",9)]:.0f} kpc')
            summaryA.append((sample, b, Rmax, c0, m.sum(), lim[('kep', 4)], lim[('kep', 9)], lim[('nfw', 4)], lim[('nfw', 9)]))

P('\nSummary A (sample, bin, Rmax, chi2_M0/N, Rw_min kep 2s/3s, nfw 2s/3s):')
for s in summaryA:
    P(f'  {s[0]} {s[1]} {s[2]:.0f}: {s[3]:.1f}/{s[4]}  kep {s[5]:.0f}/{s[6]:.0f}  nfw {s[7]:.0f}/{s[8]:.0f}')

# ---------------------------------------------------------------- Part B: Brouwer ESD, full covariance
P('\n=== Part B: Brouwer+21 Fig.3 ESD (isolated lenses, 4 stellar-mass bins, full covariance) ===')
Rb, ESD, ERR, C, mins = load_brouwer_fig3()
n = len(Rb)
P('R (kpc):', ' '.join(f'{x:.0f}' for x in Rb))
P('diag check sqrt(C)/err - 1 max:', np.max(np.abs(np.sqrt(np.diag(C)) / ERR.ravel() - 1)))
em = ESDModel()

def esd_model(Mb, Rw, mode, Rsel):
    if mode == 'law':
        f = lambda r: Mc_law(Mb, r)
    else:
        f = lambda r: Mc_wall(Mb, Rw, mode, r)
    return em.esd(Rsel, Mb, f)

def fitE(b, sel, Rw=None, mode='law'):
    Cb = C[b * n:(b + 1) * n, b * n:(b + 1) * n][np.ix_(sel, sel)]
    Ci = np.linalg.inv(Cb)
    d = ESD[b][sel]
    def f(lM):
        r = d - esd_model(10 ** lM, Rw, mode, Rb[sel])
        return r @ Ci @ r
    r = minimize_scalar(f, bounds=(9.0, 12.5), method='bounded', options=dict(xatol=1e-4))
    return r.fun, r.x

summaryB = []
for b in range(4):
    for Rmax in (300.0, 1000.0, 3000.0):
        sel = np.where(Rb <= Rmax * 1.05)[0]
        c0, lM0 = fitE(b, sel)
        P(f'\n[Brouwer bin{b+1} (log M* >= {mins[b]:.1f}), R <= {Rmax:.0f} kpc, N={len(sel)}] '
          f'M0: chi2={c0:.2f}, best log Mb={lM0:.2f}')
        lim = {}
        for mode in ('kep', 'nfw'):
            ds = []
            for Rw in RW:
                if Rw > Rmax * 1.5:
                    ds.append(0.0); continue
                c, _ = fitE(b, sel, Rw, mode)
                ds.append(c - c0)
            ds = np.array(ds)
            P(f'   {mode}: Delta chi2(R_w) = ' + ' '.join(f'{int(x)}:{y:+.1f}' for x, y in zip(RW, ds)))
            for thr in (4, 9):
                ok = np.where(ds < thr)[0]
                i = ok[0]
                if i == 0:
                    lim[(mode, thr)] = RW[0]
                else:
                    t = (ds[i - 1] - thr) / (ds[i - 1] - ds[i])
                    lim[(mode, thr)] = 10 ** (np.log10(RW[i - 1]) + t * (np.log10(RW[i]) - np.log10(RW[i - 1])))
        P(f'   lower limit on R_w: kep {lim[("kep",4)]:.0f}/{lim[("kep",9)]:.0f} kpc ; nfw {lim[("nfw",4)]:.0f}/{lim[("nfw",9)]:.0f} kpc')
        summaryB.append((b + 1, Rmax, c0, len(sel), lM0, lim[('kep', 4)], lim[('kep', 9)], lim[('nfw', 4)], lim[('nfw', 9)]))

P('\nSummary B (bin, Rmax, chi2_M0/N, logMb, Rw_min kep 2s/3s, nfw 2s/3s):')
for s in summaryB:
    P(f'  bin{s[0]} {s[1]:.0f}: {s[2]:.1f}/{s[3]}  logMb {s[4]:.2f}  kep {s[5]:.0f}/{s[6]:.0f}  nfw {s[7]:.0f}/{s[8]:.0f}')

# ---------------------------------------------------------------- Part C: lambda reconstruction
P('\n=== Part C: lambda(R) in the "charge at rest" reading, Mistele All bins, Mb = Mb,eff x f ===')
P('lam V\'(x) - (1-lam)^2 x = y ; data above the law -> lam < 1 root ; data at/below law -> lam = 1 allowed.')
for f in (1.0, 1.3, 1.6):
    P(f'\n-- baryonic mass factor f = {f} (hot gas / M/L uncertainty) --')
    for b in (1, 2, 3, 4):
        R, V, es, ey = mistele_bin(rows, 'All', b)
        e = np.hypot(es, ey)
        m = (R >= 50) & (R <= 1000)
        Mb = f * 10 ** MB_EFF['All'][b - 1]
        y = G * Mb / R[m] ** 2 / A0
        line = []
        for k in range(m.sum()):
            Vk = V[m][k]; ek = e[m][k]; Rk = R[m][k]
            x_hi = ((Vk + 2 * ek) ** 2 / Rk) / A0 - y[k]     # 2 sigma high
            x_c = (Vk ** 2 / Rk) / A0 - y[k]
            x_lo = (max(Vk - 2 * ek, 0) ** 2 / Rk) / A0 - y[k]
            xl = x_law(y[k])
            lam_c = 1.0 if x_c <= xl else float(lam_from_xy(np.array([x_c]), np.array([y[k]]))[0])
            lam_min = 1.0 if x_hi <= xl else float(lam_from_xy(np.array([x_hi]), np.array([y[k]]))[0])
            lam1ok = x_lo <= xl
            line.append(f'{Rk:.0f}:{lam_c:.2f}[{lam_min:.2f}]{"" if lam1ok else "*"}')
        P(f'  bin{b}: ' + '  '.join(line))
P('format R:lam_central[lam_min at 2 sigma]; * = lam=1 excluded at 2 sigma (data above law beyond 2 sigma)')

# what an intermediate lambda would do: V at 300 kpc and 1 Mpc for the All bins, lam in {0.95,0.9,0.7,0.5,0.3}
P('\n=== Part D: rotation speed implied by a uniform partial activity lam (charge at rest, enough charge) ===')
for b in (1, 4):
    Mb = 10 ** MB_EFF['All'][b - 1]
    for Rk in (100., 300., 1000.):
        y = G * Mb / Rk ** 2 / A0
        s = []
        for lam in (1.0, 0.95, 0.9, 0.8, 0.7, 0.5, 0.3):
            x = x_partial(np.array([y]), lam)[0]
            s.append(f'{lam}:{np.sqrt((x + y) * A0 * Rk):.0f}')
        P(f'  bin{b} R={Rk:.0f} kpc: V(lam) km/s  ' + ' '.join(s))
P('(observed All bins: ~136 (bin1) and ~259 (bin4) km/s, flat)')

open(OUT, 'w').write('\n'.join(out) + '\n')
