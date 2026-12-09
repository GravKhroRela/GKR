"""Study 1085, independent verifier V.
Burkert fits of the GKR-law halo and of the observed halo on SPARC.
Data are read as plain text only. Outputs go to the V/ folder.
"""
import os, json, glob
import numpy as np
from scipy.optimize import brentq, minimize_scalar

OUT = os.path.dirname(os.path.abspath(__file__))
DATA = 'data/sparc'
A0 = 1.132e-10                      # m/s^2
KPC = 3.0857e19                     # m
G_PC = 4.30091e-3                   # pc Msun^-1 (km/s)^2
G_SI = 6.674e-11
MSUN = 1.989e30
PC = 3.0857e16

# ---------------------------------------------------------------- the law
def law_G(s):
    """U1'(p)/a0 - p/a0 as a function of s = sqrt(1 - p/a0), s in (0,1]."""
    x = 1.0 - s * s
    h = 4.0 * (2 + s) / (3.0 * (1 + s) ** 2) - 0.5
    fprime = 2 * x * h + x * x * 2.0 * (3 + s) / (3.0 * s * (1 + s) ** 3)
    return fprime - x

def U1(p):
    s = np.sqrt(1 - p / A0)
    return p * p * (4 * (2 + s) / (3 * (1 + s) ** 2) - 0.5)

def phantom(gb):
    """phantom field p >= 0 solving U1'(p) - p = gb (gb > 0); odd extension for gb < 0."""
    if gb == 0:
        return 0.0
    y = abs(gb) / A0
    s = brentq(lambda s: law_G(s) - y, 1e-14, 1.0, xtol=1e-15, rtol=1e-13)
    return np.sign(gb) * A0 * (1 - s * s)

def law_checks():
    res = {}
    res['U1(a0)/a0^2'] = float(U1(A0) / A0 ** 2)
    # monotonicity of G(s) in s (should decrease from +inf to 0)
    ss = np.linspace(1e-6, 1, 200001)
    Gs = law_G(ss)
    res['G_monotone_decreasing_in_s'] = bool(np.all(np.diff(Gs) < 0))
    gbs = np.logspace(-4, 3, 300) * A0
    p = np.array([phantom(g) for g in gbs])
    g_law = gbs + p
    g_simple = gbs / 2 + np.sqrt(gbs ** 2 / 4 + A0 * gbs)
    dev = g_law / g_simple - 1
    res['max_abs_dev_vs_simple'] = float(np.max(np.abs(dev)))
    res['gb_over_a0_at_max_dev'] = float(gbs[np.argmax(np.abs(dev))] / A0)
    res['dev_sign_at_max'] = float(dev[np.argmax(np.abs(dev))])
    res['p_over_sqrt(a0 gb)_at_gb=1e-4a0'] = float(p[0] / np.sqrt(A0 * gbs[0]))
    res['p_over_a0_at_gb=1e3a0'] = float(p[-1] / A0)
    return res

# ---------------------------------------------------------------- data
def read_table():
    lines = open(os.path.join(DATA, 'SPARC_Lelli2016c.mrt')).read().splitlines()
    dash = [i for i, l in enumerate(lines) if l.startswith('-----')]
    rows = {}
    for l in lines[dash[-1] + 1:]:
        if len(l.strip()) == 0:
            continue
        # byte offsets in the header do not match the lines (shifted); split on whitespace instead
        t = l.split()
        name = t[0]
        v = [float(z) for z in t[1:18]]
        rows[name] = dict(T=int(v[0]), D=v[1], Inc=v[4], L=v[6], Reff=v[8], SBeff=v[9],
                          Rdisk=v[10], SBdisk=v[11], MHI=v[12], Q=int(v[16]))
    return rows

def read_rotmod(name):
    a = np.loadtxt(os.path.join(DATA, 'rotmod', name + '_rotmod.dat'), comments='#')
    a = np.atleast_2d(a)
    return dict(r=a[:, 0], vobs=a[:, 1], ev=a[:, 2], vgas=a[:, 3], vdisk=a[:, 4], vbul=a[:, 5])

# ---------------------------------------------------------------- Burkert
def burkert_shape(r_kpc, r0_kpc):
    """V^2 / (rho0 [Msun/pc^3]) in (km/s)^2, for Burkert with core radius r0."""
    x = r_kpc / r0_kpc
    m = np.pi * (r0_kpc * 1e3) ** 3 * (np.log(1 + x * x) + 2 * np.log(1 + x) - 2 * np.arctan(x))
    return G_PC * m / (r_kpc * 1e3)

LOGR0_MIN, LOGR0_MAX = -1.5, 2.5     # allowed r0 range: 0.03 to 316 kpc

def fit_burkert(r, y, w):
    """Weighted LS fit of y = V_h^2 with Burkert; rho0 profiled out analytically (rho0 >= 0)."""
    def prof(lr0):
        b = burkert_shape(r, 10 ** lr0)
        rho = max(np.sum(w * b * y) / np.sum(w * b * b), 1e-12)
        return np.sum(w * (y - rho * b) ** 2), rho
    grid = np.arange(LOGR0_MIN, LOGR0_MAX + 1e-9, 0.01)
    chi = np.array([prof(g)[0] for g in grid])
    i = int(np.argmin(chi))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    if hi > lo:
        m = minimize_scalar(lambda g: prof(g)[0], bounds=(lo, hi), method='bounded',
                            options=dict(xatol=1e-5))
        lr0 = m.x if m.fun <= chi[i] else grid[i]
    else:
        lr0 = grid[i]
    c2, rho0 = prof(lr0)
    n = len(r)
    dof = max(n - 2, 1)
    scale = max(c2 / dof, 1e-30)      # rescale so Delta chi2 = 1 is meaningful for law and data alike
    dchi = (chi - c2) / scale
    inside = grid[dchi <= 1.0]
    lo1, hi1 = inside.min(), inside.max()
    edge = (lr0 - LOGR0_MIN < 0.05) or (LOGR0_MAX - lr0 < 0.05)
    open_ci = (lo1 <= LOGR0_MIN + 1e-9) or (hi1 >= LOGR0_MAX - 1e-9)
    width = hi1 - lo1
    flag = bool(edge or open_ci or width > 1.0)
    r0 = 10 ** lr0
    return dict(log_r0=float(lr0), log_rho0=float(np.log10(rho0)),
                log_rho0r0=float(np.log10(rho0 * r0 * 1e3)),
                chi2=float(c2), redchi2=float(c2 / dof), ci_log_r0=[float(lo1), float(hi1)],
                edge=bool(edge), open_ci=bool(open_ci), flag=flag)

# ---------------------------------------------------------------- per galaxy
def process(rows, yd, yb):
    out = []
    for name, t in rows.items():
        d = read_rotmod(name)
        r, vobs, ev = d['r'], d['vobs'], d['ev']
        vbar2 = d['vgas'] * np.abs(d['vgas']) + yd * d['vdisk'] * np.abs(d['vdisk']) \
            + yb * d['vbul'] * np.abs(d['vbul'])
        gb = vbar2 * 1e6 / (r * KPC)
        p = np.array([phantom(g) for g in gb])
        vlaw2 = (gb + p) * r * KPC / 1e6
        w = 1.0 / (2 * vobs * ev) ** 2
        h_law = vlaw2 - vbar2
        h_dat = vobs ** 2 - vbar2
        fl = fit_burkert(r, h_law, w)
        fd = fit_burkert(r, h_dat, w)
        vlast = np.median(vobs[-3:])
        if vlast < 100:
            cls = 'dwarf'
        elif t['SBdisk'] < 100:
            cls = 'LSB'
        else:
            cls = 'HSB'
        Mb = 0.5 * t['L'] * 1e9 + 1.33 * t['MHI'] * 1e9
        # halo field maximum of the fitted law halo vs a0 (diagnostic)
        out.append(dict(name=name, Q=t['Q'], Inc=t['Inc'], cls=cls, logMb=float(np.log10(Mb)),
                        logSBeff=float(np.log10(t['SBeff'])) if t['SBeff'] > 0 else np.nan,
                        logRdisk=float(np.log10(t['Rdisk'])) if t['Rdisk'] > 0 else np.nan,
                        npts=int(len(r)), max_p_over_a0=float(np.max(p) / A0),
                        law=fl, data=fd))
    return out

# ---------------------------------------------------------------- statistics
def ols(x, y):
    x, y = np.asarray(x), np.asarray(y)
    m = np.isfinite(x) & np.isfinite(y)
    x, y = x[m], y[m]
    X = np.vstack([np.ones_like(x), x]).T
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    s2 = res @ res / (len(x) - 2)
    cov = s2 * np.linalg.inv(X.T @ X)
    return float(beta[1]), float(np.sqrt(cov[1, 1])), float(beta[0]), int(len(x))

def summarize(gals, rng_seed=1085, nboot=5000):
    rng = np.random.default_rng(rng_seed)
    ok = [g for g in gals if not g['law']['flag'] and not g['data']['flag']]
    res = dict(n_total=len(gals), n_both_ok=len(ok),
               n_flag_law=sum(g['law']['flag'] for g in gals),
               n_flag_data=sum(g['data']['flag'] for g in gals))
    def arr(gs, k, which):
        return np.array([g[which][k] for g in gs])
    for setname, gs in [('ok', ok), ('all', gals)]:
        R = {}
        lm = np.array([g['logMb'] for g in gs]); ls = np.array([g['logSBeff'] for g in gs])
        lrd = np.array([g['logRdisk'] for g in gs])
        for which in ('law', 'data'):
            y = arr(gs, 'log_rho0r0', which); lr = arr(gs, 'log_r0', which)
            sM = ols(lm, y); sS = ols(ls, y); sR = ols(lrd, lr)
            R[which] = dict(median_log_rho0r0=float(np.median(y)), mean=float(np.mean(y)),
                            std=float(np.std(y, ddof=1)),
                            mad_sigma=float(1.4826 * np.median(np.abs(y - np.median(y)))),
                            slope_logMb=sM[0], se_logMb=sM[1], icpt_logMb=sM[2],
                            slope_logSBeff=sS[0], se_logSBeff=sS[1],
                            slope_logr0_vs_logRd=sR[0], se_logr0_vs_logRd=sR[1],
                            median_log_r0=float(np.median(lr)))
        d = arr(gs, 'log_rho0r0', 'law') - arr(gs, 'log_rho0r0', 'data')
        dr = arr(gs, 'log_r0', 'law') - arr(gs, 'log_r0', 'data')
        R['paired'] = dict(median_diff_log_rho0r0=float(np.median(d)),
                           mean_diff=float(np.mean(d)), std_diff=float(np.std(d, ddof=1)),
                           median_diff_log_r0=float(np.median(dr)))
        bycls = {}
        for c in ('dwarf', 'LSB', 'HSB'):
            idx = np.array([g['cls'] == c for g in gs])
            if idx.sum():
                bycls[c] = dict(n=int(idx.sum()), median_diff_log_rho0r0=float(np.median(d[idx])),
                                median_diff_log_r0=float(np.median(dr[idx])),
                                median_law=float(np.median(arr(gs, 'log_rho0r0', 'law')[idx])),
                                median_data=float(np.median(arr(gs, 'log_rho0r0', 'data')[idx])))
        R['by_class'] = bycls
        # bootstrap over galaxies
        yl = arr(gs, 'log_rho0r0', 'law'); yd = arr(gs, 'log_rho0r0', 'data')
        n = len(gs)
        bM, bS, bmed = [], [], []
        for _ in range(nboot):
            k = rng.integers(0, n, n)
            bM.append(ols(lm[k], yl[k])[0] - ols(lm[k], yd[k])[0])
            bS.append(ols(ls[k], yl[k])[0] - ols(ls[k], yd[k])[0])
            bmed.append(np.median(yl[k] - yd[k]))
        bM, bS, bmed = map(np.array, (bM, bS, bmed))
        diffM = R['law']['slope_logMb'] - R['data']['slope_logMb']
        diffS = R['law']['slope_logSBeff'] - R['data']['slope_logSBeff']
        R['boot'] = dict(slope_diff_logMb=float(diffM), sd_slope_diff_logMb=float(bM.std(ddof=1)),
                         ci95_slope_diff_logMb=[float(np.percentile(bM, 2.5)), float(np.percentile(bM, 97.5))],
                         slope_diff_logSBeff=float(diffS), sd_slope_diff_logSBeff=float(bS.std(ddof=1)),
                         sd_median_diff=float(bmed.std(ddof=1)))
        # verdict
        level_ok = abs(R['paired']['median_diff_log_rho0r0']) <= 0.1
        level_bad = abs(R['paired']['median_diff_log_rho0r0']) > 0.2
        slope_ok = abs(diffM) <= 2 * R['boot']['sd_slope_diff_logMb']
        # also the naive (independent-SE) compatibility
        se_naive = np.hypot(R['law']['se_logMb'], R['data']['se_logMb'])
        R['slope_compat_naive_2sigma'] = bool(abs(diffM) <= 2 * se_naive)
        if level_ok and slope_ok:
            v = 'OUI'
        elif level_bad and not slope_ok:
            v = 'NON'
        elif level_bad:
            v = 'NON (level > 0.2 dex)'
        elif not slope_ok and level_ok:
            v = 'PARTIEL/NON ambiguous (level agrees, slopes incompatible)'
        elif not slope_ok:
            v = 'NON (slopes incompatible, level 0.1-0.2 dex)'
        else:
            v = 'PARTIEL (slopes agree, level 0.1-0.2 dex)'
        R['verdict'] = dict(level_ok=bool(level_ok), level_bad=bool(level_bad), slope_ok=bool(slope_ok),
                            verdict=v)
        res[setname] = R
    return res

def analytic():
    xs = np.linspace(0.01, 10, 2000001)
    gx = np.pi * (np.log(1 + xs ** 2) + 2 * np.log(1 + xs) - 2 * np.arctan(xs)) / xs ** 2
    i = np.argmax(gx)
    c = gx[i]                                  # g_max = c G rho0 r0
    unit = MSUN / PC ** 2                      # kg/m^2 per Msun/pc^2
    rr_a0 = A0 / (c * G_SI) / unit
    rr_028 = 0.28 * A0 / (c * G_SI) / unit
    sigmaM = A0 / (2 * np.pi * G_SI) / unit
    x1 = 1.0
    m_r0 = np.pi * (np.log(2) + 2 * np.log(2) - 2 * np.arctan(1))
    # level from Donato 2.15: g_max/a0
    g215 = c * G_SI * 10 ** 2.15 * unit / A0
    return dict(x_max=float(xs[i]), gmax_over_G_rho0_r0=float(c),
                M_r0_over_rho0_r0cube=float(m_r0),
                log_rho0r0_for_gmax_a0=float(np.log10(rr_a0)), rho0r0_for_gmax_a0=float(rr_a0),
                log_rho0r0_for_gmax_0p28a0=float(np.log10(rr_028)),
                gmax_over_a0_at_log2p15=float(g215),
                SigmaM_a0_over_2piG_Msun_pc2=float(sigmaM), log_SigmaM=float(np.log10(sigmaM)),
                central_column_over_rho0r0=float(np.pi / 2))

if __name__ == '__main__':
    results = dict(law_checks=law_checks(), analytic=analytic())
    rows = read_table()
    results['n_table'] = len(rows)
    main = {k: v for k, v in rows.items() if v['Q'] < 3 and v['Inc'] >= 30}
    variants = {}
    for vname, fac in [('nominal', 1.0), ('ups_minus0.1dex', 10 ** -0.1), ('ups_plus0.1dex', 10 ** 0.1)]:
        for sname, sample in [('main', main), ('all175', rows)]:
            gals = process(sample, 0.5 * fac, 0.7 * fac)
            key = f'{sname}_{vname}'
            variants[key] = summarize(gals)
            with open(os.path.join(OUT, f'v1085_galaxies_{key}.csv'), 'w') as fh:
                fh.write('name,cls,Q,Inc,logMb,logSBeff,logRdisk,npts,max_p_over_a0,'
                         'law_log_rho0r0,law_log_r0,law_redchi2,law_flag,'
                         'data_log_rho0r0,data_log_r0,data_redchi2,data_flag\n')
                for g in gals:
                    fh.write(f"{g['name']},{g['cls']},{g['Q']},{g['Inc']},{g['logMb']:.4f},{g['logSBeff']:.4f},"
                             f"{g['logRdisk']:.4f},{g['npts']},{g['max_p_over_a0']:.4f},"
                             f"{g['law']['log_rho0r0']:.4f},{g['law']['log_r0']:.4f},{g['law']['redchi2']:.4g},{int(g['law']['flag'])},"
                             f"{g['data']['log_rho0r0']:.4f},{g['data']['log_r0']:.4f},{g['data']['redchi2']:.4g},{int(g['data']['flag'])}\n")
            print(key, 'n=', len(gals))
    results['variants'] = variants
    json.dump(results, open(os.path.join(OUT, 'v1085_results.json'), 'w'), indent=1)
    print(json.dumps(results['law_checks'], indent=1))
    print(json.dumps(results['analytic'], indent=1))
    for k, v in variants.items():
        for s in ('ok', 'all'):
            R = v[s]
            print(f"{k:28s} {s:3s} n_ok={v['n_both_ok']:3d}/{v['n_total']} "
                  f"law med={R['law']['median_log_rho0r0']:.3f} sd={R['law']['std']:.3f} sM={R['law']['slope_logMb']:.3f}+-{R['law']['se_logMb']:.3f} sS={R['law']['slope_logSBeff']:.3f} | "
                  f"data med={R['data']['median_log_rho0r0']:.3f} sd={R['data']['std']:.3f} sM={R['data']['slope_logMb']:.3f}+-{R['data']['se_logMb']:.3f} sS={R['data']['slope_logSBeff']:.3f} | "
                  f"dmed={R['paired']['median_diff_log_rho0r0']:.3f} dslopeM={R['boot']['slope_diff_logMb']:.3f}+-{R['boot']['sd_slope_diff_logMb']:.3f} -> {R['verdict']['verdict']}")
