"""X-COP: C1 (state per radius) and C2 (level)."""
import os, sys, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from gkr_core import (G, A0, NFW, hern_M, hern_rho, RE_TO_A, q_phantom, rho_phantom,
                      Ep0, Ep1, Delta, U1)

F = '/home/claude/depot_gkr/data/astro/content/07_clusters_groups_xcop/xcop_eckert19.csv'
rows = [r for r in csv.DictReader(l for l in open(F) if not l.startswith('#'))]
M_BCG, A_BCG = 1e12, 30.0 * RE_TO_A
FSTAR500, FSTAR200 = 0.012, 0.010
FB, YB = 0.156, {'R500': 0.94, 'R200': 0.96}
LAW_LO, LAW_HI = 1 / 1.3, 1.3
RAD = [('0.1R500', 0.1), ('0.2R500', 0.2), ('0.5R500', 0.5), ('R500', 1.0), ('R200', None)]


def model(r, beta):
    R500 = float(r['R500_Mpc']) * 1e3; R200 = float(r['R200_Mpc']) * 1e3
    n = NFW(float(r['MHSE200']) * 1e14, R200, float(r['c200']))
    fg5, fg2 = float(r['fgas500']), float(r['fgas200'])
    bout = np.log(fg2 / fg5) / np.log(R200 / R500)
    M500 = n.M(R500); M200 = n.M(R200)
    fs5 = (FSTAR500 * M500 - hern_M(R500, M_BCG, A_BCG)) / M500
    fs2 = (FSTAR200 * M200 - hern_M(R200, M_BCG, A_BCG)) / M200
    sout = np.log(fs2 / fs5) / np.log(R200 / R500)

    def frac(x, f5, bin_, bout_):
        # power law f = f5 (x/R500)^b, b = bin inside, bout outside; returns f and dlnf/dlnr
        b = bin_ if x <= R500 else bout_
        return f5 * (x / R500)**b, b

    def baryons(x):
        Mt, rt = n.M(x), n.rho(x)
        fg, bg = frac(x, fg5, beta, bout)
        fs, bs = frac(x, fs5, 0.0, sout)
        Mg = fg * Mt; rg = fg * (rt + bg * Mt / (4 * np.pi * x**3))
        Ms = fs * Mt + hern_M(x, M_BCG, A_BCG)
        rs_ = fs * (rt + bs * Mt / (4 * np.pi * x**3)) + hern_rho(x, M_BCG, A_BCG)
        return Mt, rt, Mg + Ms, rg + rs_
    return R500, R200, baryons


def analyse(r, beta):
    R500, R200, bar = model(r, beta)
    out = []
    for lab, k in RAD:
        x = R200 if k is None else k * R500
        Mt, rt, Mb, rb = bar(x)
        gb = G * Mb / x**2
        qf = q_phantom(gb)[0]
        rf = rho_phantom(x, qf, gb, rb)
        Mlaw = Mb + qf * x**2 / G
        qd = G * (Mt - Mb) / x**2; rd = rt - rb
        forced = qd >= A0
        e0 = np.inf if forced else Ep0(np.array([qd]), rd)[0]
        e1 = Ep1(np.array([qf]), rf)[0]
        dd = np.inf if forced else Delta(np.array([qd]), rd)[0]
        df = Delta(np.array([qf]), rf)[0]
        ratio = Mt / Mlaw
        obs = 'above' if ratio > LAW_HI else ('below' if ratio < LAW_LO else 'law')
        out.append(dict(rad=lab, r=x, Mt=Mt, Mb=Mb, fb=Mb / Mt, ratio=ratio, obs=obs, qd=qd, qd_a0=qd / A0,
                        forced=forced, e0=e0, np_stable=e0 >= 0, qf=qf, rf=rf, e1=e1, p_stable=e1 <= 0,
                        dd=dd, df=df, rd=rd))
    return out


if __name__ == '__main__':
    L = []
    for beta in (0.0, 0.4):
        L.append(f"\n### X-COP, beta = {beta}\n")
        L.append("| cluster | radius | r [kpc] | M_b/M_obs | M_obs/M_law | obs | q_d/a0 | E'(0)_d | NP stable | q_phi/a0 | E'(1)_phi | P stable | Delta_d | Delta_phi |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        cnt = {lab: 0 for lab, _ in RAD}
        npst = {lab: 0 for lab, _ in RAD}
        abv = {lab: 0 for lab, _ in RAD}
        ratios = {lab: [] for lab, _ in RAD}
        for r in rows:
            for d in analyse(r, beta):
                e0s = 'forced' if d['forced'] else f"{d['e0']:.2e}"
                dds = 'inf' if d['forced'] else f"{d['dd']:.2e}"
                L.append(f"| {r['name']} | {d['rad']} | {d['r']:.0f} | {d['fb']:.3f} | {d['ratio']:.2f} | {d['obs']} | {d['qd_a0']:.2f} | {e0s} | "
                         f"{'Y' if d['np_stable'] else 'N'} | {d['qf']/A0:.3f} | {d['e1']:.2e} | {'Y' if d['p_stable'] else 'N'} | {dds} | {d['df']:.2e} |")
                ok = d['obs'] == 'above' and d['np_stable']
                cnt[d['rad']] += ok; npst[d['rad']] += d['np_stable']; abv[d['rad']] += d['obs'] == 'above'
                ratios[d['rad']].append(d['ratio'])
        L.append("\nC1 summary (count of 12 clusters):\n")
        L.append("| radius | above | NP stable | above AND NP stable | M_obs/M_law mean ± std [min, max] |")
        L.append("|---|---|---|---|---|")
        for lab, _ in RAD:
            a = np.array(ratios[lab])
            L.append(f"| {lab} | {abv[lab]}/12 | {npst[lab]}/12 | {cnt[lab]}/12 | {a.mean():.2f} ± {a.std(ddof=1):.2f} [{a.min():.2f}, {a.max():.2f}] |")
    # C2
    L.append("\n### C2: M_dyn/M_HSE = (f_gas + f_*)/(f_b,cos Y_b)\n")
    L.append("| cluster | M500 [1e14] | ratio R500 | ratio R200 | M_law/M_obs(R500) beta=0 |")
    L.append("|---|---|---|---|---|")
    r5, r2, m5, m2, lawr = [], [], [], [], []
    for r in rows:
        a = (float(r['fgas500']) + FSTAR500) / (FB * YB['R500'])
        b = (float(r['fgas200']) + FSTAR200) / (FB * YB['R200'])
        d = analyse(r, 0.0)
        r5.append(a); r2.append(b); m5.append(float(r['MHSE500'])); m2.append(float(r['MHSE200']))
        lawr.append(1 / d[3]['ratio'])
        L.append(f"| {r['name']} | {float(r['MHSE500']):.2f} | {a:.3f} | {b:.3f} | {1/d[3]['ratio']:.3f} |")
    for lab, v, m in (('R500', r5, m5), ('R200', r2, m2)):
        v = np.array(v); lm = np.log10(np.array(m) * 1e14)
        sl, ic = np.polyfit(lm, v, 1)
        res = v - (sl * lm + ic); se = np.sqrt(np.sum(res**2) / (len(v) - 2) / np.sum((lm - lm.mean())**2))
        L.append(f"\n{lab}: mean = {v.mean():.3f} ± {v.std(ddof=1):.3f} (std), median {np.median(v):.3f}; slope d(ratio)/dlog10 M = {sl:+.3f} ± {se:.3f} per dex")
        # without A2319 (strong non-thermal pressure)
        mk = np.array([r['name'] != 'A2319' for r in rows])
        L.append(f"  without A2319: mean = {v[mk].mean():.3f} ± {v[mk].std(ddof=1):.3f}")
    lw = np.array(lawr)
    L.append(f"\nLaw (beta=0) M_law/M_HSE at R500: {lw.mean():.3f} ± {lw.std(ddof=1):.3f}")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'xcop_out.md'), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(l for l in L if not l.startswith('| A') and not l.startswith('| R') and not l.startswith('| Z')))
