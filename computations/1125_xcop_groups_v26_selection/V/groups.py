"""Gastaldello+07 groups: NFW conversion, C3 contradictions over 8 variants, C4 transition mass."""
import os, sys, csv, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from gkr_core import (G, A0, NFW, hern_M, hern_rho, RE_TO_A, q_phantom, rho_phantom,
                      Ep0, Ep1, Delta, RHO_CRIT0)

F = '/home/claude/depot_gkr/data/web/gastaldello07_table4.csv'
rows = [r for r in csv.DictReader(l for l in open(F) if not l.startswith('#'))]
LAW_LO, LAW_HI = 1 / 1.3, 1.3
RADS = [0.05, 0.1, 0.2, 0.5, 1.0]
ZMODE = sys.argv[1] if len(sys.argv) > 1 else 'implied'
TOTAL_MODE = os.environ.get('GKR_TOTAL', 'nfw')
VARIANTS = list(itertools.product((0.0, 0.4), (0.6, 1.0), (0.67, 1.5)))


def setup(r):
    D, c, rD, MD = float(r['Delta']), float(r['c_D']), float(r['r_D_kpc']), float(r['M_D_1e13']) * 1e13
    n = NFW(MD, rD, c)
    Mdef = D * RHO_CRIT0 * 4 / 3 * np.pi * rD**3
    rhoc = RHO_CRIT0 * (MD / Mdef if ZMODE == 'implied' else 1.0)   # rho_crit(z) implied by (Delta, r_D, M_D)
    R500 = n.r_delta(500, rhoc); M500 = n.M(R500)
    R200 = n.r_delta(200, rhoc); c200 = R200 / n.rs
    return dict(n=n, rD=rD, R500=R500, M500=M500, R200=R200, M200=n.M(R200), c200=c200,
                c500=R500 / n.rs, MD_check=MD / Mdef, fD=float(r['fgas_D']), LK=float(r['LK_1e11']) * 1e11)


def point(s, x, beta, ups, refac):
    n = s['n']
    Ms = ups * s['LK']; Re = 4.0 * (Ms / 1e11)**0.8 * refac; a = Re * RE_TO_A
    Mt, rt = n.M(x), n.rho(x)
    if TOTAL_MODE == 'nfw_plus_stars':   # sensitivity: published NFW = dark component only, stars added
        Mt, rt = Mt + hern_M(x, Ms, a), rt + hern_rho(x, Ms, a)
    fg = s['fD'] * (x / s['rD'])**beta
    Mg = fg * Mt; rg = fg * (rt + beta * Mt / (4 * np.pi * x**3))
    Mb = Mg + hern_M(x, Ms, a); rb = rg + hern_rho(x, Ms, a)
    gb = G * Mb / x**2
    qf = q_phantom(gb)[0]; rf = rho_phantom(x, qf, gb, rb)
    Mlaw = Mb + qf * x**2 / G
    qd = G * (Mt - Mb) / x**2; rd = rt - rb
    forced = qd >= A0
    e0 = np.inf if forced else Ep0(np.array([qd]), rd)[0]
    e1 = Ep1(np.array([qf]), rf)[0]
    ratio = Mt / Mlaw
    obs = 'above' if ratio > LAW_HI else ('below' if ratio < LAW_LO else 'law')
    nps, ps = e0 >= 0, e1 <= 0
    dd = np.inf if forced else Delta(np.array([qd]), rd)[0]
    df = Delta(np.array([qf]), rf)[0]
    # contradiction types (protocol)
    ctype = ''
    if obs == 'above' and not nps:
        ctype = 'A'          # above law although NP unstable (v26 would impose the law)
    elif obs == 'law' and (not ps) and nps:
        ctype = 'L'          # at law although P unstable and NP stable
    elif obs == 'below' and ps and not nps:
        ctype = 'B'          # below law although only P stable (missing charge)
    return dict(ratio=ratio, obs=obs, nps=nps, ps=ps, e0=e0, e1=e1, dd=dd, df=df, ctype=ctype,
                qd=qd, qf=qf, rd=rd, rf=rf, Mb=Mb, Mt=Mt, Ms=Ms, Re=Re, forced=forced)


if __name__ == '__main__':
    L = []
    S = {r['name']: setup(r) for r in rows}
    L.append("### Group NFW conversion (rho_crit: " + ZMODE + ", h = 0.7)\n")
    L.append("| group | Delta | c_D | r_D | M_D/(Delta rho_c 4pi/3 r_D^3) | c200 | R200 | M200 [1e13] | c500 | R500 [kpc] | M500 [1e13] | r_D/R500 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        s = S[r['name']]
        L.append(f"| {r['name']} | {r['Delta']} | {r['c_D']} | {r['r_D_kpc']} | {s['MD_check']:.3f} | {s['c200']:.2f} | {s['R200']:.0f} | {s['M200']/1e13:.2f} | "
                 f"{s['c500']:.2f} | {s['R500']:.0f} | {s['M500']/1e13:.2f} | {s['rD']/s['R500']:.2f} |")
    order = sorted(rows, key=lambda r: S[r['name']]['M500'])
    res = {}
    for r in order:
        s = S[r['name']]
        for k in RADS:
            for v in VARIANTS:
                res[(r['name'], k, v)] = point(s, k * s['R500'], *v)
    # per-point table: ratio range, states across variants
    L.append("\n### Groups: per (group, radius) over the 8 variants\n")
    L.append("obs counts a/l/b = above/law/below; NPs, Ps = number of variants with NP (resp. P) stable; contr = variants in contradiction (types).\n")
    L.append("| group | M500 [1e13] | r/R500 | r [kpc] | M_obs/M_law min–max | a/l/b | NPs | Ps | Delta_d<0 | Delta_phi<0 | contr (types) | robust |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    robust = []
    for r in order:
        s = S[r['name']]
        for k in RADS:
            P = [res[(r['name'], k, v)] for v in VARIANTS]
            rat = [p['ratio'] for p in P]
            ab = sum(p['obs'] == 'above' for p in P); lw = sum(p['obs'] == 'law' for p in P); be = sum(p['obs'] == 'below' for p in P)
            nc = [p['ctype'] for p in P if p['ctype']]
            rob = len(nc) == 8
            if rob:
                robust.append((r['name'], k, ''.join(sorted(set(nc)))))
            L.append(f"| {r['name']} | {s['M500']/1e13:.2f} | {k} | {k*s['R500']:.0f} | {min(rat):.2f}–{max(rat):.2f} | {ab}/{lw}/{be} | "
                     f"{sum(p['nps'] for p in P)} | {sum(p['ps'] for p in P)} | {sum(p['dd']<0 for p in P)} | {sum(p['df']<0 for p in P)} | "
                     f"{len(nc)} ({''.join(sorted(set(nc)))}) | {'YES' if rob else ''} |")
    L.append(f"\nRobust contradictions (all 8 variants): {len(robust)} pairs, {len(set(g for g,_,_ in robust))} groups")
    for g, k, t in robust:
        L.append(f"- {g} at {k} R500 (M500 = {S[g]['M500']/1e13:.2f}e13): type {t}")
    anyc = sorted(set((g, k) for (g, k, v), p in res.items() if p['ctype']))
    L.append(f"\nPairs in contradiction in at least one variant: {len(anyc)} pairs, {len(set(g for g,_ in anyc))} groups")
    # type breakdown
    from collections import Counter
    L.append("Contradiction type counts over all (group, radius, variant): " + str(dict(Counter(p['ctype'] for p in res.values() if p['ctype']))))
    # C4
    L.append("\n### C4: transition mass\n")
    L.append("Group 'good' = above AND NP stable at all 5 radii.\n")
    L.append("| group | M500 [1e13] | good in n/8 variants | radii above (min over variants) | radii NP-stable (min over variants) |")
    L.append("|---|---|---|---|---|")
    good_all, good_any = {}, {}
    for r in order:
        g = r['name']; s = S[g]
        gv = []
        na, nn = [], []
        for v in VARIANTS:
            P = [res[(g, k, v)] for k in RADS]
            gv.append(all(p['obs'] == 'above' and p['nps'] for p in P))
            na.append(sum(p['obs'] == 'above' for p in P)); nn.append(sum(p['nps'] for p in P))
        good_all[g] = all(gv); good_any[g] = any(gv)
        L.append(f"| {g} | {s['M500']/1e13:.2f} | {sum(gv)}/8 | {min(na)}/5 | {min(nn)}/5 |")
    def threshold(good):
        ms = [(S[r['name']]['M500'], good[r['name']]) for r in order]
        bad = [m for m, ok in ms if not ok]
        if not bad:
            return ms[0][0], None
        mb = max(bad); above = [m for m, ok in ms if m > mb]
        return (min(above) if above else None), mb
    for lab, gd in (('all 8 variants', good_all), ('at least one variant', good_any)):
        t, mb = threshold(gd)
        L.append(f"\nThreshold ({lab}): highest-mass failing group M500 = {mb/1e13 if mb else float('nan'):.2f}e13; "
                 f"all groups above {('%.2fe13' % (t/1e13)) if t else 'none'} are good")
    # also per variant thresholds
    L.append("\nPer-variant threshold (lowest M500 above which every group is good):")
    for v in VARIANTS:
        gd = {r['name']: all(res[(r['name'], k, v)]['obs'] == 'above' and res[(r['name'], k, v)]['nps'] for k in RADS) for r in order}
        t, mb = threshold(gd)
        L.append(f"- beta={v[0]}, Y_K={v[1]}, Re x{v[2]}: last failing M500 = {mb/1e13 if mb else float('nan'):.2f}e13, threshold = {('%.2fe13' % (t/1e13)) if t else 'none'}")
    # NP-stability-only threshold
    L.append("\nNP stability alone (all radii, all variants):")
    for r in order:
        g = r['name']
        bad = [(k, v) for k in RADS for v in VARIANTS if not res[(g, k, v)]['nps']]
        if bad:
            L.append(f"- {g} (M500 {S[g]['M500']/1e13:.2f}e13): NP unstable at {sorted(set(k for k,_ in bad))} R500 in {len(bad)} (radius,variant) cases")
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'groups_out_%s_%s.md' % (ZMODE, TOTAL_MODE)), 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))
