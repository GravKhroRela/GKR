# Study 1087, E (part c): robustness. Distance, inclination and Upsilon_disk free per galaxy
# (Gaussian priors on D and i from the SPARC table, log-normal 0.1 dex on Upsilon_disk), for the law
# (kappa = 0) and for the cohesion at several kappa. Scalings: r ∝ D, V_bar^2 ∝ D, V_obs ∝ sin(i0)/sin(i).
import sys, os, json, runpy
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
SPARC = sys.argv[1] if len(sys.argv) > 1 else 'data/sparc'
sys.argv = [sys.argv[0], SPARC]
L = runpy.run_path(os.path.join(HERE, 'e1087.py'), run_name='lib')
TAB = {}
for line in open(os.path.join(SPARC, 'SPARC_Lelli2016c.mrt'), encoding='latin-1'):
    t = line.split()
    if len(t) >= 18 and t[1].isdigit():
        try: TAB[t[0]] = dict(D=float(t[2]), eD=float(t[3]), i=float(t[5]), ei=float(t[6]))
        except (ValueError, IndexError): pass
KAPPAS = [0.0, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]

def chi2(params, g, kap, T):
    lY, fD, inc = params
    if not (0.2 < fD < 5 and 10 < inc < 90): return 1e12
    ud = 0.5*10**lY
    r = g['r']*fD
    Vbar2 = (np.abs(g['Vg'])*g['Vg'] + ud*np.abs(g['Vd'])*g['Vd'] + 1.4*ud*np.abs(g['Vb'])*g['Vb'])*fD
    s = np.sin(np.radians(T['i']))/np.sin(np.radians(inc))
    Vo, eV = g['Vo']*s, g['eV']*s
    gbf = L['make_gb'](r, Vbar2); x, p = L['solve_cohesion'](gbf, 2.0*r[-1], kap, N=300)
    Vm = np.sqrt(np.maximum((gbf(r) + np.interp(r, x, p))*r, 0.0))
    prior = (lY/0.1)**2 + ((fD - 1)*T['D']/max(T['eD'], 1e-3))**2 + ((inc - T['i'])/max(T['ei'], 1.0))**2
    return float(np.sum(((Vo - Vm)/eV)**2) + prior)

res = {}
for g in L['GALS']:
    T = TAB[g['name']]; row = []
    start = np.array([0.0, 1.0, T['i']])
    for kap in KAPPAS:
        best = None
        for st in (start, start + np.array([0.1, 0.0, 0.0]), start + np.array([-0.1, 0.05, -2.0])):
            r_ = minimize(chi2, st, args=(g, kap, T), method='Nelder-Mead',
                          options=dict(xatol=1e-3, fatol=1e-2, maxiter=400))
            if best is None or r_.fun < best.fun: best = r_
        row.append(dict(chi2=float(best.fun), lY=float(best.x[0]), fD=float(best.x[1]), inc=float(best.x[2])))
        start = best.x
    res[g['name']] = dict(cls=g['cls'], logMb=float(np.log10(g['Mb'])), SBeff=g['SBeff'], Rd=g['Rd'], fits=row)
json.dump(dict(kappas=KAPPAS, galaxies=res), open(os.path.join(HERE, 'e1087c.json'), 'w'), indent=1)

names = list(res); M = np.array([[f['chi2'] for f in res[n]['fits']] for n in names])
cls = np.array([res[n]['cls'] for n in names]); K = np.array(KAPPAS)
rng = np.random.default_rng(10871); summary = {}
for k, kap in enumerate(KAPPAS):
    d = M[:, k] - M[:, 0]
    bs = np.array([d[rng.integers(0, len(d), len(d))].sum() for _ in range(5000)])
    summary[str(kap)] = dict(dchi2=float(d.sum()), frac_bootstrap_positive=float(np.mean(bs > 0)),
                             by_class={c: float(d[cls == c].sum()) for c in ('dwarf', 'LSB', 'HSB')},
                             pct_by_class={c: float(100*(M[cls == c, k].sum()/M[cls == c, 0].sum() - 1)) for c in ('dwarf', 'LSB', 'HSB')},
                             n_improved=int((d < -1).sum()), n_worse=int((d > 1).sum()))
best = K[np.argmin(M, axis=1)]; gain = M.min(axis=1) - M[:, 0]; sel = gain < -4
lM = np.array([res[n]['logMb'] for n in names]); lS = np.log10([max(res[n]['SBeff'], 1e-2) for n in names])
from scipy.stats import spearmanr
lk = np.log10(np.where(best > 0, best, 1e-3))
summary['per_galaxy'] = dict(n_real_gain=int(sel.sum()),
                             kappa_percentiles_16_50_84=[float(np.percentile(best[sel], q)) for q in (16, 50, 84)] if sel.any() else None,
                             n_at_grid_top=int((best[sel] == K[-1]).sum()),
                             spearman_logMb=[float(v) for v in spearmanr(lM[sel], lk[sel])] if sel.sum() > 3 else None,
                             spearman_logSBeff=[float(v) for v in spearmanr(lS[sel], lk[sel])] if sel.sum() > 3 else None)
json.dump(summary, open(os.path.join(HERE, 'e1087c_summary.json'), 'w'), indent=1)
print(json.dumps(summary, indent=1))
