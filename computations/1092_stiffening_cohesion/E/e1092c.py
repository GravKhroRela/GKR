# Study 1092, E (fits): stiffening cohesion kappa0 * U1''(q)^n, n in {0, 1, 2}, against the law alone.
# Same method as the 1087 robustness test: distance, inclination and Upsilon_disk free per galaxy
# (Gaussian priors on D and i from the SPARC table, 0.1 dex on Upsilon_disk), Upsilon_bulge = 1.4 Upsilon_disk.
import sys, os, json, runpy
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
SPARC = sys.argv[1]
sys.argv = [sys.argv[0], SPARC]
L = runpy.run_path(os.path.join(HERE, '..', '..', '1087_cohesion_vs_mond', 'E', 'e1087.py'), run_name='lib')  # data + g_b
S = runpy.run_path(os.path.join(HERE, 'e1092.py'), run_name='lib')                                  # new solver
TAB = {}
for line in open(os.path.join(SPARC, 'SPARC_Lelli2016c.mrt'), encoding='latin-1'):
    t = line.split()
    if len(t) >= 18 and t[1].isdigit():
        try: TAB[t[0]] = dict(D=float(t[2]), eD=float(t[3]), i=float(t[5]), ei=float(t[6]))
        except (ValueError, IndexError): pass
K0S = [0.03, 0.1, 0.3, 1.0, 3.0]
MODELS = [(0.0, 0)] + [(k, n) for n in (0, 1, 2) for k in K0S]

def chi2(params, g, k0, n, T):
    lY, fD, inc = params
    if not (0.2 < fD < 5 and 10 < inc < 90): return 1e12
    ud = 0.5*10**lY
    r = g['r']*fD
    Vbar2 = (np.abs(g['Vg'])*g['Vg'] + ud*np.abs(g['Vd'])*g['Vd'] + 1.4*ud*np.abs(g['Vb'])*g['Vb'])*fD
    s = np.sin(np.radians(T['i']))/np.sin(np.radians(inc))
    Vo, eV = g['Vo']*s, g['eV']*s
    gbf = L['make_gb'](r, Vbar2); x, p, info = S['solve'](gbf, 2.0*r[-1], k0, n, N=300)
    Vm = np.sqrt(np.maximum((gbf(r) + np.interp(r, x, p))*r, 0.0))
    prior = (lY/0.1)**2 + ((fD - 1)*T['D']/max(T['eD'], 1e-3))**2 + ((inc - T['i'])/max(T['ei'], 1.0))**2
    return float(np.sum(((Vo - Vm)/eV)**2) + prior)

def fit_galaxy(g):
    T = TAB[g['name']]; row = []
    start0 = np.array([0.0, 1.0, T['i']])
    for (k0, n) in MODELS:
        best = None
        for st in (start0, start0 + np.array([0.1, 0.0, 0.0]), start0 + np.array([-0.1, 0.05, -2.0])):
            r_ = minimize(chi2, st, args=(g, k0, n, T), method='Nelder-Mead',
                          options=dict(xatol=1e-3, fatol=1e-2, maxiter=400))
            if best is None or r_.fun < best.fun: best = r_
        row.append(dict(k0=k0, n=n, chi2=float(best.fun), lY=float(best.x[0]), fD=float(best.x[1]), inc=float(best.x[2])))
    return g['name'], dict(cls=g['cls'], logMb=float(np.log10(g['Mb'])), SBeff=g['SBeff'], Rd=g['Rd'],
                           npts=int(len(g['r'])), fits=row)

if __name__ == '__main__':
    with Pool(os.cpu_count()) as P:
        out = []
        for k, o in enumerate(P.imap_unordered(fit_galaxy, L['GALS'], chunksize=1)):
            out.append(o); print(k + 1, o[0], flush=True)
    res = dict(out)
    json.dump(dict(models=MODELS, galaxies=res), open(os.path.join(HERE, 'e1092c.json'), 'w'), indent=1)
    print('done', len(res))
