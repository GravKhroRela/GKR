# Study 1085, E: does the GKR law alone (charge at rest, no cohesion, no added threshold)
# reproduce the Donato relation when analysed like the observers do?
# Same Burkert fit applied to the law's "halo" (V_law^2 - V_bar^2) and to the data's halo
# (V_obs^2 - V_bar^2), same radii, same weights. Data read as plain text (untrusted folder).
import sys, glob, os, json
import numpy as np
from scipy.optimize import brentq, least_squares

SPARC = sys.argv[1] if len(sys.argv) > 1 else 'data/sparc'
OUT = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6                      # kpc (km/s)^2 / Msun
A0_SI = 1.132e-10                   # m/s^2, value adopted in the paper
a0 = A0_SI * 3.0857e19 / 1e6        # (km/s)^2 / kpc

# ---- law from the rotor potential U1(p) = p^2 [4(2+s)/(3(1+s)^2) - 1/2], s = sqrt(1 - p/a0)
def dU1(p):
    s = np.sqrt(1.0 - p/a0)
    f = 4*(2+s)/(3*(1+s)**2)
    fp = -4*(3+s)/(3*(1+s)**3)
    return 2*p*(f - 0.5) + p**2*fp*(-1.0/(2*a0*s))
def psi_of_gb(gb):
    # equilibrium: g = gb + p and U1'(p) = g  ->  U1'(p) - p = gb
    hi = a0*(1 - 1e-15)
    return brentq(lambda p: dU1(p) - p - gb, 0.0, hi, xtol=1e-14*a0, maxiter=500)
psi_vec = np.vectorize(psi_of_gb)

def checks():
    out = {}
    for x in (1e-4, 1e-2, 1.0, 1e2):
        gb = x*a0; p = psi_of_gb(gb); g = gb + p
        mond = gb/2 + np.sqrt(gb**2/4 + gb*a0)          # MOND "simple"
        out[f'gb={x}a0'] = dict(g_over_a0=g/a0, psi_over_a0=p/a0, deepMOND_psi=np.sqrt(gb*a0)/a0,
                                rel_to_simple=g/mond - 1)
    xs = np.logspace(-4, 3, 400)*a0
    dev = [abs((gb + psi_of_gb(gb))/(gb/2 + np.sqrt(gb**2/4 + gb*a0)) - 1) for gb in xs]
    out['max_rel_dev_from_simple'] = float(max(dev))
    out['U1(a0)/a0^2'] = float(a0**2*(4*2/3 - 0.5)/a0**2)
    return out

# ---- SPARC table
TAB = {}
for line in open(os.path.join(SPARC, 'SPARC_Lelli2016c.mrt'), encoding='latin-1'):
    t = line.split()
    if len(t) >= 18 and t[1].isdigit():
        try:
            TAB[t[0]] = dict(D=float(t[2]), inc=float(t[5]), L=float(t[7]), Reff=float(t[9]),
                             SBeff=float(t[10]), Rd=float(t[11]), SBd=float(t[12]), MHI=float(t[13]),
                             Q=int(t[17]))
        except (ValueError, IndexError):
            pass

def burkert_V2(r, lrho, lr0):
    rho0, r0 = 10**lrho, 10**lr0
    x = r/r0
    m = np.log(1 + x*x) + 2*np.log(1 + x) - 2*np.arctan(x)
    return G*np.pi*rho0*r0**3*m/r

def fit_burkert(r, Vh2, w):
    best = None
    for lr0 in np.linspace(-1.3, 2.3, 19):             # multi-start in r0, rho0 from linear scaling
        x = r/10**lr0
        m = np.log(1 + x*x) + 2*np.log(1 + x) - 2*np.arctan(x)
        b = G*np.pi*10**(3*lr0)*m/r
        A = np.sum(w*w*b*Vh2)/np.sum(w*w*b*b)
        if A <= 0: continue
        res = least_squares(lambda q: w*(burkert_V2(r, *q) - Vh2), [np.clip(np.log10(A), 0.1, 13.9), lr0],
                            bounds=([0, -1.5], [14, 2.7]))
        if best is None or res.cost < best.cost: best = res
    if best is None: return None
    lrho, lr0 = best.x
    return dict(lrho=lrho, lr0=lr0, chi2=2*best.cost, at_bound=bool(lr0 > 2.65 or lr0 < -1.45),
                lrhor0=lrho + lr0 - 6)          # Msun/kpc^2 -> Msun/pc^2

def run(ud=0.5, ub=0.7, sample='main'):
    rows = []
    for f in sorted(glob.glob(os.path.join(SPARC, 'rotmod', '*_rotmod.dat'))):
        n = os.path.basename(f)[:-11]
        a = np.loadtxt(f, comments='#')
        if a.ndim < 2 or len(a) < 5 or n not in TAB: continue
        T = TAB[n]
        if sample == 'main' and (T['Q'] >= 3 or T['inc'] < 30): continue
        r, Vo, eV, Vg, Vd, Vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
        Vbar2 = np.abs(Vg)*Vg + ud*np.abs(Vd)*Vd + ub*np.abs(Vb)*Vb
        gb = np.maximum(Vbar2, 1e-6)/r
        Vlaw2 = (gb + psi_vec(gb))*r
        w = 1.0/(2*np.maximum(Vo, 1.0)*np.maximum(eV, 1.0))
        Vf = float(np.median(Vo[-3:]))
        cls = 'dwarf' if Vf < 100 else ('LSB' if T['SBd'] < 100 else 'HSB')
        Mb = 0.5e9*T['L'] + 1.33e9*T['MHI']
        fl = fit_burkert(r, Vlaw2 - Vbar2, w)
        fd = fit_burkert(r, Vo**2 - Vbar2, w)
        if fl is None or fd is None: continue
        psimax = float(psi_vec(gb).max())
        rows.append(dict(name=n, cls=cls, Mb=Mb, Rd=T['Rd'], SBeff=T['SBeff'], SBd=T['SBd'],
                         gbmax=float(gb.max()/a0), psimax=psimax/a0, law=fl, data=fd))
    return rows

def ols(x, y):
    x, y = np.asarray(x), np.asarray(y)
    X = np.vstack([np.ones_like(x), x - x.mean()]).T
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ c
    s2 = res @ res/(len(y) - 2)
    cov = s2*np.linalg.inv(X.T @ X)
    return dict(slope=float(c[1]), err=float(np.sqrt(cov[1, 1])), at_mean=float(c[0]),
                scatter=float(np.std(res)), n=len(y))

def summarize(rows, tag):
    S = {'tag': tag, 'n': len(rows)}
    ok = [q for q in rows if not q['law']['at_bound'] and not q['data']['at_bound']]
    S['n_kept'] = len(ok); S['n_at_bound_law'] = sum(q['law']['at_bound'] for q in rows)
    S['n_at_bound_data'] = sum(q['data']['at_bound'] for q in rows)
    lM = np.log10([q['Mb'] for q in ok]); lS = np.log10([max(q['SBeff'], 1e-3) for q in ok])
    lRd = np.log10([max(q['Rd'], 1e-2) for q in ok])
    for src in ('law', 'data'):
        y = np.array([q[src]['lrhor0'] for q in ok]); r0 = np.array([q[src]['lr0'] for q in ok])
        S[src] = dict(median=float(np.median(y)), mean=float(np.mean(y)), std=float(np.std(y)),
                      vs_logMb=ols(lM, y), vs_logSBeff=ols(lS, y), r0_vs_logRd=ols(lRd, r0),
                      by_class={c: dict(n=int(sum(q['cls'] == c for q in ok)),
                                        median=float(np.median([q[src]['lrhor0'] for q in ok if q['cls'] == c])))
                                for c in ('dwarf', 'LSB', 'HSB')})
    d = np.array([q['law']['lrhor0'] - q['data']['lrhor0'] for q in ok])
    dr = np.array([q['law']['lr0'] - q['data']['lr0'] for q in ok])
    S['paired_law_minus_data'] = dict(median=float(np.median(d)), mean=float(d.mean()),
                                      std=float(d.std()), r0_median=float(np.median(dr)),
                                      by_class={c: float(np.median([q['law']['lrhor0'] - q['data']['lrhor0']
                                                                    for q in ok if q['cls'] == c]))
                                                for c in ('dwarf', 'LSB', 'HSB')})
    # bootstrap over galaxies: slope difference law - data
    rng = np.random.default_rng(1085); idx = np.arange(len(ok)); diffs = []
    yl = np.array([q['law']['lrhor0'] for q in ok]); yd = np.array([q['data']['lrhor0'] for q in ok])
    for _ in range(2000):
        b = rng.choice(idx, len(idx))
        diffs.append(np.polyfit(lM[b], yl[b], 1)[0] - np.polyfit(lM[b], yd[b], 1)[0])
    S['slope_diff_law_minus_data'] = dict(median=float(np.median(diffs)),
                                          lo95=float(np.percentile(diffs, 2.5)), hi95=float(np.percentile(diffs, 97.5)))
    # psi_max of the law's charge versus fitted Burkert peak field 1.599 G rho0 r0
    S['law_peak_field_over_psimax_median'] = float(np.median(
        [1.599*G*10**(q['law']['lrho'] + q['law']['lr0'])/a0/q['psimax'] for q in ok]))
    return S

if __name__ == '__main__':
    res = {'checks': checks(), 'a0_kms2_per_kpc': a0, 'Sigma_M=a0/2piG_Msun_pc2': a0/(2*np.pi*G)/1e6}
    allrows = {}
    for tag, ud, ub, smp in [('main', 0.5, 0.7, 'main'), ('Y-0.1dex', 0.5/1.2589, 0.7/1.2589, 'main'),
                             ('Y+0.1dex', 0.5*1.2589, 0.7*1.2589, 'main'), ('all175', 0.5, 0.7, 'all')]:
        rows = run(ud, ub, smp); allrows[tag] = rows
        res[tag] = summarize(rows, tag)
    json.dump(res, open(os.path.join(OUT, 'e1085_t0.json'), 'w'), indent=1)
    with open(os.path.join(OUT, 'e1085_t0_galaxies.csv'), 'w') as fo:
        fo.write('name,class,logMb,Rd,SBeff,gbmax_a0,psimax_a0,law_lrhor0,law_lr0,law_bound,data_lrhor0,data_lr0,data_bound\n')
        for q in allrows['main']:
            fo.write(f"{q['name']},{q['cls']},{np.log10(q['Mb']):.3f},{q['Rd']},{q['SBeff']},{q['gbmax']:.4f},{q['psimax']:.4f},"
                     f"{q['law']['lrhor0']:.3f},{q['law']['lr0']:.3f},{int(q['law']['at_bound'])},"
                     f"{q['data']['lrhor0']:.3f},{q['data']['lr0']:.3f},{int(q['data']['at_bound'])}\n")
    print(json.dumps(res, indent=1))
