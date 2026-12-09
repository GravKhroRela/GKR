# Study 1087, E: rotor cohesion (kappa/2) lambda |grad P|^2 versus the law alone (~MOND),
# fitted the same way to SPARC rotation curves.
# Equilibrium of the charge at rest (spherical): h(p) - kappa [p'' + 2p'/r - 2p/r^2] = g_b(r),
# h(p) = U1'(p) - p, p(0) = 0, p = law at the outer boundary. Total field g = g_b + p.
import sys, os, glob, json
import numpy as np
from scipy.linalg import solve_banded

SPARC = sys.argv[1] if len(sys.argv) > 1 else 'data/sparc'
OUT = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6                      # kpc (km/s)^2 / Msun
a0 = 1.132e-10 * 3.0857e19 / 1e6    # (km/s)^2 / kpc

def dU1(p):
    s = np.sqrt(np.maximum(1.0 - p/a0, 1e-300))
    f = 4*(2+s)/(3*(1+s)**2)
    fp = -4*(3+s)/(3*(1+s)**3)
    return 2*p*(f - 0.5) - p**2*fp/(2*a0*s)
def h(p):  return dU1(p) - p
def hp(p):
    e = 1e-7*a0 + 1e-6*p
    return (h(p + e) - h(np.maximum(p - e, 0.0)))/(p + e - np.maximum(p - e, 0.0))

def law_p(gb):
    # solve h(p) = gb by bisection (vectorised), p in [0, a0)
    lo = np.zeros_like(gb); hi = np.full_like(gb, a0*(1 - 1e-12))
    for _ in range(80):
        mid = 0.5*(lo + hi); big = h(mid) > gb
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return 0.5*(lo + hi)

def make_gb(r, Vbar2):
    Vb2 = np.maximum(Vbar2, 1e-4)
    def f(x):
        x = np.asarray(x, float); out = np.interp(x, r, Vb2/r)
        lo = x < r[0]; out[lo] = (Vb2[0]/r[0])*(x[lo]/r[0])
        hi = x > r[-1]; out[hi] = (Vb2[-1]/r[-1])*(r[-1]/x[hi])**2
        return np.maximum(out, 1e-8)
    return f

def solve_cohesion(gbf, Rout, kappa, N=600):
    x = np.concatenate([[0.0], np.geomspace(1e-3*Rout, Rout, N)])
    gb = gbf(np.maximum(x, 1e-12)); gb[0] = 0.0
    pl = law_p(gb)
    if kappa <= 0: return x, pl
    p = pl.copy()
    # finite-volume vector Laplacian: (1/r^2)(r^2 p')' - 2p/r^2 at interior nodes
    xm = 0.5*(x[1:] + x[:-1]); dx = np.diff(x)
    for it in range(200):
        n = len(x); i = np.arange(1, n - 1)
        vol = (xm[i]**3 - xm[i-1]**3)/3.0
        cL = xm[i-1]**2/dx[i-1]; cR = xm[i]**2/dx[i]
        lap = (cR*(p[i+1] - p[i]) - cL*(p[i] - p[i-1]))/vol - 2*p[i]/x[i]**2
        F = h(p[i]) - kappa*lap - gb[i]
        diag = hp(p[i]) + kappa*((cL + cR)/vol + 2/x[i]**2)
        up = -kappa*cR/vol; lo_ = -kappa*cL/vol
        ab = np.zeros((3, n - 2)); ab[0, 1:] = up[:-1]; ab[1] = diag; ab[2, :-1] = lo_[1:]
        dp = solve_banded((1, 1), ab, -F)
        step = 1.0
        while True:
            pn = p.copy(); pn[i] = np.clip(p[i] + step*dp, 0.0, a0*(1 - 1e-9))
            lapn = (cR*(pn[i+1] - pn[i]) - cL*(pn[i] - pn[i-1]))/vol - 2*pn[i]/x[i]**2
            Fn = h(pn[i]) - kappa*lapn - gb[i]
            if np.linalg.norm(Fn) <= np.linalg.norm(F) or step < 1e-3: break
            step *= 0.5
        p = pn
        if np.max(np.abs(Fn)/(gb[i] + 1e-3*a0)) < 1e-9: break
    return x, p

# ---- SPARC
TAB = {}
for line in open(os.path.join(SPARC, 'SPARC_Lelli2016c.mrt'), encoding='latin-1'):
    t = line.split()
    if len(t) >= 18 and t[1].isdigit():
        try:
            TAB[t[0]] = dict(inc=float(t[5]), L=float(t[7]), SBeff=float(t[10]), Rd=float(t[11]),
                             SBd=float(t[12]), MHI=float(t[13]), Q=int(t[17]))
        except (ValueError, IndexError): pass
GALS = []
for f in sorted(glob.glob(os.path.join(SPARC, 'rotmod', '*_rotmod.dat'))):
    n = os.path.basename(f)[:-11]; a = np.loadtxt(f, comments='#')
    if a.ndim < 2 or len(a) < 5 or n not in TAB: continue
    T = TAB[n]
    if T['Q'] >= 3 or T['inc'] < 30: continue
    Vf = float(np.median(a[-3:, 1]))
    GALS.append(dict(name=n, r=a[:, 0], Vo=a[:, 1], eV=np.maximum(a[:, 2], 1.0), Vg=a[:, 3], Vd=a[:, 4], Vb=a[:, 5],
                     cls='dwarf' if Vf < 100 else ('LSB' if T['SBd'] < 100 else 'HSB'),
                     Mb=0.5e9*T['L'] + 1.33e9*T['MHI'], SBeff=T['SBeff'], Rd=T['Rd']))

KAPPAS = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
UPS = 0.5*10**np.linspace(-0.3, 0.3, 13)
def chi2_grid(g):
    out = np.zeros((len(KAPPAS), len(UPS)))
    for j, ud in enumerate(UPS):
        Vbar2 = np.abs(g['Vg'])*g['Vg'] + ud*np.abs(g['Vd'])*g['Vd'] + 1.4*ud*np.abs(g['Vb'])*g['Vb']
        gbf = make_gb(g['r'], Vbar2); Rout = 2.0*g['r'][-1]
        prior = (np.log10(ud/0.5)/0.1)**2
        for k, kap in enumerate(KAPPAS):
            x, p = solve_cohesion(gbf, Rout, kap)
            pr = np.interp(g['r'], x, p)
            Vm = np.sqrt(np.maximum((gbf(g['r']) + pr)*g['r'], 0.0))
            out[k, j] = np.sum(((g['Vo'] - Vm)/g['eV'])**2) + prior
    return out

if __name__ == '__main__':
    res = {}
    for g in GALS:
        C = chi2_grid(g)
        res[g['name']] = dict(cls=g['cls'], logMb=float(np.log10(g['Mb'])), SBeff=g['SBeff'], Rd=g['Rd'],
                              npts=int(len(g['r'])), chi2_min_over_Y=[float(v) for v in C.min(axis=1)],
                              bestY=[float(UPS[j]) for j in C.argmin(axis=1)])
    json.dump(dict(kappas=KAPPAS, galaxies=res), open(os.path.join(OUT, 'e1087_grid.json'), 'w'), indent=1)
    names = list(res); M = np.array([res[n]['chi2_min_over_Y'] for n in names]); cls = np.array([res[n]['cls'] for n in names])
    print('n galaxies', len(names))
    for k, kap in enumerate(KAPPAS):
        row = [f"kappa={kap:<5} total dchi2={M[:, k].sum() - M[:, 0].sum():9.1f}"]
        for c in ('dwarf', 'LSB', 'HSB'):
            s = cls == c; row.append(f"{c}: {M[s, k].sum() - M[s, 0].sum():8.1f} ({100*(M[s, k].sum()/M[s, 0].sum() - 1):+.2f}%)")
        print('  '.join(row))
