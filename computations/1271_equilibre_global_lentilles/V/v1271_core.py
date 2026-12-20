# v1271_core.py -- V, dossier 1271. Bibliotheque : polylogarithmes, modele local reduit,
# minimisation directe de J_T discretisee en masse cumulee (Newton tridiagonal), energie,
# diagnostics. Ecrit par V, independant du code d'E.
import numpy as np
from scipy.special import zeta as _sz, gamma as _gam
from scipy.linalg import solveh_banded
from scipy.optimize import brentq

# ---------------- constantes SI ----------------
v_G = 6.67430e-11; v_a0 = 1.132e-10; v_kpc = 3.0856775814913673e19
v_Msun = 1.98847e30; v_h = 6.62607015e-34; v_eV = 1.602176634e-19; v_c = 299792458.0
v_kB = 1.380649e-23; v_Gyr = 1e9 * 365.25 * 86400.0

# ---------------- zeta et polylogarithmes Li_s(e^mu), mu<=0, s in {1/2,3/2,5/2} --------------
def v_zeta(s):
    """Zeta de Riemann pour s demi-entier : scipy pour s>1, eta de Dirichlet (Borwein) pour s=1/2,
    reflexion pour s<0."""
    if s > 1:
        return float(_sz(s))
    if abs(s - 0.5) < 1e-12:
        # algorithme de Borwein pour eta(s)
        n = 60
        from math import comb, factorial
        dk = []
        acc = 0.0
        for k in range(n + 1):
            acc += n * factorial(n + k - 1) / (factorial(n - k) * factorial(2 * k)) * 4 ** k
            dk.append(acc)
        dn = dk[-1]
        eta = -sum((-1) ** k * (dk[k] - dn) / (k + 1) ** s for k in range(n)) / dn
        return eta / (1 - 2 ** (1 - s))
    # reflexion zeta(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s) zeta(1-s)
    return 2 ** s * np.pi ** (s - 1) * np.sin(np.pi * s / 2) * _gam(1 - s) * v_zeta(1 - s)

v_KMAX = 45
v_Z32 = v_zeta(1.5); v_Z52 = v_zeta(2.5); v_Z12 = v_zeta(0.5)
v_COEF = {}
for _s in (0.5, 1.5, 2.5):
    v_COEF[_s] = np.array([v_zeta(_s - k) / float(_gam(k + 1)) for k in range(v_KMAX)])
v_GSING = {0.5: np.sqrt(np.pi), 1.5: -2 * np.sqrt(np.pi), 2.5: 4 * np.sqrt(np.pi) / 3}

def v_Li(s, mu):
    """Li_s(e^mu) pour mu<=0 (tableau). Developpement autour de mu=0 pour mu>-2,
    serie entiere en z pour mu<=-2."""
    mu = np.asarray(mu, dtype=float)
    out = np.empty_like(mu)
    near = mu > -2.0
    # serie en z
    if np.any(~near):
        z = np.exp(mu[~near]); acc = np.zeros_like(z); zk = np.ones_like(z)
        for k in range(1, 60):
            zk = zk * z; acc += zk / k ** s
        out[~near] = acc
    if np.any(near):
        m = mu[near]; c = v_COEF[s]
        acc = np.zeros_like(m)
        for k in range(v_KMAX - 1, -1, -1):
            acc = acc * m + c[k]
        with np.errstate(divide='ignore', invalid='ignore'):
            sing = v_GSING[s] * np.where(m < 0, (-m), np.nan) ** (s - 1)
        if s == 0.5:
            sing = np.where(m < 0, sing, np.inf)
        else:
            sing = np.where(m < 0, sing, 0.0)
        out[near] = acc + sing
    return out

def v_lnS(mu):
    """ln(Li_{3/2}(e^mu)) stable pour mu tres negatif."""
    mu = np.asarray(mu, float)
    out = np.empty_like(mu)
    far = mu < -2.0
    if np.any(far):
        z = np.exp(mu[far]); acc = np.ones_like(z); zk = np.ones_like(z)
        for k in range(2, 60):
            zk = zk * z; acc += zk / k ** 1.5
        out[far] = mu[far] + np.log(acc)
    if np.any(~far):
        out[~far] = np.log(v_Li(1.5, mu[~far]))
    return out

def v_ratio12_32(mu):
    """Li_{1/2}/Li_{3/2} (e^mu) stable."""
    mu = np.asarray(mu, float)
    out = np.empty_like(mu)
    far = mu < -2.0
    if np.any(far):
        z = np.exp(mu[far]); a = np.ones_like(z); b = np.ones_like(z); zk = np.ones_like(z)
        for k in range(2, 60):
            zk = zk * z; a += zk / k ** 0.5; b += zk / k ** 1.5
        out[far] = a / b
    if np.any(~far):
        out[~far] = v_Li(0.5, mu[~far]) / v_Li(1.5, mu[~far])
    return out

def v_mu_of_y(y, tol=1e-14):
    """Resout Li_{3/2}(e^mu) = y, 0<y<zeta(3/2). Newton protege (bissection) sur ln Li."""
    y = np.asarray(y, float)
    lny = np.log(y)
    lo = lny - np.log(v_Z32)
    hi = np.minimum(lny, 0.0)
    # depart
    mu = lny - y / 2 ** 1.5
    big = y >= 0.5
    if np.any(big):
        a = -v_Z12; bq = 2 * np.sqrt(np.pi); cq = v_Z32 - y[big]
        disc = np.maximum(bq * bq - 4 * a * cq, 0.0)
        w = (bq - np.sqrt(disc)) / (2 * a)
        mu[big] = -w * w
    mu = np.clip(mu, lo, np.minimum(hi, -1e-300))
    for it in range(80):
        f = v_lnS(mu) - lny
        lo = np.where(f < 0, mu, lo); hi = np.where(f >= 0, mu, hi)
        der = v_ratio12_32(mu)
        new = mu - f / der
        bad = (new <= lo) | (new >= hi) | ~np.isfinite(new)
        new = np.where(bad, 0.5 * (lo + hi), new)
        step = np.max(np.abs(new - mu)) if new.size else 0.0
        mu = new
        if step < tol:
            break
    return mu

# ---------------- loi algebrique ----------------
def v_vQ(Q):
    s = np.sqrt(1 - Q)
    return 2 * (4.0 / 3 - 2 * s + (2.0 / 3) * s ** 3) - Q * Q
def v_Fq(Q):
    return 2 * Q * (1 / np.sqrt(1 - Q) - 1)
def v_dFq(Q):
    return 2 * (1 / np.sqrt(1 - Q) - 1) + Q * (1 - Q) ** -1.5
def v_Finv(b):
    """Q = F^{-1}(b) ; via u = sqrt(1-Q) : 2(1-u)^2(1+u) = b u, Newton protege."""
    b = np.atleast_1d(np.asarray(b, float))
    Q = np.where(b < 0.05, np.sqrt(b) * (1 - np.sqrt(b) / 4), 0.6)
    Q = np.clip(Q, 1e-300, 1 - 1e-12)
    lo = np.zeros_like(b); hi = np.ones_like(b)
    for it in range(100):
        f = v_Fq(Q) - b
        lo = np.where(f < 0, Q, lo); hi = np.where(f >= 0, Q, hi)
        new = Q - f / v_dFq(Q)
        bad = (new <= lo) | (new >= hi) | ~np.isfinite(new)
        new = np.where(bad, 0.5 * (lo + hi), new)
        if np.max(np.abs(new - Q) / np.maximum(Q, 1e-300)) < 1e-15:
            Q = new; break
        Q = new
    return Q

# ---------------- parametres reduits ----------------
def v_params(Vf_kms, mc2_eV, R_kpc=None, R_ta=False, a_pl_kpc=5.0, kappa_kpc2=0.1, t0_Gyr=13.8):
    Vf = Vf_kms * 1e3
    rM = Vf ** 2 / v_a0
    Mb = Vf ** 4 / (v_G * v_a0)
    if R_ta:
        R = (2 * np.sqrt(2) / np.pi) * Vf * t0_Gyr * v_Gyr
    else:
        R = R_kpc * v_kpc
    m = mc2_eV * v_eV / v_c ** 2
    # d_s = 4 pi G rM rho_sat / a0, rho_sat = zeta(3/2) m (2 pi m^2 t Vf^2)^{3/2} / h^3
    ds_coef = 4 * np.pi * v_G * rM * v_Z32 * m * (2 * np.pi * m * m * Vf ** 2) ** 1.5 / v_h ** 3 / v_a0
    P = dict(Vf=Vf, Vf_kms=Vf_kms, rM=rM, rM_kpc=rM / v_kpc, Mb=Mb, Mb_sun=Mb / v_Msun,
             L=R / rM, R_kpc=R / v_kpc, alpha=a_pl_kpc * v_kpc / rM,
             lam=kappa_kpc2 * v_kpc ** 2 / rM ** 2, ds_coef=ds_coef, mc2=mc2_eV, m=m)
    return P

def v_bfun(x, alpha):
    return x / (x * x + alpha * alpha) ** 1.5

def v_Malg(P, L=None):
    L = P['L'] if L is None else L
    return L * L * v_Finv(v_bfun(L, P['alpha']))[0]

# ---------------- grille ----------------
def v_grid(P, N, a=0.05):
    L = P['L']
    beta = np.log(L / a + 1)
    s = np.arange(N + 1) / N
    x = a * np.expm1(beta * s)
    x[-1] = L
    G = dict(N=N, x=x)
    G['dV'] = (x[1:] ** 3 - x[:-1] ** 3) / 3.0
    w = np.zeros(N + 1)
    w[1:-1] = 0.5 * (x[2:] - x[:-2]); w[-1] = 0.5 * (x[-1] - x[-2]); w[0] = 0.5 * (x[1] - x[0])
    G['w'] = w
    G['b'] = v_bfun(x, P['alpha'])
    return G

# ---------------- fonctionnelle ----------------
def _thermo(d, t, ds):
    """mu(d), f(d), f'(d)=t mu, f''(d), P_red(d) ; d par coquille."""
    mu = np.zeros_like(d)
    if t <= 0:
        z = np.zeros_like(d)
        return mu, z, z, z, z
    y = v_Z32 * d / ds
    nor = y < v_Z32
    if np.any(nor):
        mu[nor] = v_mu_of_y(y[nor])
    Pr = np.where(nor, 0.0, t * ds * v_Z52 / v_Z32)
    if np.any(nor):
        Pr[nor] = t * ds * v_Li(2.5, mu[nor]) / v_Z32
    f = t * d * mu - Pr
    fp = t * mu
    fpp = np.zeros_like(d)
    if np.any(nor):
        # f'' = t * dmu/dd = t * zeta/(ds Li_{1/2}) = t/(d * Li_{1/2}/Li_{3/2})
        fpp[nor] = t / (d[nor] * v_ratio12_32(mu[nor]))
    return mu, f, fp, fpp, Pr

def v_eval(m, P, G, t, need_hess=True):
    x = G['x']; dV = G['dV']; w = G['w']; b = G['b']; lam = P['lam']
    ds = P['ds_coef'] * t ** 1.5 if t > 0 else 0.0
    Q = m[1:] / x[1:] ** 2
    d = np.diff(m) / dV
    mu, f, fp, fpp, Pr = _thermo(d, t, ds)
    Jcold = np.sum(w[1:] * x[1:] ** 2 * (v_vQ(Q) - b[1:] * Q))
    Jk = np.sum(dV * 0.5 * lam * d * d)
    J = Jcold + Jk + np.sum(dV * f)
    E = Jcold + Jk + np.sum(dV * 1.5 * Pr)
    out = dict(J=J, E=E, Q=Q, d=d, mu=mu, ds=ds, Pr=Pr)
    if need_hess:
        A = lam * d + fp
        Ap = lam + fpp
        N = G['N']
        # inconnues m_1..m_{N-1}
        gnode = w[1:N] * (v_Fq(Q[:-1]) - b[1:N])
        g = gnode + A[:-1] - A[1:]
        diag = w[1:N] * v_dFq(Q[:-1]) / x[1:N] ** 2 + Ap[:-1] / dV[:-1] + Ap[1:] / dV[1:]
        off = -Ap[1:-1] / dV[1:-1]
        out.update(g=g, diag=diag, off=off, A=A)
    return out

def v_feasible(m, G):
    d = np.diff(m)
    Q = m[1:] / G['x'][1:] ** 2
    return np.all(d > 0) and np.all(Q < 1)

def v_init(P, G, M):
    x = G['x']
    QA = v_Finv(G['b'][1:])
    mA = np.concatenate([[0.0], x[1:] ** 2 * QA])
    if M >= mA[-1] * (1 - 1e-12):
        return M * mA / mA[-1]
    Meff = 1.0 / (1.0 / M - 1.0 / mA[-1])
    m = np.zeros_like(mA)
    m[1:] = 1.0 / (1.0 / mA[1:] + 1.0 / Meff)
    m[-1] = M
    return m

def v_solve(P, G, t, M, m0=None, maxit=200, verbose=False):
    m = v_init(P, G, M) if m0 is None else m0.copy() * (M / m0[-1])
    m[0] = 0.0; m[-1] = M
    if not v_feasible(m, G):
        m = v_init(P, G, M)
    nfinal = 0
    for it in range(maxit):
        o = v_eval(m, P, G, t)
        ab = np.zeros((2, len(o['diag'])))
        ab[0, 1:] = o['off']; ab[1] = o['diag']
        try:
            step = solveh_banded(ab, -o['g'], lower=False)
        except Exception:
            # regularisation
            ab[1] += 1e-12 * np.abs(ab[1]).max()
            step = solveh_banded(ab, -o['g'], lower=False)
        dec = -np.dot(o['g'], step)
        if verbose:
            print(it, o['J'], dec)
        if dec < 1e-24 * max(1.0, abs(o['J'])) or nfinal >= 6:
            break
        if dec < 1e-7 * max(1.0, abs(o['J'])):
            # regime quadratique : pas plein si admissible (Armijo illisible a l'arrondi pres)
            nfinal += 1
            mn = m.copy(); mn[1:-1] += step
            al = 1.0
            while not v_feasible(mn, G) and al > 1e-6:
                al *= 0.5; mn = m.copy(); mn[1:-1] += al * step
            if v_feasible(mn, G):
                m = mn
            continue
        al = 1.0
        while True:
            mn = m.copy(); mn[1:-1] += al * step
            if v_feasible(mn, G):
                Jn = v_eval(mn, P, G, t, need_hess=False)['J']
                if Jn <= o['J'] - 1e-4 * al * dec:
                    break
            al *= 0.5
            if al < 1e-12:
                break
        m = mn
    o = v_eval(m, P, G, t, need_hess=False)
    o['m'] = m; o['it'] = it; o['t'] = t; o['M'] = M; o['dec'] = dec
    if it == maxit - 1 or dec > 1e-8:
        print('AVERTISSEMENT v_solve non converge t=%.3e dec=%.2e' % (t, dec))
    return o

def v_refine_m(o, Gc, Gf, M):
    """Prolonge une solution grossiere sur une grille fine : interpolation lineaire de ln d
    entre centres de coquilles, puis renormalisation de la masse."""
    xc = Gc['x']; xf = Gf['x']
    xmc = 0.5 * (xc[1:] + xc[:-1]); xmf = 0.5 * (xf[1:] + xf[:-1])
    ld = np.log(np.maximum(o['d'], 1e-300))
    df = np.exp(np.interp(xmf, xmc, ld))
    m = np.concatenate([[0.0], np.cumsum(Gf['dV'] * df)])
    m *= M / m[-1]
    m[-1] = M
    return m

def v_solve_nested(P, N, t, M, a=0.05, N0=64, m0_coarse=None, maxit=400):
    """Iteration emboitee : resolution sur grilles N0, 2 N0, ..., N (memes noeuds emboites)."""
    levels = []
    n = N
    while n > N0:
        levels.append(n); n //= 2
    levels.append(n); levels = levels[::-1]
    sols = []
    Gprev = None; oprev = None
    for k, n in enumerate(levels):
        G = v_grid(P, n, a)
        if k == 0:
            m0 = m0_coarse
            o = v_solve(P, G, t, M, m0=m0, maxit=4000)
        else:
            m0 = v_refine_m(oprev, Gprev, G, M)
            o = v_solve(P, G, t, M, m0=m0, maxit=maxit)
        sols.append((G, o)); Gprev, oprev = G, o
    return sols

def _cold_fixed_edge(P, G, M, ke, m0, maxit=100):
    """Minimum froid (t=0) avec d=0 impose sur les coquilles d'indice >= ke (m_i = M pour i>=ke).
    Newton tridiagonal sur m_1..m_{ke-1}. Retourne (J, m, admissible)."""
    N = G['N']
    m = np.minimum(m0.copy(), M); m[ke:] = M; m[0] = 0.0
    m = np.maximum.accumulate(m)
    nf = ke - 1
    for it in range(maxit):
        o = v_eval(m, P, G, 0.0)
        g = o['g'][:nf]; dg = o['diag'][:nf]; of = o['off'][:nf - 1]
        ab = np.zeros((2, nf)); ab[0, 1:] = of; ab[1] = dg
        st = solveh_banded(ab, -g)
        dec = -np.dot(g, st)
        if dec < 1e-24 * max(1, abs(o['J'])):
            break
        al = 1.0
        while True:
            mn = m.copy(); mn[1:ke] += al * st
            Q = mn[1:] / G['x'][1:] ** 2
            if np.all(Q < 1):
                Jn = v_eval(mn, P, G, 0.0, False)['J']
                if Jn <= o['J'] - 1e-4 * al * dec or dec < 1e-12:
                    break
            al *= 0.5
            if al < 1e-12:
                break
        m = mn
    o = v_eval(m, P, G, 0.0, False)
    adm = bool(np.all(np.diff(m)[:ke] >= -1e-14 * M) and np.all(m[1:] / G['x'][1:] ** 2 < 1)
               and np.isfinite(o['J']) and dec < 1e-9)
    return o['J'], m, adm

def v_cold(P, G, M):
    """E_min : minimisation froide avec contrainte d>=0 par ensemble actif externe
    (bord de masse k_e balaye). Methode distincte du solveur thermique."""
    x = G['x']; N = G['N']
    QA = v_Finv(G['b'][1:])
    mA = np.concatenate([[0.0], x[1:] ** 2 * QA])
    if M >= mA[-1]:
        m0 = M * mA / mA[-1]
        J, m, adm = _cold_fixed_edge(P, G, M, N, m0)
        return dict(E=J, m=m, ke=N, adm=adm, xe=x[-1])
    ke0 = int(np.searchsorted(mA, M))
    m0 = np.minimum(mA, M)
    cache = {}
    def Jk(ke):
        ke = int(min(max(ke, 2), N))
        if ke not in cache:
            J, m, adm = _cold_fixed_edge(P, G, M, ke, m0)
            cache[ke] = (J if adm else np.inf, m, adm, J)
        return cache[ke][0]
    # balayage grossier puis fin
    step = max(1, N // 100)
    ks = list(range(max(2, ke0 - 30 * step), min(N, ke0 + 30 * step) + 1, step))
    Js = [Jk(k) for k in ks]
    kbest = ks[int(np.argmin(Js))]
    for k in range(max(2, kbest - step), min(N, kbest + step) + 1):
        Jk(k)
    kfin = min((k for k in cache), key=lambda k: cache[k][0])
    J, m, adm, Jraw = cache[kfin]
    return dict(E=J, m=m, ke=kfin, adm=adm, xe=x[kfin], window=(ks[0], ks[-1]))

# ---------------- diagnostics ----------------
def v_diag(o, P, G):
    x = G['x']; d = o['d']; ds = o['ds']; m = o['m']
    xm = 0.5 * (x[1:] + x[:-1])
    core = d >= ds
    if not np.any(core) or ds == 0:
        xf = 0.0
    else:
        k = np.max(np.where(core)[0])
        if k + 1 < len(d):
            # zero de H = lam (ds - d) - t mu (H est C^1, alors que d a une racine carree
            # juste hors du coeur) : interpolation lineaire de H entre centres de coquilles
            H = P['lam'] * (ds - d[k:k + 2]) - o['t'] * o['mu'][k:k + 2]
            xf = xm[k] + (-H[0]) * (xm[k + 1] - xm[k]) / (H[1] - H[0])
        else:
            xf = x[-1]
        if not np.all(core[:k + 1]):
            xf = -xf  # coeur non connexe : signale par signe negatif
    Mc = np.sum(G['dV'] * np.maximum(d - ds, 0.0))
    return dict(rf_kpc=xf * P['rM_kpc'], Mc_over_M=Mc / o['M'], Mc=Mc,
                Bedge=P['lam'] * d[-1] + o['t'] * o['mu'][-1])

def v_mass_at(o, G, xq):
    """masse reduite cumulee m(x) exacte pour densite constante par coquille."""
    x = G['x']; m = o['m']; d = o['d']
    xq = np.atleast_1d(xq)
    k = np.clip(np.searchsorted(x, xq) - 1, 0, len(d) - 1)
    return m[k] + d[k] * (xq ** 3 - x[k] ** 3) / 3.0

def v_Vc(o, P, G, r_kpc):
    xq = np.atleast_1d(r_kpc) / P['rM_kpc']
    Q = v_mass_at(o, G, xq) / xq ** 2
    return P['Vf_kms'] * np.sqrt(xq * (v_bfun(xq, P['alpha']) + Q))

def v_Vloi(P, r_kpc):
    xq = np.atleast_1d(r_kpc) / P['rM_kpc']
    b = v_bfun(xq, P['alpha'])
    return P['Vf_kms'] * np.sqrt(xq * (b + v_Finv(b)))

# ---------------- solveur a energie donnee ----------------
class v_Branch:
    """Garde des solutions en memoire pour demarrages a chaud."""
    def __init__(self, P, N, M, a=0.05, N0=64, tcold=(4e-4, 2e-4, 1e-4)):
        self.P = P; self.N = N; self.a = a; self.N0 = N0
        self.G = v_grid(P, N, a); self.M = M; self.cache = {}; self.coarse = {}
        self.Emin = None; self.tcold = tcold
    def sol(self, t):
        key = float(t)
        if key in self.cache:
            return self.cache[key]
        m0 = None
        if self.coarse:
            ks = np.array(list(self.coarse.keys()))
            kn = ks[np.argmin(np.abs(np.log(ks) - np.log(key)))]
            if abs(np.log(kn / key)) < 0.7:
                m0 = self.coarse[kn]
        sols = v_solve_nested(self.P, self.N, key, self.M, a=self.a, N0=self.N0, m0_coarse=m0)
        o = sols[-1][1]
        self.coarse[key] = sols[0][1]['m']
        self.cache[key] = o
        return o
    def E(self, t):
        return self.sol(t)['E']
    def emin(self):
        if self.Emin is None:
            # minimum froid par ensemble actif (t=0) ; controle : E(t=1e-3) thermique >= E_min
            c = v_cold(self.P, self.G, self.M)
            self.cold = c
            self.Emin = c['E']
            self.Emin_check = None
        return self.Emin
    def emin_check(self, tc=1e-3):
        self.Emin_check = self.E(tc) - self.emin()
        return self.Emin_check
    def t_for_E(self, Et, lo=1e-6, hi=5.0):
        f = lambda lt: self.E(np.exp(lt)) - Et
        return np.exp(brentq(f, np.log(lo), np.log(hi), xtol=1e-13, rtol=1e-13))
    def t_for_e(self, e, lo=1e-6, hi=5.0):
        Em = self.emin()
        return self.t_for_E(Em + e * self.M, lo, hi)
    def t_for_rf(self, rf_kpc, lo=1e-5, hi=5.0):
        f = lambda lt: v_diag(self.sol(np.exp(lt)), self.P, self.G)['rf_kpc'] - rf_kpc
        return np.exp(brentq(f, np.log(lo), np.log(hi), xtol=1e-12, rtol=1e-12))
