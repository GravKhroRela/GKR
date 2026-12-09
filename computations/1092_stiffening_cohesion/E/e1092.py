# Study 1092, E: cohesion that stiffens with its own tension.
# kappa_eff(q) = kappa0 * U1''(q)^n,  U1''(q) = 1/s + 1/s^3 - 1,  s = sqrt(1 - q/a0).
# Energy (spherical, per 4 pi):  J[q] = int r^2 { V(q) - g_b q + (kappa(q)/2) [q'^2 + 2 q^2 / r^2] } dr,
# V(q) = U1(q) - q^2/2 = a0^2 (1-s)^3 (5/3 + s),  V'(q) = 2 q (1/s - 1),  V''(q) = U1''(q) - 1.
# n = 0 reproduces the constant cohesion of study 1087. Solved by Newton on the discrete energy
# (tridiagonal Hessian, Levenberg shift when not positive, backtracking on the energy).
import os, sys, runpy
import numpy as np
from scipy.linalg import solveh_banded, LinAlgError

HERE = os.path.dirname(os.path.abspath(__file__))
G = 4.30091e-6
a0 = 1.132e-10 * 3.0857e19 / 1e6
QMAX = a0*(1 - 1e-10)

def sfun(q): return np.sqrt(np.maximum(1.0 - q/a0, 1e-20))
def V(q):
    s = sfun(q); return a0**2*(1 - s)**3*(5.0/3.0 + s)
def dV(q):
    s = sfun(q); return 2*q*(1/s - 1)
def d2V(q):
    s = sfun(q); return 1/s + 1/s**3 - 2
def U2(q):          # U1''(q)
    s = sfun(q); return 1/s + 1/s**3 - 1
def dU2(q):
    s = sfun(q); return (s**-3 + 3*s**-5)/(2*a0)
def d2U2(q):
    s = sfun(q); return (3*s**-5 + 15*s**-7)/(4*a0**2)

def kfuns(q, k0, n):
    if n == 0:
        z = np.zeros_like(q); return k0 + z, z, z
    g, g1, g2 = U2(q), dU2(q), d2U2(q)
    k = k0*g**n
    k1 = k0*n*g**(n - 1)*g1
    k2 = k0*(n*(n - 1)*g**(n - 2)*g1**2 + n*g**(n - 1)*g2)
    return k, k1, k2

def law_q(gb):
    lo = np.zeros_like(gb); hi = np.full_like(gb, QMAX)
    for _ in range(90):
        mid = 0.5*(lo + hi); big = dV(mid) > gb
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return 0.5*(lo + hi)

class Grid:
    def __init__(self, Rout, N):
        self.x = np.concatenate([[0.0], np.geomspace(1e-3*Rout, Rout, N)])
        x = self.x; xm = np.concatenate([[0.0], 0.5*(x[1:] + x[:-1]), [x[-1]]])
        self.vol = (xm[1:]**3 - xm[:-1]**3)/3.0          # node volumes (int r^2 dr)
        self.vf = (x[1:]**3 - x[:-1]**3)/3.0              # face volumes
        self.dx = np.diff(x)
        self.c = self.vf/self.dx**2

def energy_parts(q, gb, G_, k0, n, want_hess=True):
    x, vol, c = G_.x, G_.vol, G_.c
    k, k1, k2 = kfuns(q, k0, n)
    inv2 = np.zeros_like(x); inv2[1:] = 1/x[1:]**2
    # node terms
    E = np.sum(vol*(V(q) - gb*q + k*q**2*inv2))
    g = vol*(dV(q) - gb + (k1*q**2 + 2*k*q)*inv2)
    hd = vol*(d2V(q) + (k2*q**2 + 4*k1*q + 2*k)*inv2)
    # face terms
    qa, qb = q[:-1], q[1:]; D = qb - qa
    K = 0.5*(k[:-1] + k[1:])
    E += np.sum(c*K*D**2/2)
    g[:-1] += c*(k1[:-1]*D**2/4 - K*D)
    g[1:] += c*(k1[1:]*D**2/4 + K*D)
    hd[:-1] += c*(k2[:-1]*D**2/4 - k1[:-1]*D + K)
    hd[1:] += c*(k2[1:]*D**2/4 + k1[1:]*D + K)
    ho = c*(k1[:-1]*D/2 - k1[1:]*D/2 - K)
    return E, g, hd, ho

def solve(gbf, Rout, k0, n, N=300, q_start=None, maxit=300, tol=1e-10):
    G_ = Grid(Rout, N); x = G_.x
    gb = gbf(np.maximum(x, 1e-12)); gb[0] = 0.0
    ql = law_q(gb)
    if k0 <= 0: return x, ql, dict(it=0, ok=True)
    q = (ql if q_start is None else np.interp(x, *q_start)).copy()
    q[0] = 0.0; q[-1] = ql[-1]
    free = slice(1, len(x) - 1)
    E, g, hd, ho = energy_parts(q, gb, G_, k0, n)
    mu = 0.0; ok = False
    for it in range(maxit):
        gi = g[free]; d = hd[free]; o = ho[1:-1]
        scale = np.abs(d) + 1e-300
        while True:
            ab = np.zeros((2, len(d))); ab[1] = d + mu*scale; ab[0, 1:] = o
            try:
                step = -solveh_banded(ab, gi); break
            except LinAlgError:
                mu = max(1e-6, 10*mu)
        t = 1.0
        while True:
            qn = q.copy(); qn[free] = np.clip(q[free] + t*step, 0.0, QMAX)
            En, gn, hdn, hon = energy_parts(qn, gb, G_, k0, n)
            if En <= E + 1e-4*t*np.dot(gi, step) or t < 1e-6: break
            t *= 0.5
        dq = np.max(np.abs(qn - q))/a0
        q, E, g, hd, ho = qn, En, gn, hdn, hon
        mu = mu*0.1 if t == 1.0 else max(mu, 1e-8)
        if dq < tol or (t < 1e-6 and dq < 1e-7): ok = True; break
    return x, q, dict(it=it, ok=ok, E=E)

if __name__ == '__main__':
    # self-check: n = 0 against the 1087 solver; finite-difference gradient check
    SP = sys.argv[1]
    sys.argv = [sys.argv[0], SP]
    L = runpy.run_path(os.path.join(HERE, '..', '..', '1087_cohesion_vs_mond', 'E', 'e1087.py'), run_name='lib')
    rng = np.random.default_rng(1)
    G_ = Grid(10.0, 60); q = a0*rng.uniform(0.05, 0.9, len(G_.x)); q[0] = 0
    gb = a0*rng.uniform(0.1, 3, len(G_.x))
    for n in (0, 1, 2):
        E, g, hd, ho = energy_parts(q, gb, G_, 0.3, n)
        i = 20; e = 1e-6*a0; qp = q.copy(); qp[i] += e; qm = q.copy(); qm[i] -= e
        fd = (energy_parts(qp, gb, G_, 0.3, n)[0] - energy_parts(qm, gb, G_, 0.3, n)[0])/(2*e)
        fdh = (energy_parts(qp, gb, G_, 0.3, n)[1] - energy_parts(qm, gb, G_, 0.3, n)[1])/(2*e)
        print('n', n, 'grad rel err', abs(fd - g[i])/abs(g[i]), 'hess diag rel err', abs(fdh[i] - hd[i])/abs(hd[i]),
              'hess off rel err', abs(fdh[i + 1] - ho[i])/abs(ho[i]))
    for name in ('DDO154', 'NGC2403', 'NGC3198', 'UGC02953'):
        g_ = [gg for gg in L['GALS'] if gg['name'] == name]
        if not g_: continue
        g_ = g_[0]
        Vbar2 = np.abs(g_['Vg'])*g_['Vg'] + 0.5*np.abs(g_['Vd'])*g_['Vd'] + 0.7*np.abs(g_['Vb'])*g_['Vb']
        gbf = L['make_gb'](g_['r'], Vbar2); Ro = 2*g_['r'][-1]
        xo, po = L['solve_cohesion'](gbf, Ro, 0.3, N=300)
        xn, pn, info = solve(gbf, Ro, 0.3, 0, N=300)
        r = g_['r']
        print(name, 'n=0 vs 1087 max rel diff on data radii',
              np.max(np.abs(np.interp(r, xn, pn) - np.interp(r, xo, po))/np.interp(r, xo, po)), info['it'], info['ok'])
        for n in (1, 2):
            sols = []
            for start in (None, (xn, 0.5*pn), (xn, np.minimum(1.5*pn, 0.99*a0))):
                xs, ps, inf = solve(gbf, Ro, 0.3, n, N=300, q_start=start)
                sols.append((np.interp(r, xs, ps), inf))
            spread = max(np.max(np.abs(s[0] - sols[0][0])/sols[0][0]) for s in sols)
            print('   n', n, 'iters', [s[1]['it'] for s in sols], 'ok', [s[1]['ok'] for s in sols],
                  'max spread between starts', spread)
