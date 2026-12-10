# E 1110 library: polarisation during halo formation and fate of the charge.
# Units: kpc, km/s, Msun; time unit kpc/(km/s) = 0.9778 Gyr.
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import brentq, minimize
from scipy.linalg import eigh

G = 4.30091e-6
a0 = 1.2e-10 * 3.0857e19 / 1e6          # (km/s)^2/kpc  (a0 = 1.2e-10 m/s^2)
SS = 248.0                               # sigma_* km/s
RHOBAR0 = 33.2                           # mean charge density today, Msun/kpc^3
K_U = 6.1e12
K1 = np.pi * SS**2 / (2 * G)
TU = 0.97779                             # Gyr per kpc/(km/s)
h = 0.674; OM = 0.315; OL = 1 - OM; H0 = 67.4
RHOCRIT0 = 277.5 * h**2                  # Msun/kpc^3

def E2(z): return OM * (1 + z)**3 + OL
def t_of_z(z):                           # cosmic time, Gyr
    f = lambda x: 1 / ((1 + x) * np.sqrt(E2(x)))
    return quad(f, z, np.inf)[0] * 977.8 / H0
def z_of_t(t): return brentq(lambda z: t_of_z(z) - t, 0, 60)
def Dpen(z): return 25.1 * RHOBAR0 * SS**2 * E2(z)        # birth threshold * rhobar * ss^2
def rho_coex(z): return 12.55 * RHOBAR0 * E2(z)            # Msun/kpc^3

# ---- potential of the law
def Vp(p):
    p = np.minimum(np.abs(p), 0.999 * a0); return 2 * p * ((1 - p / a0)**-0.5 - 1)
def U1(q):
    q = np.minimum(q, 0.999 * a0); s = np.sqrt(1 - q / a0)
    return q**2 / (4 * np.pi * G) * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
def law_p(gb):                            # charge field of the law: Vp(p)=gb
    gb = np.atleast_1d(gb); out = np.zeros_like(gb, dtype=float)
    for i, g in enumerate(gb):
        if g > 0: out[i] = brentq(lambda p: Vp(p) - g, 1e-12 * a0, 0.998 * a0)
    return out

# ---- halo models
def c_DM14(M200, z):
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z**1.21)
    return 10**(a + b * np.log10(M200 * h / 1e12))
class NFW:
    def __init__(s, M200, z, c=None):
        s.z = z; s.rc = RHOCRIT0 * E2(z)
        s.r200 = (3 * M200 / (4 * np.pi * 200 * s.rc))**(1 / 3)
        s.c = c_DM14(M200, z) if c is None else c
        s.rs = s.r200 / s.c; s.mu = np.log(1 + s.c) - s.c / (1 + s.c)
        s.rhos = M200 / (4 * np.pi * s.rs**3 * s.mu); s.M200 = M200
    def rho(s, r): x = r / s.rs; return s.rhos / (x * (1 + x)**2)
    def M(s, r): x = r / s.rs; return 4 * np.pi * s.rhos * s.rs**3 * (np.log(1 + x) - x / (1 + x))
    def vmax(s): return np.sqrt(G * s.M(2.163 * s.rs) / (2.163 * s.rs))
    def edge(s, z=None):
        z = s.z if z is None else z
        return brentq(lambda r: s.rho(r) - rho_coex(z), 1e-4 * s.rs, 1e4 * s.rs)

# mass accretion history: Wechsler et al. 2002, M(z) = M0 exp(-2 a_c z), a_c = 4.1/c_vir(z=0); c_vir ~ 1.25 c200 (my pick)
def mah(M0, z):
    ac = 4.1 / (1.25 * c_DM14(M0, 0.0)); return M0 * np.exp(-2 * ac * z)

# ---- state-field domain object (1102/1103), z-dependent penalty
lam = lambda u: np.sin(np.pi * u / 2)**2
dlam = lambda u: np.pi / 2 * np.sin(np.pi * u)
class Dom:
    def __init__(s, r, rho, q, z):
        s.r = r; s.D = Dpen(z)
        s.A1 = U1(q) + q**2 / (8 * np.pi * G) - rho * SS**2     # without penalty
        s.A = s.A1 + s.D; s.B = q**2 / (8 * np.pi * G)
        rm = 0.5 * (r[1:] + r[:-1]); s.dr = np.diff(r); s.wm = 4 * np.pi * rm**2 / s.dr
        w = np.zeros_like(r); w[1:] += 0.5 * s.dr; w[:-1] += 0.5 * s.dr; s.w = 4 * np.pi * r**2 * w
        n = len(r) - 1; Lm = np.zeros((n, n))
        for j in range(len(s.wm)):
            a, b = j, j + 1; Lm[a, a] += s.wm[j]
            if b < n: Lm[b, b] += s.wm[j]; Lm[a, b] -= s.wm[j]; Lm[b, a] -= s.wm[j]
        s.L = Lm; s.M = np.diag(s.w[:-1] * s.A[:-1] * np.pi**2 / 2)
    def Ksp(s):
        ev = eigh(-s.M, s.L, eigvals_only=True); return max(ev.max(), 0.)
    def F(s, ui, K):
        u = np.append(ui, 0.); du = np.diff(u); lm = lam(u)
        e = s.A1 * lm - s.B * lm**2 + s.D * lm / (1 + lm)
        de = (s.A1 - 2 * s.B * lm + s.D / (1 + lm)**2) * dlam(u)
        f = 0.5 * K * np.sum(s.wm * du**2) + np.sum(s.w * e)
        g = np.zeros_like(u); g[:-1] -= K * s.wm * du; g[1:] += K * s.wm * du; g += s.w * de
        return f, g[:-1]
    def pol_local_min(s, K=K_U):
        """start from the polarised plateau; True if the minimisation stays polarised"""
        n = len(s.r) - 1
        res = minimize(s.F, np.ones(n) * 0.999, args=(K,), jac=True, method='L-BFGS-B',
                       bounds=[(0, 1)] * n, options=dict(maxiter=4000))
        u = np.append(res.x, 0.)
        return (u.max() > 0.5) and (res.fun < 0), res.fun, u

def dom_from_profile(rgrid, Menc, z, N=140):
    """build Dom from enclosed charge mass on a grid; edge at coexistence density"""
    rho = np.gradient(Menc, rgrid) / (4 * np.pi * rgrid**2)
    rw = rho_coex(z); ok = np.where(rho > rw)[0]
    if len(ok) == 0: return None, 0.
    R = rgrid[ok.max()]
    if R <= rgrid[2]: return None, R
    r = np.geomspace(rgrid[0], R, N)
    Mi = np.interp(r, rgrid, Menc); rh = np.interp(r, rgrid, rho)
    return Dom(r, np.maximum(rh, 1e-30), G * Mi / r**2, z), R

def nfw_dom(p, z, N=140):
    R = p.edge(z); r = np.geomspace(1e-3 * p.rs, R, N)
    return Dom(r, p.rho(r), G * p.M(r) / r**2, z), R

# ---- baryons (Plummer)
def Mb_plum(r, Mb, a): return Mb * r**3 / (r**2 + a**2)**1.5

# ---- 1D Lagrangian shell model of the charge (equal-mass shells, isotropic dispersion via L^2)
def jeans_sigma2(p, rmax, Mb=0., a=1.):
    r = np.geomspace(1e-4 * p.rs, rmax, 3000)
    g = G * (p.M(r) + Mb_plum(r, Mb, a)) / r**2
    integ = p.rho(r) * g
    I = np.concatenate([[0], cumulative_trapezoid(integ, r)])
    s2 = (I[-1] - I) / p.rho(r)
    return r, s2

def sample_nfw(p, rmax, mshell, rng, Mb=0., a=1.):
    Mtot = p.M(rmax); n = int(Mtot / mshell)
    rr = np.geomspace(1e-5 * p.rs, rmax, 6000); MM = p.M(rr)
    u = (np.arange(n) + rng.random(n)) / n * Mtot
    r = np.interp(u, MM, rr)
    rj, s2 = jeans_sigma2(p, rmax, Mb, a); s = np.sqrt(np.interp(r, rj, s2))
    vr = rng.normal(size=n) * s; vt1 = rng.normal(size=n) * s; vt2 = rng.normal(size=n) * s
    return r, vr, r**2 * (vt1**2 + vt2**2)

def profile_from_shells(r, m, z, nb=60):
    rs_ = np.sort(r); Mc = np.arange(1, len(rs_) + 1) * m
    edges = np.geomspace(max(rs_[0], 1e-3), rs_[-1] * 1.0001, nb + 1)
    cnt, _ = np.histogram(rs_, edges); rc = np.sqrt(edges[1:] * edges[:-1])
    rho = cnt * m / (4 / 3 * np.pi * (edges[1:]**3 - edges[:-1]**3))
    # light smoothing in log
    rho_s = np.convolve(np.pad(rho, 1, mode='edge'), [0.25, 0.5, 0.25], mode='valid')
    Menc = np.interp(rc, rs_, Mc)
    return rc, rho_s, Menc

def domain_from_shells(r, m, z, N=120):
    rc, rho, Menc = profile_from_shells(r, m, z)
    ok = np.where(rho > rho_coex(z))[0]
    if len(ok) == 0 or ok.max() < 3: return None, 0.
    R = rc[ok.max()]
    rg = np.geomspace(rc[0], R, N)
    rh = np.exp(np.interp(np.log(rg), np.log(rc), np.log(np.maximum(rho, 1e-30))))
    Mi = np.interp(rg, rc, Menc)
    return Dom(rg, rh, G * Mi / rg**2, z), R

class ShellRun:
    """mode 'gkr': phase evaluated every dt_phase; 'dust': Newtonian dust throughout"""
    def __init__(s, M0, z0, Mb, a, mshell, mode='gkr', seed=1, eps=0.03, vin=0.8, lfac=0.5,
                 z_dust=None, accrete=True):
        s.M0, s.Mb, s.a, s.m, s.mode, s.eps = M0, Mb, a, mshell, mode, eps
        s.rng = np.random.default_rng(seed); s.z = z0; s.t = t_of_z(z0) / TU
        p = NFW(mah(M0, z0), z0); R = p.edge(z0)
        s.r, s.vr, s.L2 = sample_nfw(p, R, mshell, s.rng, Mb, a)
        s.injected = p.M(R); s.vin, s.lfac = vin, lfac
        s.pol = False; s.lam_r = None; s.lam = None; s.dlam = None; s.Rdom = 0.
        s.z_dust = z_dust; s.accrete = accrete; s.log = []; s.events = []
    def target_mass(s, z):
        p = NFW(mah(s.M0, z), z); R = p.edge(z); return p.M(R), R, p
    def lam_at(s, r):
        if not s.pol: return np.zeros_like(r), np.zeros_like(r)
        lr = np.interp(r, s.lam_r, s.lam, left=s.lam[0], right=0.)
        dl = np.interp(r, s.lam_r, s.dlam, left=0., right=0.)
        return lr, dl
    def accel(s):
        o = np.argsort(s.r); rs_ = s.r[o]
        Mc = (np.arange(len(rs_)) + 0.5) * s.m
        Mc_full = np.empty_like(Mc); Mc_full[o] = Mc
        r = s.r; r2e = r**2 + s.eps**2
        gb = G * Mb_plum(r, s.Mb, s.a) / r2e; p = G * Mc_full / r2e
        lr, dl = s.lam_at(r)
        a = -(gb + (1 - lr)**2 * p - lr * Vp(p)) + SS**2 * dl + s.L2 / r**3
        return a
    def phase_check(s):
        if s.mode != 'gkr' or (s.z_dust is not None and s.z <= s.z_dust):
            if s.pol: s.events.append((s.t * TU, s.z, 'off-dust'))
            s.pol = False; return
        d, R = domain_from_shells(s.r, s.m, s.z)
        if d is None:
            if s.pol: s.events.append((s.t * TU, s.z, 'off-noedge'))
            s.pol = False; return
        if not s.pol:
            K = d.Ksp(); s.lastK = K
            if K > K_U:
                ok, f, u = d.pol_local_min()
                if ok:
                    s.pol = True; s.events.append((s.t * TU, s.z, 'on', K))
                    s.set_lam(d.r, u, R)
        else:
            ok, f, u = d.pol_local_min()
            if ok: s.set_lam(d.r, u, R)
            else:
                s.pol = False; s.events.append((s.t * TU, s.z, 'off'))
    def set_lam(s, rg, u, R):
        lm = lam(u); s.lam_r = rg; s.lam = lm
        s.dlam = np.gradient(lm, rg); s.Rdom = R
    def inject(s):
        if not s.accrete: return
        Mt, R, p = s.target_mass(s.z)
        n = int((Mt - s.injected) / s.m)
        if n <= 0: return
        V200 = np.sqrt(G * p.M200 / p.r200)
        rn = R * (1 + 0.02 * s.rng.random(n)); vrn = -s.vin * V200 * np.ones(n)
        L2n = (s.lfac * V200 * rn)**2 * s.rng.random(n) * 2
        s.r = np.concatenate([s.r, rn]); s.vr = np.concatenate([s.vr, vrn]); s.L2 = np.concatenate([s.L2, L2n])
        s.injected += n * s.m
    def diag(s):
        r = s.r; m = s.m
        M300 = m * np.sum(r < 0.3); M1 = m * np.sum(r < 1.0)
        rho150 = m * np.sum((r > 0.1) & (r < 0.2)) / (4 / 3 * np.pi * (0.2**3 - 0.1**3))
        rs_ = np.sort(r); Mc = np.arange(1, len(rs_) + 1) * m
        vc = np.sqrt(G * (Mc + Mb_plum(rs_, s.Mb, s.a)) / rs_)
        k = min(len(rs_) - 1, np.argmax(vc[50:]) + 50) if len(rs_) > 60 else np.argmax(vc)
        return dict(t=s.t * TU, z=s.z, pol=int(s.pol), Rdom=s.Rdom, Mtot=m * len(r), M300=M300, M1=M1,
                    rho150=rho150, Vmax=vc[k], rmax=rs_[k])
    def run(s, z_end, dt_myr=0.4, dphase_myr=20., ddiag_myr=50.):
        dt = dt_myr / 1000 / TU; t_end = t_of_z(z_end) / TU
        nph = int(dphase_myr / dt_myr); ndg = int(ddiag_myr / dt_myr); i = 0
        s.phase_check(); a = s.accel()
        while s.t < t_end:
            s.vr += 0.5 * dt * a; s.r += dt * s.vr
            neg = s.r < 1e-4; s.r[neg] = 2e-4 - s.r[neg]; s.vr[neg] = -s.vr[neg]
            s.t += dt; i += 1
            if i % 25 == 0:
                s.z = z_of_t(s.t * TU); s.inject()
                if len(s.vr) != len(s.r): pass
            a = s.accel(); s.vr += 0.5 * dt * a if len(a) == len(s.vr) else 0
            if i % nph == 0: s.phase_check()
            if i % ndg == 0: s.log.append(s.diag())
        return s

# ---- thermalised law state and its cold collapse as dust (Q3)
def law_profile(Mb, a, rmax=3000.):
    r = np.geomspace(1e-4, rmax, 1500)
    gb = G * Mb_plum(r, Mb, a) / r**2; p = law_p(gb); Mc = r**2 * p / G
    return r, np.maximum.accumulate(Mc)

def dust_collapse(Mb, a, rt, N=20000, sig_frac=0.1, t_gyr=3.0, dt_myr=0.1, eps=0.01, seed=2):
    """law-state charge truncated at rt, released as cold dust (isotropic sigma = sig_frac*Vf) with fixed Plummer baryons"""
    rng = np.random.default_rng(seed)
    r, Mc = law_profile(Mb, a); Mt = np.interp(rt, r, Mc); m = Mt / N
    u = (np.arange(N) + rng.random(N)) / N * Mt
    rr = np.interp(u, Mc, r)
    Vf = (G * Mb * a0)**0.25; s = sig_frac * Vf
    vr = rng.normal(size=N) * s; L2 = rr**2 * (rng.normal(size=N)**2 + rng.normal(size=N)**2) * s**2
    dt = dt_myr / 1000 / TU; nst = int(t_gyr / (dt_myr / 1000)); out = []
    def acc(rr):
        o = np.argsort(rr); Mcum = np.empty(N); Mcum[o] = (np.arange(N) + 0.5) * m
        return -G * (Mcum + Mb_plum(rr, Mb, a)) / (rr**2 + eps**2) + L2 / rr**3
    def meas(rr, t):
        rho150 = m * np.sum((rr > 0.1) & (rr < 0.2)) / (4 / 3 * np.pi * (0.2**3 - 0.1**3))
        M300 = m * np.sum(rr < 0.3); M500 = m * np.sum(rr < 0.5)
        return dict(t=t, rho150=rho150, M300=M300, M500=M500)
    rho150_0 = np.interp(0.2, r, Mc) - np.interp(0.1, r, Mc)
    out.append(dict(t=0., rho150=rho150_0 / (4 / 3 * np.pi * (0.2**3 - 0.1**3)), M300=np.interp(0.3, r, Mc), M500=np.interp(0.5, r, Mc)))
    a_ = acc(rr)
    for i in range(1, nst + 1):
        vr += 0.5 * dt * a_; rr += dt * vr
        neg = rr < 1e-4; rr[neg] = 2e-4 - rr[neg]; vr[neg] = -vr[neg]
        a_ = acc(rr); vr += 0.5 * dt * a_
        if i % int(250 / dt_myr) == 0: out.append(meas(rr, i * dt_myr / 1000))
    return Vf, Mt, out
