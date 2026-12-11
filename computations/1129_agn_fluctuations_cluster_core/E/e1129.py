"""Dossier 1129 (E): spherical self-gravitating shell code; frozen charge in a cluster core shaken by
AGN-driven central gas cycles. Units: kpc, Gyr, Msun.
"""
import numpy as np, time
from scipy.optimize import least_squares
from scipy.integrate import cumulative_trapezoid

KMS = 1.0227                                  # kpc/Gyr per km/s
G = 4.30091e-6 * KMS**2                       # kpc^3 Msun^-1 Gyr^-2
H = 0.7; Z = 0.25; OM = 0.3
RHO_CRIT = 277.5 * H**2 * (OM * (1 + Z)**3 + 1 - OM)
FB = 0.156
RMAX = 300.0
out = []
def say(s=""):
    print(s, flush=True); out.append(s)

def c200(M):
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * Z**1.21); b = -0.101 + 0.026 * Z
    return 10**(a + b * np.log10(M * H / 1e12))

def setup(M200):
    c = c200(M200); R200 = (3 * M200 / (4 * np.pi * 200 * RHO_CRIT))**(1 / 3); rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    Mc = lambda r: (1 - FB) * M200 * m(r / rs) / m(c)
    rhoc = lambda r: (1 - FB) * M200 / (4 * np.pi * rs**3 * m(c)) / ((r / rs) * (1 + r / rs)**2)
    return R200, rs, Mc, rhoc

def hern(M, a):
    return lambda r: M * r**2 / (r + a)**2

def energy_needed(M200, rcore=15.0):
    R200, rs, Mc, rhoc = setup(M200)
    r = np.logspace(-1, np.log10(RMAX), 4000)
    def W(rho):
        M = cumulative_trapezoid(4 * np.pi * r**2 * rho, r, initial=0)
        return -np.trapezoid(G * M * 4 * np.pi * r * rho, r)
    rho_cusp = rhoc(r)
    rho_core = rhoc(r) * r / (r + rcore)
    # renormalise inside 100 kpc so that the mass at 100 kpc is the same
    sel = r <= 100
    Mcusp = np.trapezoid(4 * np.pi * r[sel]**2 * rho_cusp[sel], r[sel])
    Mcore = np.trapezoid(4 * np.pi * r[sel]**2 * rho_core[sel], r[sel])
    rho_core = np.where(sel, rho_core * Mcusp / Mcore, rho_cusp)
    dW = W(rho_core) - W(rho_cusp)       # potential energy rise (positive)
    return dW / 2, Mcusp                  # virial: total energy change = dW/2

def sample(M200, N, seed):
    rng = np.random.default_rng(seed)
    R200, rs, Mc, rhoc = setup(M200)
    lr = rng.uniform(np.log(0.3), np.log(RMAX), N)
    r = np.exp(lr)
    w = 4 * np.pi * r**3 * rhoc(r)
    mass = w / w.sum() * Mc(RMAX)
    return r, mass, R200, rs, Mc, rhoc

def run(M200, Mg, tret, ncyc, period=0.3, N=16000, dt=2e-4, seed=1, control=False, eps=0.2):
    r, mass, R200, rs, Mc, rhoc = sample(M200, N, seed)
    Mbcg = hern(1e12, 30.0 / 1.815)
    ag = 5.0
    Mgas_shape = lambda rr: rr**2 / (rr + ag)**2
    Mext = lambda rr: np.where(rr > RMAX, Mc(rr) - Mc(RMAX), 0.0)
    # Jeans velocities in the initial total potential (gas at full mass)
    rg = np.logspace(np.log10(0.1), np.log10(3 * RMAX), 3000)
    Mt = Mc(rg) + Mbcg(rg) + Mg * Mgas_shape(rg)
    integrand = rhoc(rg) * G * Mt / rg**2
    tail = np.trapezoid(integrand, rg) - cumulative_trapezoid(integrand, rg, initial=0)
    sig = np.sqrt(np.interp(r, rg, tail / rhoc(rg)))
    rng = np.random.default_rng(seed + 7)
    vr = rng.normal(0, sig); vt = np.sqrt(rng.normal(0, sig)**2 + rng.normal(0, sig)**2)
    L = r * vt
    def gas_mass(t):
        if control:
            return Mg
        tc = t % period
        return Mg * min(1.0, tc / tret) if tc < tret else Mg   # expelled at tc=0, linear return over tret
    def acc(r, t):
        order = np.argsort(r)
        cm = np.cumsum(mass[order]) - 0.5 * mass[order]
        Menc = np.empty_like(r); Menc[order] = cm
        Mtot = Menc + Mbcg(r) + gas_mass(t) * Mgas_shape(r) + Mext(r)
        return -G * Mtot * r / (r**2 + eps**2)**1.5 + L**2 / r**3
    T = ncyc * period
    nstep = int(T / dt)
    a = acc(r, 0.0)
    hist_edges = np.logspace(0, np.log10(150), 31)
    hist = np.zeros(len(hist_edges) - 1); nh = 0
    t = 0.0
    for k in range(nstep):
        vr += 0.5 * dt * a
        r += dt * vr
        neg = r < 0
        r[neg] = -r[neg]; vr[neg] = -vr[neg]
        r = np.maximum(r, 1e-3)
        t += dt
        a = acc(r, t)
        vr += 0.5 * dt * a
        if k > nstep - int(0.6 / dt) and k % 50 == 0:
            hist += np.histogram(r, bins=hist_edges, weights=mass)[0]; nh += 1
    rmid = np.sqrt(hist_edges[1:] * hist_edges[:-1])
    vol = 4 / 3 * np.pi * (hist_edges[1:]**3 - hist_edges[:-1]**3)
    rho = hist / nh / vol
    return rmid, rho, R200, rs, Mbcg, Mgas_shape

def fits(rmid, rho, R200, rs, Mbcg, Mgas_shape, Mg_mean):
    ok = (rmid >= 3) & (rmid <= 100) & (rho > 0)
    x, y = rmid[ok], np.log(rho[ok])
    gn = lambda p: p[0] - p[1] * np.log(x / rs) - (3 - p[1]) * np.log(1 + x / rs) - y
    pb = least_squares(gn, [y[0], 1.0], bounds=([-np.inf, 0], [np.inf, 2.5])).x
    cn = lambda p: p[0] - np.log(10**p[1] + x) - 2 * np.log(rs + x) - y
    pc = least_squares(cn, [y[0] + np.log(x[0] * rs**2), 1.0], bounds=([-np.inf, -2], [np.inf, 3])).x
    rb = np.logspace(np.log10(0.003 * R200), np.log10(0.03 * R200), 30)
    rho_c = np.exp(np.interp(np.log(rb), np.log(rmid[rho > 0]), np.log(rho[rho > 0])))
    dM = lambda f: np.gradient(f(rb), rb) / (4 * np.pi * rb**2)
    rho_t = rho_c + dM(Mbcg) + Mg_mean * dM(Mgas_shape)
    gam = -np.polyfit(np.log(rb), np.log(rho_t), 1)[0]
    return pb[1], pc[1], gam

if __name__ == "__main__" or True:
    for M200 in (1e15, 4e14):
        dE, Mcore = energy_needed(M200)
        dE_erg = dE * 1.989e33 * (1e5 / KMS)**2
        say(f"M200={M200:.0e}: energy needed cusp->15 kpc core = {dE_erg:.2e} erg ({dE/Mcore/KMS**2:.2e} (km/s)^2 per Msun of charge <100 kpc)")
    say("AGN mechanical energy 1e44-1e46 erg/s over 3 Gyr: 9.5e60-9.5e62 erg -> C1 ratio see above")
    t0 = time.time()
    rmid, rho, R200, rs, Mb, Mgs = run(1e15, 5e10, 0.1, 25, control=True)
    b, lc, g = fits(rmid, rho, R200, rs, Mb, Mgs, 5e10)
    say(f"CONTROL (no cycles, Mg=5e10 static): beta={b:.2f} log rcore={lc:.2f} gamma_tot={g:.2f}  [{time.time()-t0:.0f}s]")
    for Mg in (1e10, 5e10, 1e11):
        for tret in (0.1, 0.3):
            t0 = time.time()
            rmid, rho, R200, rs, Mb, Mgs = run(1e15, Mg, tret, 25)
            mean_g = Mg * (1 - 0.5 * tret / 0.3)
            b, lc, g = fits(rmid, rho, R200, rs, Mb, Mgs, mean_g)
            say(f"Mg={Mg:.0e} tret={tret}: beta={b:.2f} log rcore={lc:.2f} gamma_tot={g:.2f}  [{time.time()-t0:.0f}s]")
    open("/home/claude/gkr/dossier_1129/E/out_e1129.txt", "w").write("\n".join(out) + "\n")
