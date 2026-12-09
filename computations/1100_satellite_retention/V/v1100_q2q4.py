"""Q2-Q4: equilibrium charge field of a dSph in the polarisable host; global scan."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from v1100_core import *

rows = load()


def tol_dex(d, pred):
    s = d['sig']; e = d['sig_em'] if pred < s else d['sig_ep']
    return max(0.1, 2 * e / (s * np.log(10)))


# ---------- method 1: protocol 1D EFE ----------
def m1(d, Ups, Mmw, kap):
    Ms = 10**d['logMs'] * Ups / 2; a = d['rh_sph'] / 1e3; r = 4 / 3 * a
    gs = G * Mplum(r, Ms, a) / r**2
    gbh = G * Mmw / d['dGC']**2; ph = Vp_inv(gbh)
    out = []
    for gt in (gbh + gs, np.hypot(gbh, gs)):
        x = brentq(lambda x: Vp(ph + x) + kap * x / r**2 - gt, 0, A0 - ph - 1e-9)
        out.append(x)
    ps = 0.5 * (out[0] + out[1])
    return [sigma_from_g(gs + x, r) for x in (ps, out[0], out[1])]


# ---------- method 2: linear anisotropic Poisson + cohesion (Fourier, Plummer) ----------
def gc_lin(r, Ms, a, nupar, nuperp, kap):
    k = np.linspace(1e-6, 80 / a, 200001)
    al = nuperp + kap * k * k; be = max(nupar - nuperp, 1e-14)
    I = 2 / (k * k * np.sqrt(al * be)) * np.arctan(np.sqrt(be / al))
    x = k * r
    j1 = np.sin(x) / x**2 - np.cos(x) / x
    f = k**3 * plummer_hat(k, Ms, a) * j1 * I
    return G / np.pi * np.trapezoid(f, k)


def m2(d, Ups, Mmw, kap, host=True):
    Ms = 10**d['logMs'] * Ups / 2; a = d['rh_sph'] / 1e3; r = 4 / 3 * a
    gs = G * Mplum(r, Ms, a) / r**2
    if host:
        gbh = G * Mmw / d['dGC']**2; ph = Vp_inv(gbh)
        nupar, nuperp = Vpp(ph), Vp(ph) / ph
    gc = gc_lin(r, Ms, a, nupar, nuperp, kap)
    return sigma_from_g(gs + gc, r), gc / ph


# ---------- method 3: nonlinear local vector EFE, orientation-averaged (kappa=0) ----------
def m3(d, Ups, Mmw):
    Ms = 10**d['logMs'] * Ups / 2; a = d['rh_sph'] / 1e3; r = 4 / 3 * a
    gs = G * Mplum(r, Ms, a) / r**2
    gbh = G * Mmw / d['dGC']**2; ph = Vp_inv(gbh)
    mu, w = np.polynomial.legendre.leggauss(48)
    acc = 0
    for mi, wi in zip(mu, w):
        gvec = np.array([gs * np.sqrt(1 - mi**2), 0, gbh + gs * mi])   # host along z, sat along r^
        gm = np.linalg.norm(gvec); P = Vp_inv(gm) * gvec / gm
        dp = P - np.array([0, 0, ph])
        rhat = np.array([np.sqrt(1 - mi**2), 0, mi])
        acc += 0.5 * wi * dp @ rhat
    return sigma_from_g(gs + acc, r)


# ---------- isolated: nonlinear spherical eq:coh (finite differences, Newton) ----------
def isolated(d, Ups, kap):
    Ms = 10**d['logMs'] * Ups / 2; a = d['rh_sph'] / 1e3; r12 = 4 / 3 * a
    if kap == 0:
        gs = G * Mplum(r12, Ms, a) / r12**2
        return sigma_from_g(gs + Vp_inv(gs), r12)
    N = 3000; R = 60 * a
    r = np.linspace(R / N, R, N); h = r[1] - r[0]
    gb = G * Mplum(r, Ms, a) / r**2
    q = np.array([Vp_inv(x) for x in gb])
    qR = q[-1]
    for it in range(60):
        qm = np.concatenate([[0.0], q[:-1]]); qp = np.concatenate([q[1:], [qR]])
        lap = (qp - 2 * q + qm) / h**2 + (qp - qm) / (h * r) - 2 * q / r**2
        F = -kap * lap + Vp(q) - gb
        main = -kap * (-2 / h**2 - 2 / r**2) + Vpp(q)
        lo = -kap * (1 / h**2 - 1 / (h * r)); up = -kap * (1 / h**2 + 1 / (h * r))
        from scipy.sparse import diags
        from scipy.sparse.linalg import spsolve
        J = diags([lo[1:], main, up[:-1]], [-1, 0, 1], format='csc')
        dq = spsolve(J, -F)
        lamb = 1.0
        while np.any(q + lamb * dq >= A0) or np.any(q + lamb * dq < 0):
            lamb /= 2
        q = q + lamb * dq
        if np.max(np.abs(dq)) < 1e-10 * A0:
            break
    qi = np.interp(r12, r, q)
    return sigma_from_g(G * Mplum(r12, Ms, a) / r12**2 + qi, r12)


# ---------- non-polarisable: Newtonian stars + NFW inherited halo ----------
def nfw_sigma(d, Ups, M200):
    Ms = 10**d['logMs'] * Ups / 2; a = d['rh_sph'] / 1e3; r = 4 / 3 * a
    h = 0.7; rho_c = 277.5 * h * h  # Msun/kpc^3
    R200 = (3 * M200 / (4 * np.pi * 200 * rho_c))**(1 / 3)
    c = 10**(1.025 - 0.097 * np.log10(M200 / (1e12 / h)))   # Dutton & Maccio 2014, z=0
    rs = R200 / c; mu = lambda x: np.log(1 + x) - x / (1 + x)
    Mh = M200 * mu(r / rs) / mu(c)
    return sigma_from_g(G * (Mh + Mplum(r, Ms, a)) / r**2, r)


if __name__ == "__main__":
    # validation of method 2: isotropic nu=1, kappa=0 must give Newtonian Plummer field
    d0 = rows[0]; a = d0['rh_sph'] / 1e3; Ms = 10**d0['logMs']
    for rr in [0.5 * a, 4 / 3 * a, 3 * a]:
        print("check m2 isotropic: r=%.3f  gc=%.5f  Newton=%.5f" % (rr, gc_lin(rr, Ms, a, 1, 1 + 1e-12, 0), gplum(rr, Ms, a)))

    print("\n== Q2/Q3 reference set: Ups_V=2, M_MW=6e10 ==")
    for kap in (0.0, 0.1):
        print("\n kappa = %.1f kpc^2" % kap)
        print(" %-9s %6s | %6s %6s %6s | %6s %5s | %6s | %6s %6s | tol" %
              ("nom", "s_obs", "M1", "M1al", "M1pp", "M2", "dp/ph", "M3", "iso", "NFW9.5"))
        for d in rows:
            s1, s1a, s1p = m1(d, 2, 6e10, kap)
            s2, rat = m2(d, 2, 6e10, kap)
            s3 = m3(d, 2, 6e10) if kap == 0 else np.nan
            si = isolated(d, 2, kap)
            sn = nfw_sigma(d, 2, 10**9.5)
            print(" %-9s %6.2f | %6.2f %6.2f %6.2f | %6.2f %5.2f | %6.2f | %6.2f %6.2f | %.2f"
                  % (d['nom'], d['sig'], s1, s1a, s1p, s2, rat, s3, si, sn, tol_dex(d, s2)))

    print("\n== non-polarisable Newtonian + NFW halo (Ups=2), sigma for M200 = 1e9, 3e9, 1e10 ==")
    for d in rows:
        print(" %-9s obs %.2f  NFW: %s" % (d['nom'], d['sig'], "  ".join("%.2f" % nfw_sigma(d, 2, M) for M in (1e9, 3e9, 1e10))))

    print("\n== Q4: global scan ==")
    Ups_g = np.linspace(1, 3, 9); Mmw_g = np.array([5e10, 6e10, 7e10]); kap_g = np.array([0, 0.05, 0.1])
    best = {}
    for meth in ("M1", "M2", "ISO"):
        bestn, bestset, bestres = -1, None, None
        for U, Mm, k in itertools.product(Ups_g, Mmw_g, kap_g):
            if meth == "ISO" and Mm != 6e10:
                continue
            res = []
            for d in rows:
                s = (m1(d, U, Mm, k)[0] if meth == "M1" else m2(d, U, Mm, k)[0] if meth == "M2" else isolated(d, U, k))
                dl = np.log10(s / d['sig'])
                res.append((d['nom'], s, dl, abs(dl) <= tol_dex(d, s)))
            n = sum(x[3] for x in res)
            # tie-break: smaller rms dex
            score = (n, -np.sqrt(np.mean([x[2]**2 for x in res])))
            if bestset is None or score > bestscore:
                bestscore, bestset, bestres = score, (U, Mm, k), res
        print("\n %s best: Ups=%.2f M_MW=%.0e kappa=%.2f -> %d/8 pass, rms=%.3f dex"
              % (meth, *bestset, bestscore[0], -bestscore[1]))
        for x in bestres:
            print("   %-9s pred %.2f  dlog %+.3f  %s" % (x[0], x[1], x[2], "PASS" if x[3] else "fail"))
    # M3 (kappa=0) best
    bestscore = None
    for U, Mm in itertools.product(Ups_g, Mmw_g):
        res = [(d['nom'], m3(d, U, Mm)) for d in rows]
        dls = [np.log10(s / d['sig']) for (n_, s), d in zip(res, rows)]
        n = sum(abs(dl) <= tol_dex(d, s) for dl, (n_, s), d in zip(dls, res, rows))
        sc = (n, -np.sqrt(np.mean(np.square(dls))))
        if bestscore is None or sc > bestscore:
            bestscore, bs, br = sc, (U, Mm), list(zip(res, dls))
    print("\n M3 (nonlinear local, kappa=0) best: Ups=%.2f M_MW=%.0e -> %d/8, rms=%.3f" % (*bs, bestscore[0], -bestscore[1]))
    for (n_, s), dl in br:
        print("   %-9s pred %.2f dlog %+.3f" % (n_, s, dl))

    print("\n== Q5: Ups_V needed per object (M2, M_MW=6e10, kappa=0) to reach sigma_obs ==")
    for d in rows:
        f = lambda U: m2(d, U, 6e10, 0)[0] - d['sig']
        try:
            Un = brentq(f, 0.5, 2000)
        except ValueError:
            Un = np.nan
        f2 = lambda U: isolated(d, U, 0) - d['sig']
        try:
            Ui = brentq(f2, 0.5, 2000)
        except ValueError:
            Ui = np.nan
        print("   %-9s Ups_V needed: host %.1f  isolated %.1f" % (d['nom'], Un, Ui))
