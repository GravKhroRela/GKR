"""Dossier 1130, Part A (verifier V): isothermal Jeans core + frozen NFW, rules (a) and (b)."""
import sys
import json
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, '.')
from model import NFW, Hernquist, FB, G, A0
from iso import solve_match, Composite, fit_gnfw, fit_cnfw, fit_gamma, bcg_sigma, iso_profile

M200S = (0.4e15, 1e15, 2e15)
MSS = (0.7e12, 1.5e12, 3e12)
RES = (20.0, 40.0)
SIGS = list(range(200, 501, 10))
SIGS_EXT = list(range(550, 1001, 50))


def metrics(M200, Ms, Re, sig):
    halo, bcg = NFW(M200), Hernquist(Ms, Re)
    sols = solve_match(sig, bcg, halo)
    if not sols:
        return dict(M200=M200, Ms=Ms, Re=Re, sig=sig, ok=False, nsol=0)
    sol = min(sols, key=lambda s: s['r1'])
    c = Composite(sol, sig, bcg, halo)
    rho_tot = lambda r: c.rho(r) + bcg.rho(r)
    g = fit_gamma(rho_tot, 0.003 * halo.r200, 0.03 * halo.r200)
    b, rb = fit_gnfw(c.rho, halo.rs)
    lc, rc = fit_cnfw(c.rho, halo.rs)
    rq = np.logspace(-3, np.log10(sol['r1']), 2000)
    q = G * c.M(rq) / rq ** 2
    qmax = float(np.max(q) / A0)
    rqmax = float(rq[np.argmax(q)])
    q1 = float(G * c.M(sol['r1'] * (1 - 1e-6)) / sol['r1'] ** 2 / A0)
    loc = -(np.log(c.rho(20.0)) - np.log(c.rho(5.0))) / np.log(4.0)
    # checks: continuity at r1
    rr = np.array([sol['r1'] * (1 - 1e-6), sol['r1'] * (1 + 1e-6)])
    dr = np.log(c.rho(rr[0]) / c.rho(rr[1]))
    dm = np.log(c.M(rr[0]) / c.M(rr[1]))
    return dict(M200=M200, Ms=Ms, Re=Re, sig=sig, ok=True, nsol=len(sols),
                rho0=sol['rho0'], r1=sol['r1'], gamma=g, beta=b, rms_b=rb,
                logrc=lc, rms_c=rc, qmax=qmax, rqmax=rqmax, q_r1=q1, beta_loc=loc, drho=dr, dM=dm,
                Mc10=float(c.M(10.0)), Mn10=float((1 - FB) * halo.M(10.0)),
                Mc100=float(c.M(100.0)), Mn100=float((1 - FB) * halo.M(100.0)))


def job(args):
    return metrics(*args)


def sig_bcg(M200, Ms, Re):
    halo, bcg = NFW(M200), Hernquist(Ms, Re)
    a_full, s3_full = bcg_sigma(bcg, halo.M, Re)
    a_ch, _ = bcg_sigma(bcg, lambda r: (1 - FB) * halo.M(r), Re)
    a_bcg, _ = bcg_sigma(bcg, lambda r: 0.0 * r, Re)
    # self-consistent: potential = BCG + final charge (iso core + NFW) with sigma_c = sigma_BCG
    s = a_full
    for _ in range(30):
        sols = solve_match(s, bcg, halo)
        if not sols:
            s_sc = np.nan
            break
        c = Composite(min(sols, key=lambda x: x['r1']), s, bcg, halo)
        snew, _ = bcg_sigma(bcg, c.M, Re)
        if abs(snew - s) < 0.05:
            s = snew
            break
        s = 0.5 * (s + snew)
    s_sc = s
    return dict(M200=M200, Ms=Ms, Re=Re, ap_full=a_full, s3_full=s3_full, ap_charge=a_ch,
                ap_bcgonly=a_bcg, ap_selfcons=s_sc)


def job_b(args):
    return sig_bcg(*args)


def sanity():
    out = []
    # 1. pure isothermal (no BCG): rho r^2 -> 2 sigma^2/(4 pi G) at large r (SIS limit)
    rg = np.logspace(-3, 5, 4000)
    rho, M = iso_profile(1e8, 300.0, None, rg)
    k = np.searchsorted(rg, 3e4)
    out.append('SIS check: rho r^2 4piG/(2 sig^2) at 3e4 kpc = %.4f (-> 1 with oscillations)' % (rho[k] * rg[k] ** 2 * 4 * np.pi * G / (2 * 300.0 ** 2)))
    # King core radius: rho(r_K)=? r0 = sqrt(9 sig^2/(4 pi G rho0)); rho(r0)/rho0 ~ 0.33 (isothermal sphere: 0.3)
    r0 = np.sqrt(9 * 300.0 ** 2 / (4 * np.pi * G * 1e8))
    out.append('King radius %.3f kpc, rho(r0)/rho0 = %.3f (isothermal sphere ~0.33)' % (r0, np.interp(r0, rg, rho) / 1e8))
    # 2. Jeans hydrostatic residual: d ln rho/dr = -G M/(sig^2 r^2)
    bcg = Hernquist(1.5e12, 20.0)
    rho, M = iso_profile(2e8, 400.0, bcg, rg)
    dl = np.gradient(np.log(rho), rg)
    res = dl + G * (M + bcg.M(rg)) / (400.0 ** 2 * rg ** 2)
    m = (rg > 0.1) & (rg < 200)
    out.append('Jeans residual max |res|/|dlnrho/dr| on 0.1-200 kpc = %.2e' % np.max(np.abs(res[m]) / np.abs(dl[m])))
    # 3. fit checks: pure NFW charge -> gNFW beta=1, cNFW rc->small
    h = NFW(1e15)
    out.append('fit check pure NFW: beta = %.4f, log rc = %.2f' % (fit_gnfw(h.rho, h.rs)[0], fit_cnfw(h.rho, h.rs)[0]))
    gn = lambda r: (r / h.rs) ** -0.5 * (1 + r / h.rs) ** -2.5
    cn = lambda r: 1.0 / ((13.8 + r) * (h.rs + r) ** 2)
    out.append('fit check gNFW(beta=0.5): beta = %.4f ; cNFW(rc=13.8): log rc = %.3f' % (fit_gnfw(gn, h.rs)[0], fit_cnfw(cn, h.rs)[0]))
    return out


def verdict(dev, t1, t2):
    return 'OUI' if dev <= t1 else ('PARTIEL' if dev <= t2 else 'NON')


OBS = dict(beta=(0.50, 0.17, 0.34), logrc=(1.14, 0.22, 0.44), gamma=(1.16, 0.09, 0.18))


if __name__ == '__main__':
    grid = [(M, Ms, Re) for M in M200S for Ms in MSS for Re in RES]
    with Pool(2) as p:
        resA = p.map(job, [(M, Ms, Re, s) for (M, Ms, Re) in grid for s in SIGS + SIGS_EXT], chunksize=4)
        resB = p.map(job_b, grid)
        resBm = p.map(job, [(r['M200'], r['Ms'], r['Re'], r['ap_full']) for r in resB])
        resBc = p.map(job, [(r['M200'], r['Ms'], r['Re'], r['ap_charge']) for r in resB])
        resBs = p.map(job, [(r['M200'], r['Ms'], r['Re'], r['ap_selfcons']) for r in resB])
    with open('res_v1130.json', 'w') as f:
        json.dump(dict(A=resA, B=resB, Bm=resBm, Bc=resBc, Bs=resBs, sanity=sanity()),
                  f, default=float)
    print('done')
