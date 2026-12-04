# Study 850c -- E. Growth with the F2 edge (eps_b = W0p, and W0p/3 as control). python3 -I -B e_850c.py > e_850c_output.txt
import io, contextlib, numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
s = open('computations/842_baryons_small_halos/E/e_842.py').read().split("print('eps(M) at z=0 :')")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
A0v = 1.132e-10; Bv = 6 * A0v; Apol = Bv ** 2 / (2 * np.pi * G); Ups = 5.96e5; kap = 10.0
W0p = 1.6565e-3 / (16 * np.pi) * Apol; fc = 1 - OMB / OMM
Dy2 = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
G2L = lambda y: y ** 3 - ((1 + 9 * y * y) ** 1.5 - 1) / 27
gl = lambda gN: np.sqrt(gN * A0v) if gN < 1e-6 * A0v else (gN + A0v if gN > 1e3 * A0v else glaw(gN))
def y_of_g(g): return brentq(lambda y: Bv * (2 * y - Dy2(y)) - g, 0, 1e9)
def Mb_ret(M200, z, fr=0.2):
    base = 1.3 * mstar_of(M200); return max(base, fr * FB * M200) if M200 >= Mc(z) else base
def bord_F2(M200, Mb, eb, z):
    R2 = R200of(M200); c = cDM(M200); rs = R2 / c; rhos = M200 / (4 * np.pi * rs ** 3 * mf(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2); Mr = lambda r: M200 * mf(r / rs) / mf(c)
    try: Rs = Rsp(M200, min(z, 2.0), 1.5)
    except ValueError: Rs = 1.8 * R2
    def D(r):
        vol = Apol * abs(G2L(y_of_g(gl(G * Mb / r ** 2))))
        Ems = kap / 2 * fc * 3 * quad(lambda x: rho(x) * G * Mr(x) / x ** 2, r, 200 * R2, limit=200)[0] if r < Rs else 0.0
        return vol + Ems - eb - 2 * Ups / r
    rr = np.geomspace(0.01 * R2, 10 * R2, 160)
    for r in rr:
        if D(r) <= 0: return r
    return rr[-1]
def croiss(zs, es):
    def cr(mu):
        def f(la, y):
            a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
            return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
        return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
    s0 = cr(lambda z: 1.0); s1 = cr(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 10 else 1.0)
    return s1.sol(0)[0] / s0.sol(0)[0], s1.sol(np.log(1/1.3))[1] / s0.sol(np.log(1/1.3))[1], s1.sol(np.log(1/1.5))[1] / s0.sol(np.log(1/1.5))[1]
for eb, lab in ((W0p, 'W0p'), (W0p / 3, 'W0p/3')):
    for fr in (0.2, 0.4):
        EB = {}
        for z in ZZ:
            lM = np.arange(8.0, np.log10(MD[z] / MS) + 1e-9, 0.25); e, w = [], []
            for l in lM:
                M2 = 10 ** l * MS; Mb = Mb_ret(M2, z, fr); R = bord_F2(M2, Mb, eb, z)
                e.append(gl(G * Mb / R ** 2) * R ** 2 / G / (Mb + MNFW(R, M2)) - 1); w.append(nST(M2, z) * MNFW(R, M2))
            EB[z] = np.trapezoid(np.array(w) * np.array(e), lM * np.log(10)) / (OMM * RHOC)
        zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
        r8, f3, f5 = croiss(zs, es)
        ok = max(abs(r8 - 1), abs(f3 - 1), abs(f5 - 1)) <= 0.10
        print(f'eps_b = {lab:6s} f_ret = {fr} : eps_bar(z=0) = {EB[0]:+.3f} ; sigma8/LCDM = {r8:.3f} ; fsigma8 z=0,3 : {f3:.3f} ; z=0,5 : {f5:.3f} -> {"OK" if ok else "ECHEC"}')
