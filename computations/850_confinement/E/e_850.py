# Study 850 -- E. python3 -I -B e_850.py > e_850_output.txt
import io, contextlib, numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
s = open('computations/842_baryons_small_halos/E/e_842.py').read().split("print('eps(M) at z=0 :')")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(s)
A0v = 1.132e-10; Bv = 6 * A0v; Apol = Bv ** 2 / (2 * np.pi * G); Ups = 5.96e5; kap = 10.0
W0p = 1.6565e-3 / (16 * np.pi) * Apol
c_ = 2.998e8; kL = (c_ / (5252e3 * 3.0857e19)) ** 2
Dy2 = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
G2L = lambda y: y ** 3 - ((1 + 9 * y * y) ** 1.5 - 1) / 27
def y_of_g(g): return brentq(lambda y: Bv * (2 * y - Dy2(y)) - g, 0, 1e9)
gl = lambda gN: np.sqrt(gN * A0v) if gN < 1e-6 * A0v else (gN + A0v if gN > 1e3 * A0v else glaw(gN))
def Mb_ret(M200, z=0.0, fr=0.2):
    base = 1.3 * mstar_of(M200); return max(base, fr * FB * M200) if M200 >= Mc(z) else base
print(f'W0p = {W0p:.3e} Pa ; A_pol = {Apol:.3e} Pa')
def profil(M200):
    R2 = R200of(M2 := M200); c = cDM(M2); rs = R2 / c; rhos = M2 / (4 * np.pi * rs ** 3 * mf(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2)
    Mr = lambda r: M2 * mf(r / rs) / mf(c)
    def sig2(r):
        return quad(lambda x: rho(x) * G * Mr(x) / x ** 2, r, 200 * R2, limit=200)[0] / rho(r)
    try: Rs = Rsp(M2, 0.0, 1.5)
    except ValueError: Rs = 1.8 * R2
    return R2, rho, sig2, Rs
fc = 1 - OMB / OMM
def bilan(M200, r, Mb, forme, eb):
    R2, rho, sig2, Rs = profil(M200)
    y = y_of_g(gl(G * Mb / r ** 2))
    vol = Apol * abs(G2L(y)); Ems = kap / 2 * fc * rho(r) * 3 * sig2(r) if r < Rs else 0.0
    if forme == 'F0': D = vol - Ems
    elif forme == 'F1': D = vol + Ems
    else: D = vol + Ems - eb
    return D - 2 * Ups / r
res = {}
for forme, eb in (('F0', 0), ('F1', 0), ('F2', W0p), ('F2/3', W0p / 3), ('F2x3', 3 * W0p)):
    print(f'\nForme {forme}' + (f' (eps_b = {eb:.2e} Pa)' if eb else ''))
    ok_a = ok_b = 0
    for l in (10, 11, 12, 13):
        M2 = 10 ** l * MS; Mb = Mb_ret(M2); R2, rho, sig2, Rs = profil(M2)
        rr = np.geomspace(0.01 * R2, 20 * R2, 600)
        D = np.array([bilan(M2, r, Mb, forme[:2], eb) for r in rr])
        souple = D > 0
        # edge = first radius (from the centre) where the domain stops advancing
        idx = np.where(~souple)[0]; re = rr[idx[0]] if len(idx) else rr[-1]
        inner = souple[rr <= 0.15 * R2].all()
        a = 0.7 <= re / Rs <= 1.3; ok_a += a; ok_b += inner
        print(f'  M200 = 1e{l} : R_sp = {Rs/R2:.2f} R200 ; edge r_e = {re/R2:6.2f} R200 = {re/Rs:5.2f} R_sp -> (a) {"oui" if a else "non"} ; r <= 0.15 R200 soft : {"oui" if inner else "NO"}')
    v = 'CONFINED-YES' if (ok_a == 4 and ok_b == 4) else ('CONFINED-PARTIAL' if ok_a >= 2 else 'CONFINED-NO')
    res[forme] = v; print(f'  -> {v}')
print('\nInformation : clusters (form F2, eps_b = W0p) : soft at the centre ?')
for l in (14, 15):
    M2 = 10 ** l * MS; Mb = 0.12 * M2; R2, rho, sig2, Rs = profil(M2)
    for x in (0.1, 0.5, 1.0):
        print(f'  M200 = 1e{l}, r = {x} R200 : bilan F2 = {bilan(M2, x * R2, Mb, "F2", W0p):+.2e} Pa ; E_ms = {kap/2*fc*rho(x*R2)*3*sig2(x*R2):.2e} Pa')
print('\nOrders of magnitude at the edge (M200 = 1e12) :')
M2 = 1e12 * MS; Mb = Mb_ret(M2); R2, rho, sig2, Rs = profil(M2)
for x in (0.5, 0.99, 1.01, 2.0, 4.0):
    r = x * Rs; y = y_of_g(gl(G * Mb / r ** 2))
    print(f'  r = {x} R_sp : A_pol|G2L| = {Apol*abs(G2L(y)):.2e} ; E_ms = {(kap/2*fc*rho(r)*3*sig2(r) if r < Rs else 0):.2e} ; 2Ups/r = {2*Ups/r:.2e} ; W0p = {W0p:.2e} Pa')
