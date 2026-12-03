# Dossier 850d -- E. python3 -I -B e_850d.py > e_850d_sortie.txt
import io, contextlib, numpy as np
from scipy.optimize import brentq
src = open('calculs/839_splashback/E/e_839.py').read().split("Mg = 10 ** 10.69")[0]
with contextlib.redirect_stdout(io.StringIO()): exec(src)
A0v = 1.132e-10; Bv = 6 * A0v; Apol = Bv ** 2 / (2 * np.pi * G); W0p = 1.6565e-3 / (16 * np.pi) * Apol
kap, fc = 10.0, 0.84
Dy2 = lambda y: y * (np.sqrt(1 + 9 * y * y) - 3 * y)
G2L = lambda y: y ** 3 - ((1 + 9 * y * y) ** 1.5 - 1) / 27
gl = lambda gN: np.sqrt(gN * A0v) if gN < 1e-6 * A0v else (gN + A0v if gN > 1e3 * A0v else glaw(gN))
def y_of_g(g): return brentq(lambda y: Bv * (2 * y - Dy2(y)) - g, 0, 1e9)
def Mb_of(M200): return 0.2 * 0.156 * M200 if M200 > 1e10 * MS else 1.3 * moster_inv(M200) if False else 0.2 * 0.156 * M200
def halo(M200):
    R2 = R200of(M200); c = cDM(M200); rs = R2 / c; rhos = M200 / (4 * np.pi * rs ** 3 * mf(c))
    rho = lambda r: rhos / ((r / rs) * (1 + r / rs) ** 2); Mr = lambda r: M200 * mf(r / rs) / mf(c)
    return R2, rho, Mr, Rsp(M200, 0.0, 1.5)
def bilan(M200, r, f, forme):
    R2, rho, Mr, Rs = halo(M200); Mb = Mb_of(M200)
    rc = fc * rho(r); s2 = G * Mr(r) / (2 * r)
    y = y_of_g(gl(G * Mb / r ** 2)); G0 = Apol * abs(G2L(y))
    multi = r < Rs
    spring = 1.5 * kap * fc * rho(r) * s2 if multi else 0.0
    if forme == 'F0': dU = (2 - f) * rc * s2 + spring - G0
    else: dU = (2 - f) * rc * s2 - spring - G0 + W0p
    curv0 = 32 * W0p - 3 * Apol * y ** 2 - (18 * spring if forme == 'F2' else -18 * 0)
    return dU, curv0, rc * s2, spring, G0, y
lam = lambda u: u * u * (3 - 2 * u)
def Uu(u, M200, r, f):
    dU, c0, rs2, spring, G0, y = bilan(M200, r, f, 'F2'); l = lam(u)
    gain = Apol * (G2L(l * y) / l if l > 1e-12 else 0.0)
    return 16 * W0p * u * u * (1 - u) ** 2 + gain + (2 - f) * fc * rs2 / fc * l * l + spring * (1 - l) ** 3 + W0p * l
print(f'W0p = {W0p:.2e} Pa ; A_pol = {Apol:.2e} Pa')
verdict = {}
for forme in ('F0', 'F2'):
    print(f'\nForme {forme}')
    for f in (0.0, 1.0):
        nok = 0
        for l in (10, 11, 12, 13):
            M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2)
            rr = np.geomspace(0.02 * Rs, Rs, 200)
            B_ = [bilan(M2, r, f, forme) for r in rr]
            w = rr ** 3                                     # poids volumique en echelle log : dV ~ r^3 dln r
            soft = np.array([b[0] < 0 for b in B_]); nuc = np.array([b[1] < 0 for b in B_])
            fs = (w * soft).sum() / w.sum(); fn = (w * nuc).sum() / w.sum()
            nok += fs >= 0.9
            print(f'  f = {f:.0f}, M200 = 1e{l} : volume souple prefere = {fs:5.1%} ; naissance possible (U\'\'(0)<0) = {fn:5.1%}')
        verdict[(forme, f)] = 'VERROU-LEVE' if nok == 4 else ('PARTIEL' if nok >= 2 else 'NON')
        print(f'  -> {forme}, f = {f:.0f} : {verdict[(forme, f)]}')
print('\nT3 : minimum de U(u) pour F2 (f = 0)')
us = np.linspace(0, 1, 401)
for l in (10, 12, 13):
    M2 = 10 ** l * MS; R2, rho, Mr, Rs = halo(M2)
    for x in (0.03, 0.1, 0.3, 0.6, 0.95):
        r = x * Rs; U = np.array([Uu(u, M2, r, 0.0) for u in us]); i = int(np.argmin(U))
        dU, c0, rs2, spring, G0, y = bilan(M2, r, 0.0, 'F2')
        print(f'  M200 = 1e{l}, r = {x:.2f} R_sp : u_min = {us[i]:.3f} ; U(u_min) - U(0) = {U[i]-U[0]:+.2e} ; rho s2 = {rs2:.2e} ; ressort = {spring:.2e} ; G0 = {G0:.2e} Pa')
