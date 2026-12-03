# Dossier 842 -- E. python3 -I -B e_842.py > e_842_sortie.txt
import io, contextlib, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
s = open('calculs/841_croisement_couches/E/e_841.py').read()
with contextlib.redirect_stdout(io.StringIO()):
    exec(s.split('# --- Partie C')[0])
    exec(s.split('# --- Partie C')[1].split('EB = {}')[0])
FB = OMB / OMM
def Mc(z, k=1.0): return (k * 6.5e9 / h * np.exp(-0.63 * z) if z <= 6 else 1e6) * MS
def Mb_of(M200, z, mod, k=1.0):
    Ms = mstar_of(M200)
    if mod == 'a': return 1.3 * Ms
    if mod == 'c': return FB * M200
    return Ms + FB * M200 / (1 + (2 ** (1 / 3) - 1) * Mc(z, k) / M200) ** 3
ZZ = (0, 0.5, 1, 2, 3, 5, 6, 8, 10)
def Mdeg_z(z): return 10 ** brentq(lambda l: np.log(deg_halo(10 ** l * MS, z)), 6, 17) * MS
MD = {z: Mdeg_z(z) for z in ZZ}
def eps_M(M200, z, mod, k=1.0):
    Mb = Mb_of(M200, z, mod, k)
    try: R = Rsp(M200, min(z, 2.0), 1.5)
    except ValueError: R = 1.5 * R200of(M200)
    return glaw(G * Mb / R ** 2) * R ** 2 / G / (Mb + MNFW(R, M200)) - 1, MNFW(R, M200)
def run(mod, k=1.0):
    EB = {}
    for z in ZZ:
        lM = np.arange(8.0, np.log10(MD[z] / MS) + 1e-9, 0.1); e, w = [], []
        for l in lM:
            ee, Mr = eps_M(10 ** l * MS, z, mod, k); e.append(ee); w.append(nST(10 ** l * MS, z) * Mr)
        EB[z] = np.trapezoid(np.array(w) * np.array(e), lM * np.log(10)) / (OMM * RHOC)
    zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
    def cr(mu):
        def f(la, y):
            a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
            return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
        return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
    s0 = cr(lambda z: 1.0); s1 = cr(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 10 else 1.0)
    r8 = s1.sol(0)[0] / s0.sol(0)[0]; f3 = s1.sol(np.log(1/1.3))[1] / s0.sol(np.log(1/1.3))[1]; f5 = s1.sol(np.log(1/1.5))[1] / s0.sol(np.log(1/1.5))[1]
    ok = max(abs(r8 - 1), abs(f3 - 1), abs(f5 - 1)) <= 0.10
    print(f'  modele {mod}{"" if mod!="b" else f" (k={k})"} : eps_barre ' + ' '.join(f'z{z}:{EB[z]:+.3f}' for z in ZZ) + f'\n      sigma8 {r8:.3f} ; fsigma8 z0,3 {f3:.3f} ; z0,5 {f5:.3f} -> {"C1,C2 TENUS" if ok else "VIOLE"}')
    return ok, r8
print('eps(M) a z=0 :')
for l in (9, 10, 11, 12):
    print(f'  logM={l} : ' + ' '.join(f'{mod}: {eps_M(10**l*MS, 0, mod)[0]:+.2f}' for mod in 'abc') + f' ; fraction gaz (b) = {1 - mstar_of(10**l*MS)/Mb_of(10**l*MS, 0, "b"):.2f}')
print('Croissance :')
R = {}
for mod, k in (('a', 1), ('b', 1.0), ('b', 0.5), ('b', 2.0), ('c', 1)):
    R[(mod, k)] = run(mod, k)
pb = R[('b', 1.0)][0]; var = R[('b', 0.5)][0] and R[('b', 2.0)][0]
print('VERDICT E :', 'G-OUI' if (pb and var) else ('G-FRAGILE' if pb else 'G-NON'))
