# Dossier 841 -- E. python3 -I -B e_841.py > e_841_sortie.txt
import io, contextlib, csv, numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
src = open('calculs/839_splashback/E/e_839.py').read()
pre = src.split("Mg = 10 ** 10.69")[0]          # fonctions 838 + Rsp
with contextlib.redirect_stdout(io.StringIO()):
    exec(pre)
    g833 = {}; exec(open('calculs/833_critere_epoque/E/base_833.py').read(), g833)
HB = 1.054571817e-34; EV = 1.602176634e-19; CL = 2.998e8
m = 3.4 * EV / CL ** 2
SSTAR = 2.612 * m ** 4 / ((2 * np.pi) ** 1.5 * HB ** 3)
print(f'm = 3,4 eV -> s* = {SSTAR:.3e} kg m^-3 (m/s)^-3')
# --- Partie B
P = g833['P']
for zone, lab, cible, sens in (('A1', 'SPARC', 0.99, 'deg'), ('P3', 'X-COP', 0.95, 'non'), ('P4', 'groupes', 0.80, 'non')):
    a = np.array([p['rho'] / p['sig'] ** 3 if p['sig'] > 0 else np.inf for z_, p in P if z_ == zone])
    fd = (a >= SSTAR).mean(); ok = fd >= cible if sens == 'deg' else (1 - fd) >= cible
    print(f'  {lab:8s} : fraction degeneree = {fd:.3f} -> {"OK" if ok else "ECHEC"}')
a = np.array([p['rho'] / p['sig'] ** 3 if p['sig'] > 0 else np.inf for z_, p in P if z_ == 'A2' and p['vir'] > 0])
print(f'  KiDS r<=R200 : fraction degeneree = {(a >= SSTAR).mean():.3f}')
# degenerescence d'un halo (rho NFW a R200/2, sigma = vc(R200)/sqrt2)
def deg_halo(M200, z):
    Ez2 = OMM * (1 + z) ** 3 + OML
    R2 = (3 * M200 / (4 * np.pi * 200 * RHOC * Ez2)) ** (1 / 3); c = cDM(M200); rs = R2 / c
    rhos = M200 / (4 * np.pi * rs ** 3 * mf(c)); x = 0.5 * c; rho = rhos / (x * (1 + x) ** 2)
    sig = np.sqrt(G * M200 / R2 / 2)
    return rho / sig ** 3 / SSTAR
Mdeg = {}
for z in (0, 0.5, 1, 2, 3, 5):
    Mdeg[z] = 10 ** brentq(lambda l: np.log(deg_halo(10 ** l * MS, z)), 6, 16) * MS
    print(f'  z={z} : masse maximale degeneree M200 = 10^{np.log10(Mdeg[z]/MS):.2f} Msun')
def nST(M, z):
    Rh = (3 * M / (4 * np.pi * OMM * RHOC)) ** (1 / 3) / MPC * h
    Dz = Dgr(z) if z > 0 else 1.0
    s = np.sqrt(AMP) * sig0(Rh) * Dz; s2 = np.sqrt(AMP) * sig0(Rh * 1.01) * Dz
    dls = (np.log(s2) - np.log(s)) / np.log(1.01 ** 3); nu = 1.686 / s; a_, p_, A_ = 0.707, 0.3, 0.3222
    return OMM * RHOC / M * A_ * np.sqrt(2 * a_ / np.pi) * (1 + (a_ * nu ** 2) ** -p_) * nu * np.exp(-a_ * nu ** 2 / 2) * abs(dls)
EB = {}
# --- Lyman-alpha : fraction de masse en halos > Mmin (Sheth-Tormen), et part degeneree
lMg = np.linspace(5, 16, 221)
def fST(z, lmin, lmax=16):
    I = np.array([nST(10 ** l * MS, z) * 10 ** l * MS for l in lMg]); sel = (lMg >= lmin) & (lMg <= lmax)
    return np.trapezoid(I[sel], lMg[sel] * np.log(10)) / (OMM * RHOC)
print('\nForet Lyman-alpha : fraction de masse en halos (rang 3)')
for z in (2, 3, 4, 5):
    ld = np.log10(Mdeg[min(Mdeg, key=lambda k: abs(k - z))] / MS)
    print(f'  z={z} : M>1e8 : {fST(z, 8):.3f} (dont degeneres {fST(z, 8, ld):.3f}) ; M>1e9 : {fST(z, 9):.3f}')
# --- Partie C
def mstar_of(M200): return M200 * 2 * 0.0351 / ((M200 / 10 ** 11.590 / MS) ** -1.376 + (M200 / 10 ** 11.590 / MS) ** 0.608)
EB = {}
for z in (0, 0.5, 1, 2, 3, 5):
    lM = np.arange(8.0, np.log10(Mdeg[z] / MS) + 1e-9, 0.1)
    eps, w = [], []
    for l in lM:
        M200 = 10 ** l * MS; Mb = 1.3 * mstar_of(M200)
        try: R = Rsp(M200, min(z, 2.0), 1.5)
        except ValueError: R = 1.5 * R200of(M200)
        Mph = glaw(G * Mb / R ** 2) * R ** 2 / G; ML = Mb + MNFW(R, M200)
        eps.append(Mph / ML - 1); w.append(nST(M200, z) * MNFW(R, M200))
    eps, w = np.array(eps), np.array(w)
    EB[z] = np.trapezoid(w * eps, lM * np.log(10)) / (OMM * RHOC)
    print(f'  z={z} : halos 1e8 a 10^{lM[-1]:.1f} : fraction de masse {np.trapezoid(w, lM*np.log(10))/(OMM*RHOC):.3f} ; eps_barre = {EB[z]:+.4f} ; eps min/max = {eps.min():+.2f}/{eps.max():+.2f}')
zs = np.array(sorted(EB)); es = np.array([EB[z] for z in zs])
def croiss(mu):
    def f(la, y):
        a = np.exp(la); E2 = OMM * a ** -3 + OML; Om = OMM * a ** -3 / E2
        return [y[1], -(2 - 1.5 * Om) * y[1] + 1.5 * Om * mu(1 / a - 1) * y[0]]
    return solve_ivp(f, [np.log(1e-3), 0], [1e-3, 1e-3], dense_output=True, rtol=1e-9, atol=1e-14, max_step=0.01)
s0 = croiss(lambda z: 1.0); s1 = croiss(lambda z: 1 + float(np.interp(z, zs, es)) if z <= 5 else 1.0)
r8 = s1.sol(0)[0] / s0.sol(0)[0]; f3 = s1.sol(np.log(1/1.3))[1] / s0.sol(np.log(1/1.3))[1]; f5 = s1.sol(np.log(1/1.5))[1] / s0.sol(np.log(1/1.5))[1]
print(f'  croissance : sigma8(0)/LCDM = {r8:.4f} ; fsigma8 z=0,3 : {f3:.4f} ; z=0,5 : {f5:.4f} -> {"OK" if max(abs(r8-1),abs(f3-1),abs(f5-1)) <= 0.10 else "ECHEC"}')
# --- Partie D
print('\nPartie D -- naines spheroidales')
for row in csv.DictReader(l for l in open('donnees/donnees_astro/dsph_822.csv') if not l.startswith('#')):
    Ms = float(row['Mstar_1e6']) * 1e6 * MS; sig = float(row['sigma_kms']) * 1e3; b = float(row['b_pc']) * PC
    rho = float(row['rho150']) * 1e7 * MS / KPC ** 3
    nl3 = (rho / sig ** 3) / SSTAR * 2.612
    smond = (4 / 81 * G * Ms * A0) ** 0.25
    print(f"  {row['nom']:10s} : n lambda^3 = {nl3:.2e} ; sigma MOND profond = {smond/1e3:5.1f} km/s ; observe = {sig/1e3:4.1f}")
