"""V 1254 -- Volet B, Q3: can lambda be a local function of the field only?  Field scales (in a0) of
every system where the data say lambda = 1 (law) or lambda = 0 (self-gravitating dust), plus the linear growth
of the cosmic charge if lambda = 1 in the background.

Cosmology: Planck 2018 (h=0.674, Om=0.315, Ob h^2=0.0224, ns=0.965, As=2.1e-9, sigma8=0.811), Eisenstein & Hu 1998
no-wiggle transfer function.  Fields of linear modes per ln k:  g = (k/a) |Phi|,  Poisson.
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1254/V')
import numpy as np
from scipy.integrate import solve_ivp, quad
from lib1254 import A0, G, A0_SI

OUT = '/home/claude/gkr/dossier_1254/V/v2_fields_out.txt'
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

c = 2.99792458e8
MPC = 3.0856775814913673e22
h = 0.674; Om = 0.315; Obh2 = 0.0224; Ob = Obh2 / h**2; Oc = Om - Ob; ns = 0.965; As = 2.1e-9; s8 = 0.811
H0 = 100 * h * 1e3 / MPC          # 1/s
OL = 1 - Om
fb = Ob / Om; fc = Oc / Om

def T_EH(k):   # k in h/Mpc ; EH98 no-wiggle
    Th = 2.7255 / 2.7
    omh2 = Om * h**2
    s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1 + 10 * Obh2**0.75)
    aG = 1 - 0.328 * np.log(431 * omh2) * fb + 0.38 * np.log(22.3 * omh2) * fb**2
    kk = k * h
    Gam = Om * h * (aG + (1 - aG) / (1 + (0.43 * kk * s)**4))
    q = k * Th**2 / Gam
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)

def Hz(a): return H0 * np.sqrt(Om / a**3 + OL)
def Dgrowth(a):
    f = lambda x: 1 / (x * Hz(x) / H0)**3
    return 2.5 * Om * (Hz(a) / H0) * quad(f, 1e-8, a)[0]

# normalise linear P(k) to sigma8
def Pk_un(k): return k**ns * T_EH(k)**2
def sig_R(R, norm=1.0):
    f = lambda lk: (lambda k: k**3 * norm * Pk_un(k) / (2 * np.pi**2) * (3 * (np.sin(k * R) - k * R * np.cos(k * R)) / (k * R)**3)**2)(np.exp(lk))
    return np.sqrt(quad(f, np.log(1e-5), np.log(1e3), limit=400)[0])
norm = (s8 / sig_R(8.0))**2
def Delta2(k): return k**3 * norm * Pk_un(k) / (2 * np.pi**2)

P('=== 1. Fields of linear cosmic modes (per ln k), in units of a0 = %.3e m/s^2 ===' % A0_SI)
P('   g = (3/2) Om H0^2 delta / (k a^2) at z = 0 ;  at z_rec: g = (1+z) k c^2 Phi, Phi = (3/5) zeta T(k)')
D0 = Dgrowth(1.0); Dmd = 1.0  # D normalised to a in matter era
supp = D0 / 1.0
P(f'   growth suppression D(a=1)/a(matter era) = {supp:.3f}')
ks = np.array([0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3])   # h/Mpc
P('   k(h/Mpc)  Delta(k,z=0)  g0/a0 (from sigma8)  g0/a0 (from A_s)  g(z=1100)/a0  g(z=20)/a0  g(z=3)/a0')
for k in ks:
    d = np.sqrt(Delta2(k))
    kSI = k * h / MPC
    g0 = 1.5 * Om * H0**2 * d / kSI / A0_SI
    zeta = np.sqrt(As * (k * h / 0.05)**(ns - 1))
    Phi_md = 0.6 * zeta * T_EH(k) * c**2
    g0A = kSI * Phi_md * supp / A0_SI
    grec = kSI * 1101 * Phi_md / A0_SI
    # in matter era g ~ (1+z) k Phi_md ; with Lambda: Phi(a) = Phi_md D(a)/a
    gz = lambda z: kSI * (1 + z) * Phi_md * (Dgrowth(1 / (1 + z)) * (1 + z)) / A0_SI
    P(f'   {k:6.3f}   {d:9.4f}   {g0:9.4f}   {g0A:9.4f}   {grec:9.2f}   {gz(20):8.3f}   {gz(3):8.4f}')
P('   (CDM carries a fraction ~ fc = %.2f of the source; acoustic scales k = 0.02-0.2 h/Mpc)' % fc)

P('\n=== 2. Fields where the data say "law" (lambda = 1) or "self-gravitating dust" (lambda = 0) ===')
rows = []
# lensing outskirts (Mistele All bins, V_flat)
for lm, V in [(10.11, 135.8), (10.66, 175.3), (10.96, 211.0), (11.29, 259.4)]:
    for R in (300., 1000.):
        rows.append((f'lensing bin logMb={lm}, R={R:.0f} kpc (law)', V**2 / R / A0, G * 10**lm / R**2 / A0))
# Milky Way places
for name, R in [('Leo I (254 kpc)', 254.), ('Phoenix (409 kpc)', 409.), ('LMC (50 kpc)', 50.)]:
    V = 180. if R > 100 else 200.
    rows.append((f'MW field at {name}', V**2 / R / A0, G * 6e10 / R**2 / A0))
# groups and clusters at R500 (lambda = 0 above ~1.2e13 per v27/Angus08) and ellipticals (law)
rhoc = 3 * (100 * h / 1e3)**2 / (8 * np.pi * G)    # Msun/kpc^3 with H in km/s/kpc
for M500 in (2e12, 5e12, 1.2e13, 2.5e13, 1e14, 1e15):
    R500 = (3 * M500 / (4 * np.pi * 500 * rhoc))**(1 / 3)
    rows.append((f'M500={M500:.1e} at R500={R500:.0f} kpc', G * M500 / R500**2 / A0, np.nan))
P('   system : g_tot/a0  (g_b/a0 if point-mass baryons)')
for r in rows:
    P(f'   {r[0]:48s} : {r[1]:8.4f}   {r[2]:8.5f}')
P(f'   rho_crit = {rhoc:.1f} Msun/kpc^3')

# law charge density vs cosmic thresholds: radius where rho_law = 6.6 rho_crit (birth) and 3.3 (coexistence)
P('\n=== 3. A lambda slaved to the local charge density (birth threshold 6.6 rho_crit, no stiffness) ===')
for V in (136., 175., 180., 211., 259.):
    rb = V / np.sqrt(4 * np.pi * G * 6.6 * rhoc); rco = V / np.sqrt(4 * np.pi * G * 3.3 * rhoc)
    Mreq = V**2 * rb / G
    P(f'   V_f={V:.0f} km/s : rho_law = 6.6 rho_c at {rb:.0f} kpc (coexistence 3.3 rho_c at {rco:.0f} kpc); '
      f'law mass needed inside: {Mreq:.2e} Msun')

P('\n=== 4. Linear growth if the cosmic charge is supported (lambda = 1) from z_s on ===')
P('   baryons: d2 + (2 + dlnH/dlna) d1 = 1.5 Om(a) [fb db + fc dc];  charge: same with fc dc -> (1-S) fc dc, S = 1 after z_s')
P('   (linear: the non-linear support V\'(q) ~ q^2/a0 neglected; valid while q << sqrt(a0 g_b))')
def growth(zs, a_ini=1e-3):
    def rhs(lna, Y):
        a = np.exp(lna)
        Oma = Om / a**3 / (Om / a**3 + OL)
        dlnH = -1.5 * Oma
        S = 1.0 if (1 / a - 1) < zs else 0.0
        db, db1, dc, dc1 = Y
        src_b = 1.5 * Oma * (fb * db + fc * dc)
        src_c = 1.5 * Oma * (fb * db + (1 - S) * fc * dc)
        return [db1, src_b - (2 + dlnH) * db1, dc1, src_c - (2 + dlnH) * dc1]
    Y0 = [0.1 * a_ini, 0.1 * a_ini, a_ini, a_ini]   # baryons start well below CDM (just after decoupling)
    s = solve_ivp(rhs, [np.log(a_ini), 0.0], Y0, rtol=1e-8, atol=1e-14, max_step=0.01)
    db, _, dc, _ = s.y[:, -1]
    return fb * db + fc * dc, s
ref, sref = growth(-1)
P(f'   reference LCDM (S=0): delta_m(z=0) = {ref:.4e}')
for zs in (1000, 100, 30, 10, 3, 1, 0.5):
    dm, _ = growth(zs)
    P(f'   z_s = {zs:6}: delta_m(0)/LCDM = {dm/ref:.3f}  -> sigma8 ~ {s8*dm/ref:.2f}')

P('\n=== 5. Same background with the full support: equilibrium charge field vs the LCDM CDM field (today) ===')
P('   equilibrium (law, lambda=1): q = a0 x_law(g_b/a0), g_b = fb g_tot ;  LCDM: q_CDM = fc g_tot')
from lib1254 import x_law
for k in (0.01, 0.02, 0.05, 0.1, 0.2):
    d = np.sqrt(Delta2(k)); kSI = k * h / MPC
    g0 = 1.5 * Om * H0**2 * d / kSI / A0_SI
    gb = fb * g0
    qeq = x_law(np.array([gb]))[0]
    P(f'   k={k:5.2f} h/Mpc: g_tot/a0={g0:.4f}, g_b/a0={gb:.5f}, q_eq/a0={qeq:.4f}, q_CDM/a0={fc*g0:.4f}, ratio={qeq/(fc*g0):.1f}')

open(OUT, 'w').write('\n'.join(out) + '\n')
