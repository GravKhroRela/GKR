"""1207 (E): does a cold condensate halo in galaxies break the hybrid RAR?"""
import glob, os
import numpy as np
from scipy.optimize import brentq

DATA = "/home/claude/depot_gkr/data/sparc"
A0 = 1.2e-10; KPC = 3.0857e19; conv = 1e6/KPC; Gk = 4.30091e-6   # kpc (km/s)^2 / Msun
AROT = float(os.environ.get("AROT", "1.0"))   # in units of 1.2e-10 (set from 1206 fit)

def Gp(y): return -3*y*np.sqrt(1/9 + y*y) + 3*y*abs(y)
def Wtp(z):
    hi = max(1.0, 2*abs(z))
    y = brentq(lambda y: 2*y + Gp(y) - z, -hi, hi, xtol=1e-15, rtol=1e-15)
    return z - y
xg = np.logspace(-6, 5, 2000); hg = np.array([12*Wtp(x/6) for x in xg])
lh, lx = np.log(hg), np.log(xg)
def hybrid(gN, arot=AROT): return arot*np.exp(np.interp(np.log(gN/arot), lh, lx))

print("Q1: deep-regime shift 0.5 log10(1+f):", {f: round(0.5*np.log10(1+f), 4) for f in [0.1, 0.15, 0.3, 1, 3]})
print("    f_max for 0.03 dex:", round(10**0.06 - 1, 3))

# Moster+2013 z=0, Dutton & Maccio 2014 (200c), h=0.7
def mstar_of_mh(Mh, M1=10**11.59, N=0.0351, b=1.376, g=0.608):
    return Mh*2*N/((Mh/M1)**(-b) + (Mh/M1)**g)
def mh_of_mstar(Ms):
    return 10**brentq(lambda l: np.log10(mstar_of_mh(10**l)) - np.log10(Ms), 8, 16)
h = 0.7; rhoc = 2.775e11*h*h/1e9   # Msun/kpc^3
def nfw_menc(r, Mh):
    c = 10**(0.905 - 0.101*np.log10(Mh*h/1e12))
    R200 = (3*Mh/(4*np.pi*200*rhoc))**(1/3); rs = R200/c
    m = lambda x: np.log(1+x) - x/(1+x)
    return Mh*m(r/rs)/m(c)

tab = {}
for line in open(f"{DATA}/SPARC_Lelli2016c.mrt"):
    w = line.split()
    if len(w) < 18: continue
    try: inc = float(w[5]); Q = int(w[17]); L = float(w[7]); MHI = float(w[13]); int(w[1])
    except ValueError: continue
    tab[w[0]] = (inc, Q, L, MHI)

rows = []
for f in sorted(glob.glob(f"{DATA}/rotmod/*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    if name not in tab: continue
    inc, Q, L, MHI = tab[name]
    if Q > 2 or inc < 30: continue
    d = np.loadtxt(f); R, V, eV, Vg, Vd, Vb = d[:, :6].T
    m = (R > 0) & (V > 0) & (eV/V < 0.1)
    if m.sum() == 0: continue
    R, V, Vg, Vd, Vb = R[m], V[m], Vg[m], Vd[m], Vb[m]
    gb = (Vg*np.abs(Vg) + 0.5*Vd**2 + 0.7*Vb**2)/R*conv/A0
    Ms = 0.5*L*1e9
    if Ms < 1e6: continue
    Mh = mh_of_mstar(Ms)
    gh = Gk*nfw_menc(R, Mh)/R**2*conv/A0
    for i in range(len(R)):
        if gb[i] > 0: rows.append((name, gb[i], gh[i], np.log10(V[i]**2/R[i]*conv/A0)))
gb = np.array([r[1] for r in rows]); gh = np.array([r[2] for r in rows]); lgo = np.array([r[3] for r in rows])
print(f"points: {len(gb)}  galaxies: {len(set(r[0] for r in rows))}")
base = np.log10(hybrid(gb))
print(f"no halo: median resid {np.median(lgo-base):+.3f}, rms {np.std(lgo-base):.3f} dex")
for frac in [0.1, 0.3, 1.0]:
    fr = frac*gh/gb
    pred = np.log10(hybrid(gb + frac*gh))
    sh = pred - base
    lo = gb < 0.1
    print(f"halo x{frac}: f median {np.median(fr):.2f} (low-g {np.median(fr[lo]):.2f}); shift median {np.median(sh):+.3f} "
          f"(low-g {np.median(sh[lo]):+.3f}), shift scatter {np.std(sh):.3f}; data resid median {np.median(lgo-pred):+.3f}, rms {np.std(lgo-pred):.3f}")
