"""C1: Jacobi radius and polarisation state of the 11 Coma UDGs."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import brentq
from model import *

data = load(os.path.join(HERE, '..', 'data', 'freundlich22_table1.csv'))

def mass_threshold(d, nfw, R):
    """Factor k on M_b (same Re, n) at which lowest eigenvalue crosses 0 (k<1: polarised with margin)."""
    def f(lk):
        m = Member(10**lk * d['ML'] * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
        return state(m, nfw, R)['lam']
    lo, hi = -3.0, 3.0
    flo, fhi = f(lo), f(hi)
    if np.sign(flo) == np.sign(fhi):
        return np.nan
    return 10**brentq(f, lo, hi, xtol=1e-4)

# numerical convergence on one object
d = data[0]
m = Member(d['ML'] * d['L_1e8'] * 1e8, d['Re_kpc'], d['n'])
nfw = NFW(1.3e15)
R = d['dmean_kpc']
rJ = jacobi(m, nfw, R)
print("Convergence (DF44, 1.3e15, d_mean):")
for N in [1500, 3000, 6000]:
    for rmf in [1e-3, 1e-4, 1e-5]:
        lam = lowest_eig(m, rJ, FC * nfw.rho(R), N=N, rmin=rmf * d['Re_kpc'])[0]
        print(f"  N={N} rmin={rmf}Re: lambda={lam:.6e}")
lamA = lowest_eig(m, rJ, FC * nfw.rho(R), use_A=True)[0]
print(f"  with A = Delta + q^2/8piG: lambda={lamA:.6e}")

out = []
print("\nTable C1 (lambda in units of sigma*^2 * rhobar_c, i.e. lambda/(rhobar_c sig*^2); <0 => polarised)")
print(f"{'name':22s} {'Mb':>9s} {'M200':>7s} {'dist':>5s} {'R':>7s} {'gamma':>5s} {'rho_cl/rhobar':>12s} {'r_J':>7s} {'r_J/Re':>6s} {'Mc(rJ)':>9s} {'Vc(rJ)':>6s} {'lam':>9s} {'state':>5s} {'k_thr':>6s}")
for M200 in [1.0e15, 1.3e15, 2.0e15]:
    nfw = NFW(M200)
    for dist in ['dmean', 'dproj']:
        for d in data:
            R = d['dmean_kpc'] if dist == 'dmean' else d['d_kpc']
            Mb = d['ML'] * d['L_1e8'] * 1e8
            m = Member(Mb, d['Re_kpc'], d['n'])
            st = state(m, nfw, R)
            kthr = mass_threshold(d, nfw, R) if (M200 == 1.3e15 or True) else np.nan
            Vc = np.sqrt(G * m.Ms(st['rJ']) / st['rJ'])
            lamu = st['lam'] / (RHOBAR_C * SIG**2)
            print(f"{d['name'][:22]:22s} {Mb:9.3e} {M200:7.1e} {dist:>5s} {R:7.1f} {st['gamma']:5.2f} {st['rho_ext']/RHOBAR_C:12.1f} {st['rJ']:7.2f} {st['rJ']/d['Re_kpc']:6.2f} {m.Mc(st['rJ']):9.3e} {Vc:6.1f} {lamu:9.2f} {'POL' if st['pol'] else 'NP':>5s} {kthr:6.3f}")
            out.append((M200, 0 if dist == 'dmean' else 1, data.index(d), st['rJ'], st['lam'], int(st['pol']), kthr, st['gext']))
        print()
    print(f"  NFW M200={M200:.1e}: R200={nfw.R200:.1f} kpc, rs={nfw.rs:.1f} kpc")
    print()
np.save(os.path.join(HERE, 'c1_rows.npy'), np.array(out))
print("R200(1.3e15) =", NFW(1.3e15).R200)
