"""Q1: per-domain support. (a) 3D FFT check: free fall of satellite charge with stars, momentum balance;
(b) floor of two superposed unmixed domains; (c) linear runaway rate, and two-stream (relative motion) stabilisation."""
import sys; sys.path.insert(0, '.')
import numpy as np
from scipy.optimize import brentq
from v1101_core import *

np.set_printoptions(precision=4)
# ---------- (a) 3D periodic test, dimensionless a0 = 1, 4 pi G = 1 ----------
N, L = 96, 40.0
x = (np.arange(N) - N // 2) * (L / N)
X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
k1 = 2 * np.pi * np.fft.fftfreq(N, d=L / N)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij'); K2 = KX**2 + KY**2 + KZ**2; K2[0, 0, 0] = 1.0
dV = (L / N)**3
def Vp1(q): return 2 * q * ((1 - q)**-0.5 - 1)
def field(rho):  # g = -grad phi, lap phi = rho (4piG=1), mean removed
    rk = np.fft.fftn(rho); rk[0, 0, 0] = 0
    phik = -rk / K2
    return [np.real(np.fft.ifftn(-1j * K * phik)) for K in (KX, KY, KZ)]
def Lproj(S):
    Sk = [np.fft.fftn(s) for s in S]
    dot = (KX * Sk[0] + KY * Sk[1] + KZ * Sk[2]) / K2
    return [np.real(np.fft.ifftn(K * dot)) for K in (KX, KY, KZ)]
def support(p):
    mag = np.sqrt(p[0]**2 + p[1]**2 + p[2]**2) + 1e-300
    assert mag.max() < 1, mag.max()
    v = Vp1(mag) / mag
    return Lproj([v * c for c in p])
def blob(x0, y0, z0, M, s):
    r2 = (X - x0)**2 + (Y - y0)**2 + (Z - z0)**2
    return M * np.exp(-r2 / (2 * s**2)) / ((2 * np.pi)**1.5 * s**3)
rb_h = blob(0, 0, 0, 3.0, 1.0); rc_h = blob(0, 0, 0, 12.0, 4.0)      # host baryons, host charge
rb_s = blob(8, 3, 0, 0.05, 0.4); rc_s = blob(8, 3, 0, 0.4, 0.8)      # satellite baryons (stars), charge
gb = [a + b for a, b in zip(field(rb_h), field(rb_s))]
ph, ps = field(rc_h), field(rc_s)
p_all = [a + b for a, b in zip(ph, ps)]
print('max |p| / a0 :', np.sqrt(sum(c**2 for c in p_all)).max())
# per-domain forces
f_h = [g + q - s for g, q, s in zip(gb, ps, support(ph))]
f_s = [g + q - s for g, q, s in zip(gb, ph, support(ps))]
g_tot = [g + q for g, q in zip(gb, p_all)]
# common support (article v25)
sc = support(p_all); f_com = [g - s for g, s in zip(gb, sc)]
def mean_acc(rho, f): return np.array([np.sum(rho * c) for c in f]) / np.sum(rho)
# the host-induced acceleration on satellite: subtract the satellite's own fields by computing without host
gb_s_only = field(rb_s)
f_s_alone = [g - s for g, s in zip(gb_s_only, support(ps))]
g_star_alone = [g + q for g, q in zip(gb_s_only, ps)]
print('per-domain : mean acc sat charge =', mean_acc(rc_s, f_s), ' sat stars =', mean_acc(rb_s, g_tot))
print('            minus own-field parts : charge', mean_acc(rc_s, f_s) - mean_acc(rc_s, f_s_alone),
      ' stars', mean_acc(rb_s, g_tot) - mean_acc(rb_s, g_star_alone))
print('common     : mean acc sat charge =', mean_acc(rc_s, f_com), ' sat stars =', mean_acc(rb_s, g_tot))
# momentum balance: total force on everything
gb_only = [a for a in field(rb_h + rb_s)]
for name, fh, fs in [('per-domain', f_h, f_s), ('common', f_com, f_com)]:
    Ftot = np.array([np.sum(rc_h * a + rc_s * b + (rb_h + rb_s) * c) * dV for a, b, c in zip(fh, fs, g_tot)])
    Fscale = np.sum((rb_h + rb_s) * np.sqrt(sum(c**2 for c in g_tot))) * dV
    print(f'{name:10s}: total force on all matter = {Ftot}, relative {np.abs(Ftot).max()/Fscale:.1e}')
# self-force of per-domain support on its own domain
for nm, rc, pp in [('host', rc_h, ph), ('sat', rc_s, ps)]:
    Fself = np.array([np.sum(rc * s) * dV for s in support(pp)])
    print(f'self-force of {nm} support on its own charge = {Fself}')

# ---------- (b) floor of two superposed unmixed domains ----------
print('\n(b) floor: V\'(p1) = g_b + p2, V\'(p2) = g_b + p1 (symmetric):')
for gbx in [0.0, 0.01, 0.1, 0.5]:
    pf = brentq(lambda q: Vp1(q) - q - gbx, 1e-9, 1 - 1e-12)
    # compare with single domain V'(p)=g_b
    p1 = brentq(lambda q: Vp1(q) - gbx, 0, 1 - 1e-12) if gbx > 0 else 0.0
    print(f'  g_b/a0={gbx:5.2f}: per-domain p={pf:.4f} a0, total field g={gbx+2*pf:.3f} a0 ; single domain p={p1:.4f}, g={gbx+p1:.4f}')
# asymmetric: domain 2 weaker by factor r in density; equilibrium: V'(p1)=gb+p2 ; V'(p2)=gb+p1 has same structure
print('  any rho ratio: equilibrium needs V\'(p1)=g_b+p2 and V\'(p2)=g_b+p1 -> p1=p2 (V\' monotone)')
# ---------- (c) linear runaway of two co-moving superposed domains ----------
print('\n(c) co-moving superposed domains: d2 rho/dt2 = 4piG rho_i (rho_j-pert - nu_i rho_i-pert)')
for x in [0.02, 0.05, 0.1, 0.2]:
    nu = Vpp(x * A0)
    print(f'  p/a0={x}: nu=V\'\'={nu:.3f}; symmetric-mode growth Gamma^2 = 4piG rho (1-nu) ; stable iff nu>=1')
for f in [1e3, 1e4, 1e5]:
    rho = f * RHO_CBAR
    for nu in [0.1, 0.3]:
        Gam = np.sqrt(4 * np.pi * G * rho * (1 - nu))
        Pos = 2 * np.pi / np.sqrt(4 * np.pi * G * rho * nu)
        print(f'  rho={f:.0e} rhobar_c nu={nu}: e-fold 1/Gamma = {KPC_KMS_GYR/Gam*1e3:6.0f} Myr ; local oscillator period (single domain) = {Pos*KPC_KMS_GYR:5.2f} Gyr')
# two streams with relative velocity V along k: [(w-kV/2)^2 - nu W2][(w+kV/2)^2 - nu W2] = W2^2, W2 = 4piG rho
print('\n   two-stream: max growth rate / Gamma0 vs kV/sqrt(4piG rho), nu = 0.2')
nu = 0.2
for kv in [0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 10.0]:
    a = kv / 2
    # polynomial in w: ((w-a)^2 - nu)((w+a)^2 - nu) - 1
    P1 = np.poly1d([1, -2 * a, a * a - nu]); P2 = np.poly1d([1, 2 * a, a * a - nu])
    r = (P1 * P2 - 1).r
    print(f'   kV/W={kv:5.1f}: max Im w / W = {np.max(np.abs(r.imag)):.3f}  (Gamma0/W = {np.sqrt(1-nu):.3f})')
