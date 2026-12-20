"""1249 / V - Q3: observational price of a gain g(q) of the active vacuum.

1. Law (RAR): at lam = 1 the gain changes the law to V'(q) - 4piG g'(q) = g_b ; Delta log10 g_obs vs the v27 law,
   and eps_eff(q) = -4piG g'(q)/q, compared with the SPARC range quoted by the v27 (-0.06 < eps_G < 0.10 at 95 %).
2. Milky Way: rotation curve ratio V/V_v27 at 8.2, 30, 100, 150 kpc, edge r_c of the charge, local charge density.
3. Weak lensing 100-300 kpc (KiDS-1000 range): V_circ ratio for isolated galaxies M_b = 1e10 - 1e11 (fixed inventory).
4. Tully-Fisher: V at the SPARC reading radius 3.7 r_M (q there ~ 0.2-0.3 a0).
5. Selection: birth/coexistence thresholds with the gain, sig^2 rho = Pi0 + (U1+q^2/2)/4piG - g(q), Pi0/2 + U1/4piG - g(q);
   radius out to which the own field of groups/clusters exceeds q_c ; own field of large-scale regions ; peculiar
   acceleration of the Local Group from its CMB velocity (627 km/s, Lineweaver 1996) in linear theory.
Run: python3 -I -B v3_price.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1249/V')
from lib1249 import *

OUT = '/home/claude/gkr/dossier_1249/V/v3_price_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

GAINS = (('q2 gamma=0.06', Gain('q2', gam=0.06)),
         ('q2 gamma=3', Gain('q2', gam=3.0)),
         ('q2 gamma=7', Gain('q2', gam=7.0)),
         ('q2sw g=40 qs=0.005', Gain('q2sw', gam=40.0, qs=0.005 * A0, m=4)),
         ('q2sw g=20 qs=0.01', Gain('q2sw', gam=20.0, qs=0.01 * A0, m=4)),
         ('pow n=1/2 c=1.5', Gain('pow', c=1.5, n=0.5, qr=0.01 * A0)),
         ('step 1.5 @0.006', Gain('step', g0=0.0, g1=1.5, qc=0.006 * A0, d=0.3)),
         ('step 2.0 @0.006', Gain('step', g0=0.0, g1=2.0, qc=0.006 * A0, d=0.3)),
         ('step 3.0 @0.003', Gain('step', g0=0.0, g1=3.0, qc=0.003 * A0, d=0.3)))

P('# 1249 V - Q3 ; Pi0 = %.4e a0^2/4piG' % PI0_A0)
# ---------------- 1. RAR ----------------
gbs = np.array([1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 1.0]) * A0
q0 = q_law_g(gbs)
P('\n## 1. Delta log10 g_obs (gain - v27 law) at g_b/a0 = ' + ' '.join('%g' % x for x in gbs / A0))
P('   v27 law q/a0 at these g_b: ' + ' '.join('%.4f' % x for x in q0 / A0))
for name, gain in GAINS:
    q1 = q_law_g(gbs, gain)
    d = np.log10((gbs + q1) / (gbs + q0))
    P('   %-20s dlog g = ' % name + ' '.join('%+.3f' % x for x in d) + '   | eps_eff(q_law) = ' + ' '.join('%+.2g' % x for x in gain.eps_eff(q0)))
P('   (SPARC: 2696 points, bias -0.012 dex, scatter 0.13 dex, lowest g_b ~ 1e-12 m/s^2 ~ 0.01 a0 (from memory) ; eps_G in [-0.06, 0.10] at 95 %, v27)')

# ---------------- 2. Milky Way ----------------
P('\n## 2. Milky Way (N = %.3e fixed): r_c, V/V_v27 at 8.2, 30, 100, 150 kpc, local charge density ratio at 8.2 kpc' % N_MW)
p0 = law_profile(N_MW, MW)
def V_of(p, r): return np.sqrt(r * (MW.gb(r) + np.interp(r, p['r'], p['q'])))
for name, gain in GAINS:
    p = law_profile(N_MW, MW, gain)
    rs = np.array([8.2, 30.0, 100.0, 150.0])
    ratio = V_of(p, rs) / V_of(p0, rs)
    rho_ratio = np.interp(8.2, p['r'], p['rho']) / np.interp(8.2, p0['r'], p0['rho'])
    P('   %-20s r_c = %6.1f kpc ; V/V27 = %s ; rho_c(8.2)/rho_c,27 = %.3f'
      % (name, p['rc'], ' '.join('%.3f' % x for x in ratio), rho_ratio))

# ---------------- 3. lensing ----------------
P('\n## 3. Isolated lenses, V_circ/V_v27 at 100, 200, 300 kpc (inventory fixed, r_ex Kravtsov-like)')
for Mb, rex in ((1e10, 115.0), (3e10, 137.0), (1e11, 254.0)):
    bar, N = galaxy(Mb, rex)
    p0g = law_profile(N, bar)
    for name, gain in GAINS:
        p = law_profile(N, bar, gain)
        rs = np.array([100.0, 200.0, 300.0])
        V1 = np.sqrt(rs * (bar.gb(rs) + np.interp(rs, p['r'], p['q'])))
        V0 = np.sqrt(rs * (bar.gb(rs) + np.interp(rs, p0g['r'], p0g['q'])))
        P('   M_b=%.0e r_ex=%3.0f  %-20s r_c=%6.1f  V/V27 = %s' % (Mb, rex, name, p['rc'], ' '.join('%.3f' % x for x in V1 / V0)))

# ---------------- 4. Tully-Fisher ----------------
P('\n## 4. Tully-Fisher: V at r = 3.7 r_M (SPARC reading radius), ratio to v27')
for Mb in (1e8, 1e9, 1e10, 1e11):
    a = 1.0 * (Mb / 1e9)**0.4
    bar = Hernquist(Mb, a)
    rM = np.sqrt(G * Mb / A0); r = 3.7 * rM
    gb = bar.gb(r)
    line = []
    for name, gain in GAINS:
        r1 = np.sqrt((gb + q_law_g(gb, gain)[0]) / (gb + q_law_g(gb)[0]))
        line.append('%s:%.3f' % (name.split()[0] + name.split()[1][:5], r1))
    P('   M_b=%.0e r=%.1f kpc q/a0=%.3f : ' % (Mb, r, q_law_g(gb)[0] / A0) + ' '.join(line))

# ---------------- 5. selection ----------------
P('\n## 5. Selection with the gain: birth and coexistence thresholds at zero own field are unchanged if g(0) = 0 ;')
P('   at own field q: sig^2 rho_birth = Pi0 + (U1+q^2/2)/4piG - g(q) ; sig^2 rho_coex = Pi0/2 + U1/4piG - g(q)  [rhobar units]')
qs_ = np.array([0.0002, 0.001, 0.003, 0.006, 0.01, 0.03, 0.1]) * A0
for name, gain in GAINS[3:]:
    nb = (PI0 + (U1(qs_) + qs_**2 / 2) / FOURPIG - gain(qs_)) / (SIGS**2 * RHOBAR)
    nc = (PI0 / 2 + U1(qs_) / FOURPIG - gain(qs_)) / (SIGS**2 * RHOBAR)
    P('   %-20s q/a0 = %s\n        birth/rhobar = %s\n        coex/rhobar  = %s'
      % (name, ' '.join('%.4f' % x for x in qs_ / A0), ' '.join('%7.1f' % x for x in nb), ' '.join('%7.1f' % x for x in nc)))
P('   (negative coexistence threshold: the active phase is preferred at ZERO density wherever the own field is that large)')
P('\n   radius where the own field G M/r^2 of a structure falls to q_c:')
for M in (1.2e12, 1e13, 1e14, 1e15):
    P('     M = %.1e Msun : q_c = 0.003 a0 -> %6.0f kpc ; 0.006 a0 -> %6.0f kpc ; 0.01 a0 -> %6.0f kpc'
      % (M, np.sqrt(G * M / (0.003 * A0)), np.sqrt(G * M / (0.006 * A0)), np.sqrt(G * M / (0.01 * A0))))
rho_c = 0.262 * RHOCRIT0                 # mean charge density (v27: rhobar = 0.262 rho_crit)
P('   own field of a uniform overdense region (charge only, rhobar_c = 0.262 rho_crit = %.1f Msun/kpc^3):' % rho_c)
for d in (1.0, 5.0):
    P('     delta = %g : q/a0 at R = 1, 2, 5, 10 Mpc = %s' % (d, ' '.join('%.4f' % (4 * np.pi / 3 * G * rho_c * d * R / A0) for R in (1000, 2000, 5000, 10000))))
OMm = 0.315; f = OMm**0.55
for v in (300.0, 627.0):
    g = 1.5 * OMm * H0_KPC * v / f
    P('   linear-theory peculiar acceleration for v = %.0f km/s: g = 1.5 Om H0 v / f = %.1f (km/s)^2/kpc = %.4f a0' % (v, g, g / A0))

open(OUT, 'w').write('\n'.join(out) + '\n')
