"""1249 / V - Q2: minimal forms of g(q) and the wall position as a RESULT (stationary sphere, local equation solved).

For each gain family, the lam = 1 law charge is recomputed WITH the gain (V_eff' = g_b, inventory N fixed), then the
state-field equation  K(u''+2u'/r) = lam_u [Pi'(lam) - sig^2 rho + (V(q)+(1-lam)q^2)/4piG - g(q)]  is shot from inside
the charge; the separatrix (between 'overshoot' and 'falls back') is the stationary monotone domain.
Reported: r_c (edge of the charge), V(r)/V_v27law at 30/100 kpc, existence, R_h, R(0.95), lam(r_c), lam at Leo II/I
(211.5, 262 kpc) and Phoenix (409, 415 kpc), B = 2K int u'^2/r, push = int g|lam'|.
Stability: along each family R_h must grow with the gain amplitude (dR_h/damp > 0) AND far outside E(1) > E(0).
Families: q2 (gamma q^2/8piG), q2sw (dies above qs), pow (c Pi0 (q/qr)^n), step (rise around qc).
Then: the step that holds the MW near 410-460 kpc, applied to the other objects (R_h ~ (G N / q_c)^{1/2} scaling).
Run: python3 -I -B v2_shoot.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1249/V')
from lib1249 import *

OUT = '/home/claude/gkr/dossier_1249/V/v2_shoot_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

prof0 = law_profile(N_MW, MW)
def vratio(prof, rs=(30.0, 100.0)):
    res = []
    for r in rs:
        g1 = MW.gb(r) + np.interp(r, prof['r'], prof['q'])
        g0 = MW.gb(r) + np.interp(r, prof0['r'], prof0['q'])
        res.append(np.sqrt(g1 / g0))
    return res

DL = (211.5, 262.0, 409.0, 415.0)

def run_family(label, gains, k, bar=MW, N=N_MW, mwlike=True):
    K = k * KU
    P('\n### %s ; k = %.2f (ell = %.0f kpc)' % (label, k, ell_of_K(K)))
    P('   param            r_c   V30/V  V100/V | found  R_h  R(0.95) R(0.1) lam(r_c)  lam@211 262 409 415 | B/Pi0  push/Pi0  q(R_h)/a0 far:E1-E0')
    res = []
    for par, gain in gains:
        try:
            prof = law_profile(N, bar, gain)
        except RuntimeError:
            P('   %-15s inventory not reachable' % par); continue
        vr = vratio(prof) if mwlike else (np.nan, np.nan)
        qfar = G * N / 3000.0**2
        far = (PI0 / 2 + U1(qfar) / FOURPIG - gain(qfar)) / PI0
        s = shoot_g(gain, K, prof, nscan=36, nbis=55, max_step=min(2.0, 2.0 * np.sqrt(k) + 0.3), rmax=9000.0)
        if not s['ok']:
            P('   %-15s %5.1f  %.3f  %.3f  | none' % (par, prof['rc'], vr[0], vr[1])); continue
        st = domain_stats_g(s, K, prof, gain)
        la = [float(st['lam_at'](d)) for d in DL]
        P('   %-15s %5.1f  %.3f  %.3f  | yes  %5.0f  %5.0f  %5.0f   %.4f   %.3f %.3f %.3f %.3f | %6.3f  %6.3f   %.5f  %+.3f'
          % (par, prof['rc'], vr[0], vr[1], st['Rh'], st['r0.95'], st['r0.1'], st['lam_rc'], *la, st['B'] / PI0,
             st['push'] / PI0, st['q_h'] / A0, far))
        res.append((par, st['Rh'], st['lam_rc'], la, prof['rc']))
    return res

P('# 1249 V - Q2: shooting with g(q). MW: M_b = 6e10 Hernquist (a = 3 kpc), N = %.3e, v27 law r_c = %.1f kpc' % (N_MW, prof0['rc']))
P('  criteria: law intact lam(r_c) >= 0.99 and r_c ~ 180 kpc (V30/V, V100/V = 1) ; Leo I/II lam >= 0.95 ; Phoenix inside (lam >= 0.95 at 409-415)')

for k in (0.3, 1.0):
    run_family('q2: g = gamma q^2/8piG', [('gam=%g' % g, Gain('q2', gam=g)) for g in (0.03, 0.3, 3.0, 10.0)], k)
    for qs in (0.005, 0.01):
        run_family('q2sw: g = gamma q^2/8piG/(1+(q/qs)^4), qs = %g a0' % qs,
                   [('gam=%g' % g, Gain('q2sw', gam=g, qs=qs * A0, m=4)) for g in (5.0, 10.0, 20.0, 40.0, 80.0)], k)
    run_family('pow: g = c Pi0 (q/0.01a0)^n, n = 1/2', [('c=%g' % c, Gain('pow', c=c, n=0.5, qr=0.01 * A0)) for c in (0.5, 1.0, 1.5, 2.0)], k)
    run_family('pow: g = c Pi0 (q/0.01a0)^n, n = 1', [('c=%g' % c, Gain('pow', c=c, n=1.0, qr=0.01 * A0)) for c in (0.5, 1.0, 1.5, 2.0)], k)
    for qc in (0.003, 0.006, 0.01):
        run_family('step: g = Pi0 [0 -> g1] around qc = %g a0 (d = 0.3)' % qc,
                   [('g1=%g' % g1, Gain('step', g0=0.0, g1=g1, qc=qc * A0, d=0.3)) for g1 in (0.8, 1.0, 1.25, 1.5, 2.0, 3.0)], k)

# ---------------- the same step applied to the other objects ----------------
P('\n## The step that holds the MW wall near 410-470 kpc, applied to other isolated objects (law profile with the gain)')
OBJ = (('1e11, 254', 1e11, 254.0), ('3e10, 137', 3e10, 137.0), ('M33-like 8.6e9, 121', 8.6e9, 121.0),
       ('LMC-like 3.2e9, 107', 3.2e9, 107.0), ('dwarf 1e9, 80', 1e9, 80.0), ('dwarf 1e8, 40', 1e8, 40.0))
for k, g1, qc in ((0.3, 1.5, 0.006), (0.3, 2.0, 0.006), (1.0, 2.0, 0.006), (1.0, 3.0, 0.006)):
    K = k * KU
    P('  k = %.1f, step g1 = %g Pi0 at qc = %g a0 :' % (k, g1, qc))
    gain = Gain('step', g0=0.0, g1=g1, qc=qc * A0, d=0.3)
    for name, Mb, rex in OBJ:
        bar, N = galaxy(Mb, rex)
        prof = law_profile(N, bar, gain)
        s = shoot_g(gain, K, prof, nscan=36, nbis=55, max_step=min(2.0, 2.0 * np.sqrt(k) + 0.3), rmax=9000.0)
        Rc = np.sqrt(G * N / (qc * A0))
        if s['ok']:
            st = domain_stats_g(s, K, prof, gain)
            P('    %-22s r_c=%5.1f  contour (GN/qc)^1/2 = %5.0f kpc | R_h = %5.0f  lam(r_c) = %.4f  law intact: %s'
              % (name, prof['rc'], Rc, st['Rh'], st['lam_rc'], st['lam_rc'] >= 0.99))
        else:
            P('    %-22s r_c=%5.1f  contour %5.0f kpc | no stationary domain' % (name, prof['rc'], Rc))

open(OUT, 'w').write('\n'.join(out) + '\n')
