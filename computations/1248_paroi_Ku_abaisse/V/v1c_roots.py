"""1248 / V - Q1, part B'': where does the scalar balance F(k) = Pi0/2 + k B1 + C - J_c vanish on the trial family ?

v1b showed G0 = F(0) < 0 only for walls that start deep inside (r0 <~ 40 kpc) and are wide: the latent-heat force
sig*^2|lam'| then compresses the labelled charge (edge r_c well inside r_ex = 180 kpc) and over-supports it (J_c > 0).
For each k, find the zeros of F along w at fixed r0 (linear interpolation), and report the compression of the charge
(r_c), the activity at 100 and 180 kpc, and the circular-speed bump V(r_c) = sqrt(G (M_b + N)/r_c) / V_f(law).
F = 0 is ONE scalar condition (necessary, not sufficient): these are candidate compressed states, not held walls.
Run: python3 -I -B v1c_roots.py
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1248/V'); sys.path.insert(0, '/home/claude/gkr/dossier_1237/V')
from lib1237 import *
from lib1230 import step_fields, MW, N_MW

OUT = '/home/claude/gkr/dossier_1248/V/v1c_roots_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

# own copy of the balance (same as v1b, without printing)
from lib1230 import charge_equilibrium
def balance(r0, w, N=N_MW, bar=MW):
    rmax = r0 + w + 3000
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 40000),
                                  np.geomspace(r0 + w + 5, rmax, 2000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    B = simpson(2 * KU * up**2 / r, x=r)
    C = simpson((2 * q / r) * ((1 - lam) * dV(q) + (1 - lam)**2 * q) / FOURPIG, x=r) + U1(q[-1]) / FOURPIG
    Jc = simpson(rho * (dV(q) - bar.gb(r)), x=r)
    return B / PI0, 0.5 + (C - Jc) / PI0, r[i_c]

VF = (G * 6e10 * A0)**0.25
P('# zeros of F(k) on the trial family (MW: M_b = 6e10, N = %.3e, r_ex = 180 kpc) ; V_f(law) = %.1f km/s' % (N_MW, VF))
ws = np.array([40, 60, 80, 100, 130, 160, 200, 250, 300, 350, 400, 450, 500, 600, 700, 850, 1000])
r0s = [5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 80]
tab = {}
for r0 in r0s:
    tab[r0] = np.array([balance(r0, w) for w in ws])
    P('  r0 = %3d : G0(w) = %s' % (r0, ' '.join('%.2f' % x for x in tab[r0][:, 1])))
for k in (0.0, 0.125, 0.3, 0.42, 1.0):
    P('\n## k = %.3f : zeros of F along w' % k)
    P('   r0    w*     R_h    r_c    lam(100)  lam(180)  V(r_c)/V_f   dF/dw sign (+: F grows with w)')
    found = []
    for r0 in r0s:
        B1, G0, rc = tab[r0][:, 0], tab[r0][:, 1], tab[r0][:, 2]
        F = G0 + k * B1
        for i in range(len(ws) - 1):
            if F[i] * F[i + 1] < 0:
                t = F[i] / (F[i] - F[i + 1])
                w = ws[i] + t * (ws[i + 1] - ws[i])
                rcz = rc[i] + t * (rc[i + 1] - rc[i])
                lam, u, _, _ = step_fields(np.array([100.0, 180.0]), r0, w)
                Vb = np.sqrt(G * (6e10 + N_MW) / rcz) / VF
                found.append((r0, w, rcz, Vb))
                P('  %4d  %6.0f  %6.0f  %6.1f   %.3f     %.3f      %.2f        %s'
                  % (r0, w, r0 + w / 2, rcz, lam[0], lam[1], Vb, '+' if F[i + 1] > F[i] else '-'))
    if found:
        f = np.array(found)
        j = np.argmax(f[:, 2])
        P('  least compressed zero: r0 = %d, w = %.0f, r_c = %.1f kpc (vs 180), bump V(r_c)/V_f = %.2f' % (f[j, 0], f[j, 1], f[j, 2], f[j, 3]))
    else:
        P('  no zero on the family')
open(OUT, 'w').write('\n'.join(out) + '\n')

# ---- rotation-curve check of the least compressed zeros (law intact or not ?) ----
P('\n## rotation curve of balance zeros vs the law (V_c / V_law, V_law with the lam = 1 law charge up to r_ex = 180)')
prof = mw_law_profile()
def vc_state(r0, w, rr, N=N_MW, bar=MW):
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 40000),
                                  np.geomspace(r0 + w + 5, r0 + w + 3000, 2000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    Mb = bar.Mb * r**2 / (r + bar.ab)**2
    return np.interp(rr, r, np.sqrt(G * (M + Mb) / r))
rr = np.array([20., 50., 80., 100., 150., 200., 300.])
Mbp = MW.Mb * rr**2 / (rr + MW.ab)**2
Vlaw = np.sqrt(G * (np.interp(rr, prof['r'], prof['M']) + Mbp) / rr)
P('  r [kpc]           : ' + ' '.join('%6.0f' % x for x in rr))
P('  V_law [km/s]      : ' + ' '.join('%6.1f' % x for x in Vlaw))
for k, r0, w in ((0.0, 5, 626), (0.125, 5, 571), (0.3, 5, 492), (0.3, 20, 346), (0.42, 5, 452), (1.0, 5, 335)):
    v = vc_state(r0, w, rr)
    P('  k=%.3f r0=%2d w=%3d : V/V_law = %s' % (k, r0, w, ' '.join('%6.2f' % x for x in v / Vlaw)))
open(OUT, 'w').write('\n'.join(out) + '\n')

# ---- local residual of the u-equation on the balance zeros (F = 0 is necessary, not sufficient) ----
P('\n## local residual J_v27(r) = Pi0/(1+lam)^2 - sig*^2 rho + [V(q)+(1-lam)q^2]/4piG - K lap(u)/lam_u (zero everywhere for a stationary sphere)')
P('  F = int(-lam\') J dr ; R1 = int |lam\'| |J| dr (both in Pi0). R1 >> |F| means J changes sign: the profile is not stationary.')
def residual(r0, w, k, N=N_MW, bar=MW):
    K = k * KU
    r = np.unique(np.concatenate([np.geomspace(0.02, 5, 1500), np.linspace(5, r0 + w + 5, 40000),
                                  np.geomspace(r0 + w + 5, r0 + w + 3000, 2000)]))
    lam, u, up, upp = step_fields(r, r0, w)
    lamu = (np.pi / 2) * np.sin(np.pi * u)
    lamp = lamu * up
    qeq, Meq = charge_equilibrium(r, lam, lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(r)) < i_c, Meq, N)
    q = G * M / r**2
    rho = np.gradient(M, r, edge_order=2) / (4 * np.pi * r**2); rho[i_c:] = 0
    mid = (lam > 1e-6) & (lam < 1 - 1e-6)
    Pq = (V(q) + (1 - lam) * q**2) / FOURPIG
    J = np.where(mid, PI0 / (1 + lam)**2 - SIGS**2 * rho + Pq - K * (upp + 2 * up / r) / np.where(mid, lamu, 1.0), 0.0)
    F = simpson(-lamp * J, x=r) / PI0
    R1 = simpson(np.abs(lamp * J), x=r) / PI0
    # where J > 0 (lam wants to drop) and < 0 (lam wants to grow), weighted by |lam'|
    pos = simpson(np.where(J > 0, -lamp * J, 0), x=r) / PI0
    return F, R1, pos, pos - F
for k, r0, w in ((0.0, 5, 626), (0.125, 5, 571), (0.3, 5, 492), (0.3, 20, 346), (0.42, 5, 452), (1.0, 5, 335)):
    if k == 0.0:
        k = 1e-9
    F, R1, pos, neg = residual(r0, w, k)
    P('  k=%.3f r0=%2d w=%3d : F = %+.3f ; R1 = %.3f ; part with J>0: %+.3f, J<0: %+.3f' % (k, r0, w, F, R1, pos, -neg))
open(OUT, 'w').write('\n'.join(out) + '\n')
