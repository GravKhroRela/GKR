"""1250 / V - Q3: the trapped labelled charge for all objects, K_u window k in [0.125, 0.42].

For each isolated object (baryons Hernquist, labelled inventory N = law charge at r_ex, as in 1240/1248/1249):
 (a) best wall beyond r_ex on the trial family (min F over r0 >= r_ex, w = 0.5-3 ell): F_min, its J_c (trapped push),
     the trapped field cost at mid-wall q(R_h)^2/8piG ;
 (b) the least-compressed zero of F (walls starting near the centre, as in 1248): r_c/r_ex, q(r_c)/a0, speed bump,
     and the MW activity at Leo II (211.5), Leo I (262), Phoenix (409) ;
 (c) the area-law radius R_A = sqrt(G N/a0).
Run: python3 -I -B v3_objects.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1250/V')
from lib1250 import *

OUT = '/home/claude/gkr/dossier_1250/V/v3_objects_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

OBJ = (('MW 6e10, 180', 6e10, 180.0, True), ('1e11, 254', 1e11, 254.0, False), ('3e10, 137', 3e10, 137.0, False),
       ('M33-like 8.6e9, 121', 8.6e9, 121.0, False), ('LMC-like 3.2e9, 107', 3.2e9, 107.0, False),
       ('dwarf 1e9, 80', 1e9, 80.0, False), ('dwarf 1e8, 40', 1e8, 40.0, False))

for k in (0.125, 0.3, 0.42):
    K = k * KU; ell = ell_of_K(K)
    P('\n## k = %.3f, ell = %.0f kpc  (units PI0)' % (k, ell))
    P('  object                 | best wall beyond r_ex: F_min (r0, w, R_h) Jc  q(R_h)^2/8piG | least-compressed zero of F: r0 w R_h r_c/r_ex q(r_c)/a0 V(r_c)/V_f | R_A')
    for name, Mb, rex, mw in OBJ:
        bar, N = galaxy(Mb, rex, mw)
        Vf = (G * Mb * A0)**0.25
        best = None
        for r0 in (rex, 1.5 * rex, 2 * rex, 3 * rex):
            for wf in (0.5, 1.0, 1.5, 2.0, 3.0):
                t = path_terms(r0, wf * ell, N=N, bar=bar, K=K)
                if best is None or t['F'] < best['F']:
                    best = t
        qh = np.interp(best['Rh'], best['r'], best['q'])
        # zeros along w at small r0
        ws = np.array([40, 60, 80, 100, 130, 160, 200, 250, 300, 350, 400, 450, 500, 600, 700, 850, 1000]) * (rex / 180.0)
        zero = None
        for r0 in (5.0 * rex / 180, 10.0 * rex / 180, 20.0 * rex / 180):
            Fs = []; ts = []
            for w in ws:
                t = path_terms(r0, w, N=N, bar=bar, K=K); Fs.append(t['F']); ts.append(t)
            Fs = np.array(Fs)
            for i in range(len(ws) - 1):
                if Fs[i] * Fs[i + 1] < 0:
                    a = Fs[i] / (Fs[i] - Fs[i + 1])
                    w = ws[i] + a * (ws[i + 1] - ws[i])
                    t = path_terms(r0, w, N=N, bar=bar, K=K)
                    if zero is None or t['rc'] > zero['rc']:
                        zero = t
        RA = area_radius(N)
        if zero is not None:
            VA = np.sqrt(G * (N + Mb * zero['rc']**2 / (zero['rc'] + bar.ab)**2) / zero['rc']) / Vf
            ztxt = '%4.0f %5.0f %5.0f  %.2f  %.3f  %.2f' % (zero['r0'], zero['w'], zero['Rh'], zero['rc'] / rex, zero['qmax'], VA)
            if mw:
                ztxt += '  lam(211.5, 262, 409) = %.2f %.2f %.2f' % tuple(np.interp([211.5, 262., 409.], zero['r'], zero['lam']))
        else:
            ztxt = 'no zero on the family'
        P('  %-22s | %.2f (%4.0f, %4.0f, %5.0f) %5.2f  %.3f | %s | %.1f'
          % (name, best['F'], best['r0'], best['w'], best['Rh'], best['Jc'], qh**2 / (2 * FOURPIG) / PI0, ztxt, RA))
    open(OUT, 'w').write('\n'.join(out) + '\n')
