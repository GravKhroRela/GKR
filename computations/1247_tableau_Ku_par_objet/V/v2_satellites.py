"""1247 / V - v2: satellites in a host domain ("une seule polarisation par milieu") and isolated dust candidates.

Margin s (lib1240.s_crit, joint vector cost, host saturated, u_s = 0 at R = r_J or 2 r_J): linear in K, k_min = 1/s(k=1).
Candidate K_eff(q): radial stiffness k(r) = K_eff(q_rms(r)), q_rms^2 = q_h^2 + q_s(r)^2 (angle average of |q_h z + q_s r_hat|^2),
solved with lib1247.s_crit_var (same problem, variable stiffness; reproduces s_crit at k = 1 to 1e-5): dust holds iff s > 1.

A. LMC in the Milky Way (1240 inputs: Erkal+2019, van der Marel & Kallivayalil 2014, Pietrzynski+2019) - recomputation.
B. M33 in M31 (NEW): M33 NFW halo (Corbelli+2014: M = 4.3e11, c = 10 ; vdM+2019 model mass 2.5e11 ; low 5e10-1e11),
   baryons ~ 0.02 x 4.3e11 = 8.6e9 (Corbelli+2014 baryon fraction) ; M31 baryons 1.0e11 (Chemin+2009: M* = 9.5e10,
   HI 4.2e9, H2 3.5e8) ; separation 203-220 kpc (from D(M31) = 770-785 kpc, D(M33) = 794-840 kpc and the sky separation).
   Host charge field: (L) GKR law of M31 baryons ; (M) total mass M31(<D) - baryons with M(<D) from 1.0-1.5e12.
C. Spheroid check (Draco, Fornax) - 1106/1240 setting.
D. Isolated dust candidates (Leo T, Phoenix): Hardy threshold of an inherited cored halo (pseudo-isothermal, V = sqrt(2..3) sigma,
   r_c = r_h, edge 12.55 rhobar): if the object is dust AND outside every host domain, k >= k_crit.
Run: python3 -I v2_satellites.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1247/V')
from lib1247 import *
from lib1247 import NFWSat
from lib1240 import s_crit, IsoSat, HernSat, jacobi, hern_a_from_V, q_law
from lib1230 import MW

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)


def line(tag, qh, sat, R, extra=''):
    s = s_crit(qh, sat.qs, sat.rho, R)
    kmin = 1 / s
    kf = lambda r: keff(np.sqrt(qh**2 + sat.qs(r)**2))      # radial (angle-rms) charge field on the ball
    sc = s_crit_var(qh, sat.qs, sat.rho, R, kfun=kf)
    rr = np.linspace(0.02 * R, R, 50)
    qq = np.sqrt(qh**2 + sat.qs(rr)**2) / A0
    P('  %-40s R=%6.1f s=%6.2f k_min=%.3f | q_rms/a0 on ball %.3f-%.3f, K_eff %.2f-%.2f | candidate s=%.2f -> %s %s'
      % (tag, R, s, kmin, qq.min(), qq.max(), keff(qq.max() * A0), keff(qq.min() * A0), sc,
         'dust holds' if sc > 1 else 'DUST LOST', extra))
    return s, kmin, sc

# ---------------- A. LMC ----------------
P('=== A. LMC in the Milky Way domain (1240 inputs) ===')
D = 49.0
gb = MW.gb(D); qh = q_law(gb); Vh = np.sqrt((gb + qh) * D)
P('  host (GKR law, Hernquist 6e10): q_h = %.1f (km/s)^2/kpc = %.4f a0 ; V_h = %.1f km/s ; K_eff(q_h) = %.3f' % (qh, qh / A0, Vh, keff(qh)))
for Vc in (91.7, 72.9, 110.5):
    sat = HernSat(1.38e11, hern_a_from_V(1.38e11, Vc, 8.7), 3.2e9, 1.5)
    rJ = jacobi(sat, D, Vh)
    line('LMC Hern 1.38e11 V(8.7)=%.1f, r_J' % Vc, qh, sat, rJ)
    line('LMC Hern 1.38e11 V(8.7)=%.1f, 2 r_J' % Vc, qh, sat, 2 * rJ)

# ---------------- B. M33 ----------------
P('\n=== B. M33 in the M31 domain (new) ===')
# separation from standard coordinates (de memoire): M31 00h42m44.3s +41d16m09s ; M33 01h33m50.9s +30d39m37s
ra1, de1 = np.radians(15 * (0 + 42 / 60 + 44.3 / 3600)), np.radians(41 + 16 / 60 + 9 / 3600)
ra2, de2 = np.radians(15 * (1 + 33 / 60 + 50.9 / 3600)), np.radians(30 + 39 / 60 + 37 / 3600)
cth = np.sin(de1) * np.sin(de2) + np.cos(de1) * np.cos(de2) * np.cos(ra1 - ra2)
P('  sky separation M31-M33 = %.2f deg' % np.degrees(np.arccos(cth)))
for d1, d2 in ((770, 794), (785, 794), (770, 840), (785, 840)):
    P('    D(M31)=%d, D(M33)=%d kpc -> 3D separation %.0f kpc' % (d1, d2, np.sqrt(d1**2 + d2**2 - 2 * d1 * d2 * cth)))
MbM31, aM31 = 1.0e11, 4.0
for Dm in (203.0, 220.0):
    gbm = G * MbM31 / (Dm + aM31)**2
    hosts = {'law(M31 baryons 1e11)': q_law(gbm)}
    for Mt in (1.0e12, 1.5e12):
        hosts['M(<D)=%.1e - baryons' % Mt] = G * (Mt - MbM31) / Dm**2
    for hn, qh in hosts.items():
        Vh = np.sqrt((gbm + qh) * Dm)
        P('  D=%.0f host %-26s q_h = %.1f = %.4f a0 ; V_h = %.0f km/s ; K_eff(q_h) = %.2f' % (Dm, hn, qh, qh / A0, Vh, keff(qh)))
        for M200, c in ((4.3e11, 10), (2.5e11, 10), (1.0e11, 12), (5e10, 13)):
            sat = NFWSat(M200, c, 8.6e9 if M200 > 1e11 else 4e9, 2.0)
            rJ = jacobi(sat, Dm, Vh)
            Vmax = np.max(np.sqrt(G * sat.Mtot(np.linspace(1, 60, 300)) / np.linspace(1, 60, 300)))
            line('M33 NFW %.1e c=%d (Vmax %.0f), r_J' % (M200, c, Vmax), qh, sat, rJ, '[D=%.0f %s]' % (Dm, hn[:6]))
            line('M33 NFW %.1e c=%d, 2 r_J' % (M200, c), qh, sat, 2 * rJ, '[D=%.0f %s]' % (Dm, hn[:6]))
# check: Corbelli NFW circular speed at 23 kpc (data: 120-130 km/s with baryons)
sat = NFWSat(4.3e11, 10, 8.6e9, 2.0)
P('  check Corbelli NFW 4.3e11 c=10: V_c(23 kpc) incl. baryons = %.1f km/s (data 120-130) ; R200 = %.0f kpc'
  % (np.sqrt(G * sat.Mtot(23.0) / 23.0), sat.R200))

# ---------------- C. spheroids ----------------
P('\n=== C. spheroids (1106/1240 setting: iso charge V = sqrt3 sigma, r_c = r_h, host 200 km/s flat, R = r_J) ===')
for nm, sig, rh, Dg in (('Draco', 9.55, 0.19322, 81.5), ('Fornax', 11.7, 0.71, 147.0), ('Sculptor', 9.2, 0.28, 86.0)):
    sat = IsoSat(np.sqrt(3) * sig, rh)
    R = Dg * sat.Vs / (np.sqrt(2) * 200.0)
    line('%s D=%.0f' % (nm, Dg), 200.0**2 / Dg, sat, R)

# ---------------- D. isolated dust candidates ----------------
P('\n=== D. isolated dust candidates: Hardy threshold of an inherited cored halo (if outside every host domain) ===')
for nm, sig, rh, dist in (('LeoT', 7.07, 0.152, '409 kpc (Vaz+2023)'), ('Phoenix', 9.3, 0.242, '~415 kpc (de memoire)'),
                          ('LeoII', 7.5, 0.18, '233 kpc'), ('LeoI', 9.3, 0.25, '254 kpc')):
    for fac in (np.sqrt(2), np.sqrt(3), 2.0):
        V = fac * sig
        o = iso_obj(V, rh, edge_iso(V))
        a = analyse(o)
        P('  %-8s (%s) V = %.2f sigma = %5.1f km/s, r_c = %.3f: k_crit = %.3f (V_sp = %.1f) ; candidate f_crit = %.3f ; q_dec/a0 = %.3f'
          % (nm, dist, fac, V, rh, a['k_crit'], a['V_sp'], a['f_crit'], a['q_mean_const']))

open('/home/claude/gkr/dossier_1247/V/v2_satellites_out.txt', 'w').write('\n'.join(out) + '\n')
