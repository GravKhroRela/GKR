"""1240 / V - Q1: margin of the LMC (and Leo I, Leo II) recomputed with an own solver.

A. Reproduce 1106/V (isothermal host 200 km/s, D = 50 kpc, LMC iso V = 92, rc = 1-3, baryons 3.3e9) -> 4.84-5.44.
B. Updated inputs (verified online): LMC heliocentric distance 49.59 kpc (Pietrzynski+2019) -> galactocentric ~49.0 kpc;
   LMC V_c = 91.7 +- 18.8 km/s at 8.7 kpc, M(8.7) = 1.7e10 (van der Marel & Kallivayalil 2014);
   LMC total mass 1.38(+0.27,-0.24)e11 (Erkal+2019); MW mass within 50 kpc 3.80(+0.14,-0.11)e11 (Erkal+2019).
   Host charge field q_h: (H1) V_h^2/D with 200 km/s [1106] ; (H2) Erkal M(<50) minus MW baryons 6e10 ;
   (H3) GKR law q_law(g_b) for the MW model of 1215-1237 (Hernquist 6e10).
   Satellite edge R = r_J (computed per model, flat host) or 2 r_J. k_min = 1/s_crit(k=1).
C. Leo I, Leo II: joint margin (Lambda = 1) and free-rotor Hardy threshold V_inf,sp (host lambda_h < 1).
Run: python3 -I v1_lmc.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1240/V')
from lib1240 import *
from lib1230 import MW

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

VINF1 = vinf_of_K(KU)
P('# V_inf(K_u,v27) = %.3f km/s (1106 used 16.5: factor (16.5/%.2f)^2 = %.4f on all 1106 margins)' % (VINF1, VINF1, (16.5 / VINF1)**2))

# ---------------- A. reproduction of 1106 ----------------
P('\n=== A. reproduction of 1106/V (P1 joint vector cost, Lambda = 1, R = r_J) ===')
corr = (16.5 / VINF1)**2
dr = IsoSat(np.sqrt(3) * 9.55, 0.19322)
R = 81.5 * dr.Vs / (np.sqrt(2) * 200.0)
for N, L in ((300, 8), (600, 14), (1000, 20)):
    s = s_crit(200.0**2 / 81.5, dr.qs, dr.rho, R, N=N, L=L)
    P('  Draco N=%d L=%d: s = %.2f  (x%.4f -> %.2f at V_inf=16.5 ; 1106: 205.11)' % (N, L, s, corr, s * corr))
for D in (50.0, 100.0):
    for rc in (1.0, 3.0):
        lmc = IsoSat(92.0, rc, 3.3e9, 1.5)
        R = D * 92.0 / (np.sqrt(2) * 200.0)
        s1 = s_crit(200.0**2 / D, lmc.qs, lmc.rho, R)
        s2 = s_crit(200.0**2 / D, lmc.qs, lmc.rho, 2 * R)
        P('  LMC D=%3.0f rc=%.0f R=%.1f: s = %.2f (2R: %.2f)  -> at V_inf=16.5: %.2f (%.2f)' % (D, rc, R, s1, s2, s1 * corr, s2 * corr))
P('  1106: D=50: 4.84/5.15 (2R: 1.39/1.41) ; D=100: 5.30/5.44 (2R: 1.56/1.57)')

# ---------------- B. updated LMC ----------------
P('\n=== B. LMC with updated inputs ===')
D_helio = 49.59
l, b = np.radians(280.47), np.radians(-32.89)
R0 = 8.2
D = np.sqrt(D_helio**2 + R0**2 - 2 * D_helio * R0 * np.cos(b) * np.cos(l))
P('  galactocentric distance (l=280.47, b=-32.89, R0=8.2): D = %.2f kpc' % D)
gbMW = MW.gb(D)
qlaw = q_law(gbMW)
hosts = {
    'H1 iso 200 [1106]': (200.0**2 / D, 200.0),
    'H2 Erkal M(<50)=3.80e11': (G * 3.80e11 / 50.0**2 * (50.0 / D)**0 - gbMW, np.sqrt(G * 3.80e11 / 50.0)),
    'H2- (3.69e11)': (G * 3.69e11 / 50.0**2 - gbMW, np.sqrt(G * 3.69e11 / 50.0)),
    'H2+ (3.94e11)': (G * 3.94e11 / 50.0**2 - gbMW, np.sqrt(G * 3.94e11 / 50.0)),
    'H3 GKR law (Hern 6e10)': (qlaw, np.sqrt((gbMW + qlaw) * D)),
}
for k_, (qh, Vh) in hosts.items():
    P('  host %-26s q_h = %6.1f (km/s)^2/kpc = %.4f a0 ; V_h(D) = %5.1f km/s' % (k_, qh, qh / A0, Vh))

Mb_L, ab_L = 3.2e9, 1.5
sats = {}
for rc in (1.0, 3.0):
    sats['iso V=92 rc=%.0f' % rc] = IsoSat(92.0, rc, Mb_L, ab_L)
for Vc in (91.7, 72.9, 110.5):
    for M in (1.38e11, 1.14e11, 1.65e11):
        a = hern_a_from_V(M, Vc, 8.7)
        if a > 0:
            sats['Hern M=%.2e V8.7=%.1f a=%.1f' % (M, Vc, a)] = HernSat(M, a, Mb_L, ab_L)
P('  (LMC baryons: Hernquist %.1e, a = %.1f kpc ; Hernquist models: a fixed by V_c(8.7 kpc))' % (Mb_L, ab_L))
P('  %-36s %-26s %6s %8s %7s %7s %7s %7s' % ('LMC model', 'host', 'r_J', 'M(<rJ)', 's(rJ)', 'k_min', 's(2rJ)', 'k_min'))
rows = []
for sn, sat in sats.items():
    for hn, (qh, Vh) in hosts.items():
        if hn.startswith('H2-') or hn.startswith('H2+'):
            if not sn.startswith('Hern M=1.38e+11 V8.7=91.7'):
                continue
        rJ = jacobi(sat, D, Vh)
        s1 = s_crit(qh, sat.qs, sat.rho, rJ)
        s2 = s_crit(qh, sat.qs, sat.rho, 2 * rJ)
        rows.append((sn, hn, rJ, s1, s2))
        P('  %-36s %-26s %6.1f %8.2e %7.2f %7.3f %7.2f %7.3f' % (sn, hn, rJ, sat.Mtot(rJ), s1, 1 / s1, s2, 1 / s2))
P('  check of M(8.7 kpc) for the Hernquist models (vdM&K 2014: 1.7 +- 0.7 e10): ' +
  ' ; '.join('%s: %.2e' % (sn.split(' a=')[0], s.Mtot(8.7)) for sn, s in sats.items() if sn.startswith('Hern')))
# analytic ball bound (separable, uniform gain) for reference
for hn, (qh, Vh) in hosts.items():
    rJ = D * 92.0 / (np.sqrt(2) * Vh)
    P('  analytic separable ball bound, iso LMC, %-26s: s >= (2 pi Kc^(1/2).. ) -> (4 pi sig* V_inf/(q_h r_J))^2 = %.1f'
      % (hn, (4 * np.pi * SIGS * VINF1 / (qh * rJ))**2))

# convergence for one updated case
sat = sats['Hern M=1.38e+11 V8.7=91.7 a=%.1f' % hern_a_from_V(1.38e11, 91.7, 8.7)]
qh, Vh = hosts['H3 GKR law (Hern 6e10)']
rJ = jacobi(sat, D, Vh)
for N, L in ((400, 10), (600, 14), (1000, 22)):
    P('  convergence (Hern 1.38e11, H3, r_J): N=%d L=%d s = %.3f' % (N, L, s_crit(qh, sat.qs, sat.rho, rJ, N=N, L=L)))
# pericentre: LMC is just past pericentre (~48 kpc); check D = 48
P('  at D = 48 kpc (pericentre region), Hern 1.38e11 / H3: s(rJ) = %.2f' %
  s_crit(q_law(MW.gb(48.0)), sat.qs, sat.rho, jacobi(sat, 48.0, np.sqrt((MW.gb(48.0) + q_law(MW.gb(48.0))) * 48.0))))

# ---------------- C. Leo I, Leo II ----------------
P('\n=== C. Leo I and Leo II ===')
N_MW = 1.21e12
leo = {'LeoI': dict(sig=9.29, rh=0.229, D=(258.2, 262.0), peri=(47.5, 91.0)),
       'LeoII': dict(sig=7.53, rh=0.148, D=(211.5, 235.6), peri=(61.4, 161.0))}
P('  distances: Leo I helio 254 (+16,-19) kpc (Bellazzini+2004) -> R_GC ~258 ; LVDB dGC 262 ; pericentre 91+-36 (Sohn+2013), 47.5 (Pace+2022, depot)')
P('             Leo II helio 233 +- 15 (Bellazzini+2005), R_GC = 236 (Piatek+2016) ; LVDB dGC 211.5 ; pericentre 161 (36-233) (Piatek+2016), 61 (Pace+2022, depot)')
for nm, d in leo.items():
    sat = IsoSat(np.sqrt(3) * d['sig'], d['rh'])
    for Dg in d['D']:
        Mh = N_MW + 6e10
        Vh = np.sqrt(G * Mh / Dg)
        qh = G * N_MW / Dg**2
        rJk = Dg * sat.Vs / (np.sqrt(3) * Vh)        # Keplerian host beyond r_ex: tidal factor 3
        sj = s_crit(qh, sat.qs, sat.rho, rJk)
        sf = s_crit(qh, sat.qs, sat.rho, rJk, mode='free')
        P('  %-5s D=%5.1f: V_s=%.1f r_J(Kepler host)=%.1f kpc ; joint margin (Lambda=1) s=%.0f (k_min %.4f) ;'
          ' free-rotor Hardy: V_inf,sp = %.1f km/s' % (nm, Dg, sat.Vs, rJk, sj, 1 / sj, VINF1 / np.sqrt(sf)))
    for Dp in d['peri']:
        gb = MW.gb(Dp); qh = q_law(gb) if Dp < 180 else G * N_MW / Dp**2
        Vh = np.sqrt((gb + qh) * Dp)
        rJ = Dp * sat.Vs / (np.sqrt(2) * Vh)
        sf = s_crit(qh, sat.qs, sat.rho, rJ, mode='free')
        P('  %-5s pericentre %5.1f: r_J = %.2f kpc ; free-rotor Hardy V_inf,sp = %.1f km/s' % (nm, Dp, rJ, VINF1 / np.sqrt(sf)))
P('  1237 (Read et al. profiles, r_J at pericentre in a 200 km/s host): V_inf,sp = 15.4 (Leo I), 12.3 (Leo II)')
P('  V_inf at k = 0.1 / 0.15 / 0.2 / 0.3: %s km/s' % ' / '.join('%.2f' % vinf_of_K(k * KU) for k in (0.1, 0.15, 0.2, 0.3)))
open('/home/claude/gkr/dossier_1240/V/v1_lmc_out.txt', 'w').write('\n'.join(out) + '\n')
