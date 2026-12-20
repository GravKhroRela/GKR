"""1247 / V - v3: which forms of K are compatible with the set of constraints?

A. K(q) = f * (q/q0)^n, q0 = 0.1 a0 (n = -1 ~ candidate shape at small q, n = 0 constant) ; candidate itself K_eff(q).
   'upper' objects (data prefer polarised): Aquarius, CVnIdwA (Read et al. 2019 profiles): polarisable iff f < f_crit ;
   'lower' objects (dust in a host domain): LMC (central inputs, r_J), M33 (Corbelli halo 4.3e11 and 2.5e11, law host, r_J):
   dust iff f > 1/s(f=1).  Window = [max lower, min upper] ; compatible iff non-empty.
B. K(M) = k0 (M/M_ref)^m, M = baryonic mass of the polarised domain that carries the gradient (host for satellites).
C. Track C (construction, not data): existence of a domain needs Q_birth >= 8.22 l^3 -> k <= ((Q_b/8.22)^(1/3)/349 kpc)^2.
Run: python3 -I v3_forms.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1247/V')
from lib1247 import *
from lib1240 import s_crit, HernSat, jacobi, hern_a_from_V, q_law
from lib1230 import MW
import prof
from lib1247 import NFWSat

out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

Q0 = 0.1 * A0

def kq(q, n):
    x = np.maximum(np.asarray(q, float), 1e-6 * A0) / Q0
    return np.clip(x**n, 1e-8, 1e8)

# objects
dw = {}
for d in prof.read_table():
    if d['name'] in ('Aquarius', 'CVnIdwA'):
        p = prof.profile(d, 'read')
        dw[d['name']] = prof.make_obj(p, prof.edge_R(p), 500)
sats = {}
D = 49.0; gb = MW.gb(D); qh = q_law(gb); Vh = np.sqrt((gb + qh) * D)
lmc = HernSat(1.38e11, hern_a_from_V(1.38e11, 91.7, 8.7), 3.2e9, 1.5)
sats['LMC (central, r_J)'] = (qh, lmc, jacobi(lmc, D, Vh))
lmc2 = HernSat(1.38e11, hern_a_from_V(1.38e11, 72.9, 8.7), 3.2e9, 1.5)
sats['LMC (V-1sig, r_J)'] = (qh, lmc2, jacobi(lmc2, D, Vh))
Dm = 203.0; gbm = G * 1.0e11 / (Dm + 4.0)**2; qhm = q_law(gbm); Vhm = np.sqrt((gbm + qhm) * Dm)
for M200 in (4.3e11, 2.5e11):
    s_ = NFWSat(M200, 10, 8.6e9, 2.0)
    sats['M33 NFW %.1e (r_J)' % M200] = (qhm, s_, jacobi(s_, Dm, Vhm))

P('=== A. K(q) = f (q/0.1 a0)^n : window on f ===')
P('  %-6s %s' % ('n', '  '.join('%-22s' % k for k in list(dw) + list(sats))) + '   window [f_lo, f_hi]')
for n in (-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 'cand'):
    ups, lows, cells = [], [], []
    for nm, o in dw.items():
        qs = shell_q(o)
        Ksh = keff(qs) if n == 'cand' else kq(qs, n)
        fc, _ = crit(o, Ksh * KU)
        ups.append(fc); cells.append('f< %-18.3f' % fc)
    for nm, (qh_, sat, R) in sats.items():
        kf = (lambda r, qh_=qh_, sat=sat: keff(np.sqrt(qh_**2 + sat.qs(r)**2))) if n == 'cand' else \
             (lambda r, qh_=qh_, sat=sat, n=n: kq(np.sqrt(qh_**2 + sat.qs(r)**2), n))
        s1 = s_crit_var(qh_, sat.qs, sat.rho, R, kfun=kf)
        lows.append(1 / s1); cells.append('f> %-18.3f' % (1 / s1))
    lo, hi = max(lows), min(ups)
    lo_nom33 = max(lows[:2])
    P('  %-6s %s   [%.3f, %.3f] %s ; without M33: [%.3f, %.3f] %s' % (n, '  '.join(cells), lo, hi,
      'OK' if lo < hi else 'EMPTY', lo_nom33, hi, 'OK' if lo_nom33 < hi else 'EMPTY'))
P('  (f multiplies K_u,v27 (q/0.1 a0)^n ; for "cand", f multiplies the candidate K_eff(q) = eps_L l_c(q)^2: the candidate itself is f = 1)')

P('\n=== B. K(M) = k0 (M/M_ref)^m : allowed m (analytic, from the bounds of the table) ===')
bounds_up = {'Aquarius (M_b 4.4e6)': (4.4e6, 0.42), 'CVnIdwA (M_b 6.8e7)': (6.8e7, 0.746)}
bounds_lo = {'LMC in MW (host M_b 6e10)': (6e10, 0.125), 'M33 in M31, Corbelli halo (host M_b 1e11)': (1e11, 0.328),
             'M33 in M31, 2.5e11 halo': (1e11, 0.205), 'spheroids in MW': (6e10, 0.007)}
P('  constraint pairs (lower bound at large M, upper bound at small M): k0 (M_lo/M_up)^m >= k_lo/k_up -> m >= ln(k_lo/k_up)/ln(M_lo/M_up)')
for nu, (Mu, ku) in bounds_up.items():
    for nl, (Ml, kl) in bounds_lo.items():
        m_min = np.log(kl / ku) / np.log(Ml / Mu)
        P('   %-24s vs %-44s: m >= %+.3f   (K(M_lo)/K(M_up) >= %.2f over %.1f dex)' % (nu, nl, m_min, kl / ku, np.log10(Ml / Mu)))
P('  upper side for large M: no data bound below k ~ 1-3 for M_b > 1e9 (Hardy thresholds > 35 km/s ; lensing layer ~ k^1/2, v27):')
for kmax in (1.0, 3.0):
    m_max = np.log(kmax / 0.125) / np.log(6e10 / 4.4e6)
    P('   if K(MW) <= %.0f and K(Aquarius) >= 0.125 were also required: m <= %+.3f (not demanded by data)' % (kmax, m_max))

P('\n=== C. track C (construction, posited [P]): existence bound k <= ((Q_b/8.22)^(1/3)/l1)^2, l1 = 349 kpc ===')
l1 = 349.0
for nm, Qb in (('Milky Way, M200 ~1.2e12 (Q_b = 2.7e8 kpc^3, 1240)', 2.7e8), ('M_b 3e10 (1.4e8)', 1.4e8),
               ('M_b 3e9, M200 1.6e11 (3.3e7)', 3.3e7), ('M_b 1e9, M200 7e10 (1.4e7)', 1.4e7),
               ('Read dIrr upper (4e6)', 4e6), ('Read dIrr lower (1.1e5)', 1.1e5)):
    lmax = (Qb / 8.22)**(1 / 3)
    P('  %-50s l <= %6.1f kpc -> k <= %.4f' % (nm, lmax, (lmax / l1)**2))
P('  -> under track C the CONSTRUCTION wants K growing with the domain (k_max ~ Q_b^(2/3) ~ M^(2/3)); the LMC demands k >= 0.07-0.18.')

open('/home/claude/gkr/dossier_1247/V/v3_forms_out.txt', 'w').write('\n'.join(out) + '\n')
