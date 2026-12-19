"""1234 / V - Q3 (track C: a conserved activity held by a global multiplier mu).

Static condition (fixed charge): K_u (u'' + 2u'/r) = lam_u [m(lam, r) - mu], m = d e/d lam (lib1234).
Families of stationary domains for a range of mu:
  part 'empty' : no charge, no field (universal; the fond's mean charge only shifts mu by PI0/25.1)
  part 'mw'    : Milky-Way law charge (lam = 1 inside r_c = 180 kpc, N = 1.21e12 Msun) and its field beyond
  part 'dwarf' : M_b = 1e9 Msun (Hernquist a = 1 kpc), r_ex = 80 kpc (assumed)
  part 'flow'  : constrained gradient flow (wall units) at fixed Q above / below Q_min (empty space + fond charge)
For each solution: R_h (lam = 1/2), Q = int lam dV, R_eq = (3Q/4pi)^(1/3), lam(r_c), Laplace term B = 2 int K u'^2/r,
latent-heat term on the tail inside the charge, sig*^2 int rho lam' dr (it would be eliminated if the charge re-equilibrated).
Stability at fixed Q (Vakhitov-Kolokolov): stable iff dQ/dmu < 0.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1234/V")
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from lib1234 import (PI0, KU, ELL, SIGS, G, FOURPIG, U1, V, dV, N_MW, REX, RHOBAR, MW, shoot, domain_stats,
                     mw_law_profile, e_of, Pi, q_law)
from lib1230 import Hernquist

part = sys.argv[1]
out = []
P = lambda *a: (out.append(' '.join(str(x) for x in a)), print(out[-1], flush=True))


def terms(sol, prof):
    r, u = sol['r'], sol['u']
    i_end = np.argmin(u)
    r, u = r[:i_end + 1], u[:i_end + 1]
    cs = CubicSpline(r, u)
    rf = np.linspace(r[0], r[-1], 200001); uf = cs(rf); upf = cs(rf, 1)
    B = simpson(2 * KU * upf**2 / rf, x=rf)
    lat = 0.0
    if prof is not None:
        rho = np.where(rf < prof['rc'], np.interp(rf, prof['r'], prof['rho']), 0.0)
        lamp = 0.5 * np.pi * np.sin(np.pi * uf) * upf
        lat = SIGS**2 * simpson(rho * lamp, x=rf)
    return B, lat


def family(mus, prof, label, **kw):
    P('--- %s ---' % label)
    P('  mu/PI0   R_h    R(0.9)  R(0.1)  R(0.01)  R_eq   Q[kpc^3]   lam_centre lam(r_c)  B/PI0  latent/PI0  mu-latent')
    rows = []
    for f in mus:
        s = shoot(f * PI0, prof=prof, **kw)
        if not s['ok']:
            P('  %.3f  no stationary monotone domain found' % f); continue
        st = domain_stats(s, prof)
        B, lat = terms(s, prof)
        lrc = st.get('lam_rc', np.nan)
        P('  %.3f  %6.0f  %6.0f  %6.0f  %6.0f  %6.0f  %.3e  %.4f  %.4f  %.3f  %+.3f  %.3f'
          % (f, st['Rh'], st['r0.9'], st['r0.1'], st['r0.01'], st['Req'], st['Q'], s['lam'][0], lrc, B / PI0, lat / PI0, f - lat / PI0))
        rows.append((f, st['Rh'], st['Q'], s['lam'][0], lrc, B / PI0, lat / PI0, st['Req']))
    rows = np.array(rows)
    if len(rows) > 2:
        dQ = np.diff(rows[:, 2]) / np.diff(rows[:, 0])
        P('  dQ/dmu signs between successive mu:', ' '.join('-' if x < 0 else '+' for x in dQ))
        j = np.argmin(rows[:, 2])
        P('  Q_min over the scan: %.3e kpc^3 at mu = %.3f PI0 (R_eq = %.0f kpc, R_h = %.0f kpc)' % (rows[j, 2], rows[j, 0], rows[j, 7], rows[j, 1]))
    return rows


if part == 'empty':
    rows = family([0.55, 0.6, 0.7, 0.8, 0.85, 0.88, 0.9, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98], None,
                  'empty space (no charge, no field); total gain mu_eff = mu ; with the fond charge mu = mu_eff - PI0/25.1',
                  v_lo=-25.0, v_hi=-1e-3, nscan=12, nbis=60)
    P('  saturation of the centre lam(0) >= 0.99 requires mu_eff <= ~0.8 (see table)')

elif part == 'mw':
    prof = mw_law_profile()
    P('MW: r_c = %.1f kpc, N = %.3e Msun, rho(r_c-) = %.3e, sig*^2 rho(r_c-) = %.1f PI0'
      % (prof['rc'], N_MW, np.interp(prof['rc'] - 1, prof['r'], prof['rho']),
         SIGS**2 * np.interp(prof['rc'] - 1, prof['r'], prof['rho']) / PI0))
    family([0.55, 0.6, 0.65, 0.7, 0.72, 0.74, 0.76, 0.78, 0.8, 0.85, 0.9, 0.95], prof, 'Milky Way (fixed law charge)',
           v_lo=-25.0, v_hi=-0.3, nscan=60, nbis=60)

elif part == 'dwarf':
    bar = Hernquist(1e9, 1.0)
    rex = 80.0
    N = rex**2 * q_law(bar.gb(rex)) / G
    prof = mw_law_profile(N=N, bar=bar)
    Vf = (G * 1e9 * 3493.0)**0.25
    P('dwarf: M_b = 1e9 Msun, V_f(deep) = %.0f km/s, r_ex = %.0f kpc (assumed), N = %.3e, r_c = %.1f' % (Vf, rex, N, prof['rc']))
    family([0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], prof, 'dwarf (fixed law charge)', v_lo=-25.0, v_hi=-0.3, nscan=60, nbis=60)

elif part == 'flow':
    # constrained gradient flow, wall units (K = 1, PI0 = 1, r in ell), empty space + fond charge (gain 1/25.1)
    dr = 0.02; r = np.arange(dr / 2, 14.0, dr); dt = 0.2 * dr**2
    g_fond = 1 / 25.1
    def run(R0, T):
        u = 0.5 * (1 - np.tanh((r - R0) / 0.4))
        lam = np.sin(np.pi * u / 2)**2
        Q0 = 4 * np.pi * np.sum(lam * r**2) * dr
        t = 0.0; hist = []
        nsteps = int(T / dt)
        for k in range(nsteps):
            up = np.empty_like(u)
            up[1:-1] = (u[2:] - u[:-2]) / (2 * dr); up[0] = 0.0; up[-1] = 0.0
            lap = np.empty_like(u)
            lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dr**2
            lap[0] = 2 * (u[1] - u[0]) / dr**2; lap[-1] = 2 * (u[-2] - u[-1]) / dr**2
            lap = lap + 2 * up / r
            lam = np.sin(np.pi * u / 2)**2
            lu = 0.5 * np.pi * np.sin(np.pi * u)
            gr = -lap + lu * (1 / (1 + lam)**2 - g_fond)
            w = r**2
            mu = np.sum(lu * gr * w) / max(np.sum(lu * lu * w), 1e-300)
            u = np.clip(u - dt * (gr - mu * lu), 0.0, 1.0)
            if k % int(1.0 / dt) == 0:
                Q = 4 * np.pi * np.sum(lam * r**2) * dr
                far = 4 * np.pi * np.sum((lam * r**2)[r > 8]) * dr
                hist.append((k * dt, mu, lam[0], r[np.argmax(lam < 0.5)] if lam[0] > 0.5 else 0.0, Q, far, lam.max()))
        return Q0, hist
    for R0, T in ((2.0, 60.0), (1.0, 60.0)):
        Q0, hist = run(R0, T)
        P('flow: initial bubble R0 = %.1f ell, Q = %.2f ell^3 (%.2e kpc^3)' % (R0, Q0, Q0 * ELL**3))
        P('   t[ell^2/(K/PI0)]  mu_eff=mu+1/25.1   lam(0)   R_h/ell   Q   Q(r>8 ell)   max lam')
        for (t, mu, l0, Rh, Q, far, lm) in hist[::6] + [hist[-1]]:
            P('   %5.1f  %.4f  %.4f  %.3f  %.3f  %.3f  %.4f' % (t, mu + g_fond, l0, Rh, Q, far, lm))

open('/home/claude/gkr/dossier_1234/V/v3_trackC_%s_out.txt' % part, 'w').write('\n'.join(out) + '\n')
