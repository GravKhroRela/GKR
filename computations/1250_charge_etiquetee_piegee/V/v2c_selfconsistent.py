"""1250 / V - Q2 (variant v2c, starts near the area law R_A = 38.7 kpc; coarser shooting, k = 0.3 only, output written each iteration): self-consistent stationary sphere with the labelled inventory N held fixed (MW, k = 0.3 and 0.125, 0.42).

The charge is recomputed from the current activity profile (exact static equilibrium including the latent-heat force,
lib1230.charge_equilibrium, N fixed), then the state field is SHOT through that charge (lib1249.shoot_g, gain = 0:
separatrix between 'overshoots' and 'falls back', no position imposed), and the two are iterated with damping.
A fixed point is a stationary sphere with trapped charge. We report whether it exists, where the wall is, how much the
charge is compressed (r_c vs 180 kpc, q(r_c)/a0), the speed bump, and the local residual.
Run: python3 -I -B v2_selfconsistent.py
"""
import sys; sys.path.insert(0, '/home/claude/gkr/dossier_1250/V')
from lib1250 import *
import time

OUT = '/home/claude/gkr/dossier_1250/V/v2c_selfconsistent_out.txt'
out = []
def P(*a):
    out.append(' '.join(str(x) for x in a)); print(out[-1], flush=True)

RG = np.unique(np.concatenate([np.geomspace(0.05, 5, 600), np.linspace(5, 3000, 30000), np.geomspace(3000, 40000, 2000)]))


def charge_from_u(u, N=N_MW, bar=MW):
    lam = np.sin(np.pi * u / 2)**2
    up = np.gradient(u, RG, edge_order=2)
    lamp = (np.pi / 2) * np.sin(np.pi * u) * up
    qeq, Meq = charge_equilibrium(RG, np.maximum(lam, 1e-12), lamp, bar)
    i_c = np.argmax(Meq >= N)
    M = np.where(np.arange(len(RG)) < i_c, Meq, N)
    q = G * M / RG**2
    rho = np.gradient(M, RG, edge_order=2) / (4 * np.pi * RG**2); rho[i_c:] = 0
    return dict(r=RG, q=q, rho=rho, M=M, rc=RG[i_c], rhomin=rho[:i_c].min())


def u_from_shot(s):
    r, uu = s['r'], s['u']
    i_end = np.argmin(uu)
    r, uu = r[:i_end + 1], np.clip(uu[:i_end + 1], 0, 1)
    return np.interp(RG, r, uu, left=1.0, right=0.0)


def iterate(K, u0, beta=0.6, nit=16, tag=''):
    u = u0.copy()
    hist = []
    for it in range(nit):
        prof = charge_from_u(u)
        s = shoot_g(ZERO, K, prof, nscan=20, nbis=40, max_step=3.0, rmax=4000.0,
                    r_start=max(0.5 * prof['rc'], 5.0))
        if not s['ok']:
            P('   it %2d: r_c = %6.1f  no separatrix found (signs %s)' % (it, prof['rc'], ''.join('+' if x > 0 else ('-' if x < 0 else '0') for x in s['signs'])))
            return None, hist
        us = u_from_shot(s)
        lam_s = np.sin(np.pi * us / 2)**2
        Rh = RG[np.argmax(lam_s < 0.5)]
        lam_rc = np.interp(prof['rc'], RG, lam_s)
        du = np.max(np.abs(us - u))
        hist.append((it, prof['rc'], Rh, lam_rc, du))
        P('   it %2d: r_c = %6.1f  q(r_c)/a0 = %.3f  shot R_h = %6.1f  lam(r_c) = %.3f  max|du| = %.3e  rho_min = %.2e'
          % (it, prof['rc'], np.interp(prof['rc'], RG, prof['q']) / A0, Rh, lam_rc, du, prof['rhomin']))
        open(OUT, 'w').write('\n'.join(out) + '\n')
        u = (1 - beta) * u + beta * us
        if du < 2e-3:
            break
    return u, hist


for k in (0.3,):
    K = k * KU
    P('\n## k = %.3f (ell = %.0f kpc)' % (k, ell_of_K(K)))
    for (r0, w) in ((5.0, 70.0), (20.0, 40.0)):
        P('  start: trial wall r0 = %.0f, w = %.0f' % (r0, w))
        lam0, u0, _, _ = step_fields(RG, r0, w)
        t0 = time.time()
        u, hist = iterate(K, u0)
        if u is not None:
            prof = charge_from_u(u)
            lam = np.sin(np.pi * u / 2)**2
            Mb = MW.Mb * RG**2 / (RG + MW.ab)**2
            Vc = np.sqrt(G * (prof['M'] + Mb) / RG)
            law = law_profile(N_MW, MW)
            Vl = np.sqrt(G * (np.interp(RG, law['r'], law['M']) + Mb) / RG)
            rr = np.array([50., 80., 100., 150., 200.])
            P('  end: R_h = %.1f kpc ; r_c = %.1f (law 180) ; q(r_c)/a0 = %.3f ; V/V_law at %s = %s ; %.0f s'
              % (RG[np.argmax(lam < 0.5)], prof['rc'], np.interp(prof['rc'], RG, prof['q']) / A0,
                 rr.astype(int).tolist(), ' '.join('%.2f' % x for x in np.interp(rr, RG, Vc / Vl)), time.time() - t0))
        open(OUT, 'w').write('\n'.join(out) + '\n')
    if k != 0.3:
        pass
open(OUT, 'w').write('\n'.join(out) + '\n')
