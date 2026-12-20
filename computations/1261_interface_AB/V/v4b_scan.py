import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1261/V")
from v3_autocoherent import *
k = float(sys.argv[1])
fn = '/home/claude/gkr/dossier_1255/V/' + (f'prof_D_k{k}_zeta.npz' if k != 1.0 else 'prof_D.npz')
d0 = np.load(fn); Mtot = float(d0['Mtot']); u0 = d0['u'].copy()
for c in [float(a) for a in sys.argv[2:]]:
    m = ModelS('D', k=k, x=d0['x'], zeta=0.16, cS=c, gname='wall')
    u, M, dm = fixed_point_S(m, u0.copy(), Mtot)
    gu = np.max(abs(m.grad(u, M)[0][:-1]))
    Pr = LD.Profile(m, u, M, Mtot); ev = H1_min(Pr, c, 'wall')[0]
    D = diagnostics(m, u, M, Mtot)
    print(f"k={k} c={c}: |g_u|={gu:.1e} dM={dm:.1e} p={Pr.p:.4f} R50={D['R50']:.0f} R90={D['R90']:.0f} loi {100*D['eg']:.2f}% minH1={ev[0]:+.5f} next={ev[1]:+.4f}", flush=True)
