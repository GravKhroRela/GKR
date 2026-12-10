"""Q1 robustness: grid resolution, initial state (inherited NFW instead of law), literal BC (u=0 at the moving charge edge),
and the rim force balance (support vs latent pull) at the final state."""
from lib1114 import *
from q2_scan import inventory

def mk(V, K, fac, n=300, init="law", bc="fixed"):
    Mb = Mb_of_V(V); h, rex = inventory(Mb, fac); R = min(rex, h.Rw)
    J = Joint(Mb, h.a, h.Mc_tot, R, R, K=K, n=n, bc=bc)
    if init == "nfw":
        J.Mr = np.minimum(h.Mc(J.r), h.Mc_tot)
    return J, h, R

print("== resolution / initial state (fac=2) ==")
for V, K in [(100, KU), (100, KU / 5), (50, KU)]:
    for n, init in [(300, "law"), (600, "law"), (300, "nfw")]:
        J, h, R = mk(V, K, 2, n, init); J.run(nit=120); d = J.diag()
        print(f"V={V} K/KU={K/KU:.1f} n={n} init={init}: r_edge={d['r_edge']:.1f} bump={d['bump']:.2f} qmax/a0={d['qmax']:.3f} held={d['held']:.2f}", flush=True)

print("== literal BC: u=0 at the moving charge edge (fac=2) ==")
for V, K in [(50, KU), (100, KU), (200, KU), (50, KU / 5), (100, KU / 5), (200, KU / 5)]:
    J, h, R = mk(V, K, 2, bc="edge")
    hist = []
    for it in range(200):
        J.step()
        if it % 40 == 39: hist.append(round(J.R, 1))
    d = J.diag()
    print(f"V={V} K/KU={K/KU:.1f}: R(it=40,80,..)={hist} r_edge={d['r_edge']:.1f} bump={d['bump']:.2f} qmax/a0={d['qmax']:.3f} pol={J.u.max()>0.01}", flush=True)

print("== rim balance at the final state (fac=2, fixed BC) ==")
for V, K in [(100, KU), (100, KU / 5)]:
    J, h, R = mk(V, K, 2); J.run(nit=120)
    r = J.r; lam = J.lam; M = J.Mr
    q = np.zeros_like(r); q[1:] = G * M[1:] / r[1:]**2
    rho = np.zeros_like(r); rho[1:] = np.diff(M) / (4 * np.pi / 3 * np.diff(r**3))
    k = np.where(rho > 0)[0]
    re = J.diag()["r_edge"]
    sel = (r > 0.6 * re) & (r < 1.3 * re)
    print(f"V={V} K/KU={K/KU:.1f} r_edge={re:.1f}")
    for i in np.where(sel)[0][::12]:
        print(f"   r={r[i]:6.1f} lam={lam[i]:.3f} rho={rho[i]:9.3e} q/a0={q[i]/A0:.3f} support lamV'={lam[i]*Vp(q[i]):8.1f} pull sig^2|lam'|={SIGS**2*abs(J.dlam[i]):8.1f} g_b={G*J.Mbar(r[i])/r[i]**2:6.1f} selfgrav={(1-lam[i])**2*q[i]:7.1f}")
