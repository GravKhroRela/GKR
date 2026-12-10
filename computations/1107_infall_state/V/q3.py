"""Q3: is 'polarised satellite inside a polarised host' a local minimum (trap) under P1,
joint rotor cost U1(|X|), X = lam_s P_s + lam_h P_h, shared rotors (Lam = lam_s + lam_h <= 1),
per-domain stiffness K_u, u_s = 0 at r_J ?

Inside the satellite rho_tot sigma*^2 >> penalty and costs, so Lam = 1: u_h = 1 - u_s
(sin^2(pi u_h/2) = cos^2(pi u_s/2)). Latent heat and penalty are then identical for every
partition and drop out. Reduced functional (2D axisymmetric, ball r < R = r_J, u(R) = 0):
   E[u] = int [ K_u |grad u|^2  +  U1(|X(w)|)/(4 pi G) ] dV ,  w = sin^2(pi u/2)
   (K_u/2 (|grad u_s|^2 + |grad u_h|^2) = K_u |grad u|^2),
   |X|^2 = w^2 q_s^2 + (1-w)^2 q_h^2 + 2 w (1-w) q_s q_h mu ,  mu = cos(angle from far side).
Tests: (a) descent from the polarised state u = 1; (b) factor s on the cost term needed for a
polarised local minimum to exist (trap margin = 1/s; s > 1 means no trap); (c) energy along
the straight path u_t = (1-t) u_pol; (d) Hessian of E at u = 1 interior (plateau), lowest eigenvalue.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1107/V")
import numpy as np
from scipy.optimize import minimize
from scipy.sparse.linalg import eigsh, LinearOperator
from cosmo import G, K_U
FPG = 4 * np.pi * G
A0 = 1.132e-10 * 3.0857e19 / 1e6
VH = 200.0

def U1(p):
    p = np.minimum(np.abs(p), 0.999999 * A0); s = np.sqrt(1 - p / A0)
    return p**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
def dU1(p, e=1e-7):
    return (U1(p + e * A0) - U1(np.maximum(p - e * A0, 0))) / (np.minimum(p, e * A0) + e * A0)

class Ball:
    def __init__(self, qs_fun, qh, R, Nr=90, Nm=18, K=K_U):
        self.R, self.K = R, K
        self.dr = R / Nr; self.r = (np.arange(Nr) + 0.5) * self.dr
        self.dm = 2 / Nm; self.mu = -1 + (np.arange(Nm) + 0.5) * self.dm
        self.Nr, self.Nm = Nr, Nm
        r, mu = np.meshgrid(self.r, self.mu, indexing="ij")
        self.V = 2 * np.pi * r**2 * self.dr * self.dm
        self.qs = qs_fun(r); self.qh = qh; self.cmu = mu
        rf = (np.arange(1, Nr) * self.dr)
        self.wr = (2 * np.pi * rf**2 * self.dm / self.dr)[:, None] * np.ones((1, Nm))   # radial faces
        self.wR = 2 * np.pi * R**2 * self.dm / (self.dr / 2) * np.ones(Nm)              # outer Dirichlet
        mf = -1 + np.arange(1, Nm) * self.dm
        self.wm = (2 * np.pi * self.dr * (1 - mf**2) / self.dm)[None, :] * np.ones((Nr, 1))
        self.s = 1.0
        self.C0 = np.sum(self.V * self.cost(np.zeros_like(r))[0])
    def cost(self, w):
        qs, qh, mu = self.qs, self.qh, self.cmu
        X2 = w**2 * qs**2 + (1 - w)**2 * qh**2 + 2 * w * (1 - w) * qs * qh * mu
        X = np.sqrt(np.maximum(X2, 1e-30))
        dX = (w * qs**2 - (1 - w) * qh**2 + (1 - 2 * w) * qs * qh * mu) / X
        return U1(X) / FPG, dU1(X) * dX / FPG
    def energy(self, x):
        u = x.reshape(self.Nr, self.Nm)
        w = np.sin(np.pi * u / 2)**2; dw = np.pi / 2 * np.sin(np.pi * u)
        c, cw = self.cost(w)
        dur = np.diff(u, axis=0); dum = np.diff(u, axis=1)
        Eg = self.K * (np.sum(self.wr * dur**2) + np.sum(self.wR * u[-1]**2) + np.sum(self.wm * dum**2))
        Ec = self.s * np.sum(self.V * c) - self.s * self.C0
        g = np.zeros_like(u)
        g[:-1] -= 2 * self.K * self.wr * dur; g[1:] += 2 * self.K * self.wr * dur
        g[-1] += 2 * self.K * self.wR * u[-1]
        g[:, :-1] -= 2 * self.K * self.wm * dum; g[:, 1:] += 2 * self.K * self.wm * dum
        g += self.s * self.V * cw * dw
        return Eg + Ec, g.ravel()
    def minimise(self, u0, maxiter=30000):
        res = minimize(self.energy, u0.ravel(), jac=True, method="L-BFGS-B",
                       bounds=[(0, 1)] * u0.size, options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-14))
        return res.fun, res.x.reshape(self.Nr, self.Nm)
    def wmean(self, u):
        return np.sum(self.V * np.sin(np.pi * u / 2)**2) / np.sum(self.V)
    def Egrad_scale(self):
        return self.K * self.R    # order of gradient energy of a unit step over R

def iso(V, rc, Mb=0.0, ab=1.0):
    return lambda r: np.maximum(V**2 * r / (r**2 + rc**2) - G * Mb / (r + ab)**2, 0.0)

def trap_factor(b, u_pol):
    """smallest s (cost multiplied by s) for which descent from u_pol stays polarised (wmean>0.5)."""
    def pol(s):
        b.s = s; f, u = b.minimise(u_pol); b.s = 1.0; return b.wmean(u) > 0.5
    lo, hi = 1.0, 1.0
    if pol(1.0): return 1.0
    while not pol(hi):
        lo = hi; hi *= 10
        if hi > 1e9: return np.inf
    while hi / lo > 1.05:
        m = np.sqrt(lo * hi)
        if pol(m): hi = m
        else: lo = m
    return np.sqrt(lo * hi)

def plateau_hessian(b):
    """Hessian of E at the plateau u = 1 (interior) projected: H = 2K L + s V C_w(1) * d2w/du2,
    d2w/du2 = (pi^2/2) cos(pi u) = -pi^2/2 at u=1. Lowest eigenvalue / (2K x mean diag)."""
    u = np.ones((b.Nr, b.Nm)); w = np.ones_like(u)
    _, cw = b.cost(w)
    pot = (b.V * cw * (-np.pi**2 / 2)).ravel()
    def mv(x):
        X = x.reshape(b.Nr, b.Nm)
        y = np.zeros_like(X)
        dr = np.diff(X, axis=0); dm = np.diff(X, axis=1)
        y[:-1] -= 2 * b.K * b.wr * dr; y[1:] += 2 * b.K * b.wr * dr
        y[-1] += 2 * b.K * b.wR * X[-1]
        y[:, :-1] -= 2 * b.K * b.wm * dm; y[:, 1:] += 2 * b.K * b.wm * dm
        return y.ravel() + pot * x
    n = b.Nr * b.Nm
    Mv = b.V.ravel()
    op = LinearOperator((n, n), matvec=mv, dtype=float)
    Minv = LinearOperator((n, n), matvec=lambda x: x / Mv, dtype=float)
    lam = eigsh(op, k=1, M=LinearOperator((n, n), matvec=lambda x: Mv * x, dtype=float),
                Minv=Minv, sigma=None, which="SA", return_eigenvectors=False)[0]
    return lam

def run(name, V, rc, D, Mb=0.0, ab=1.0, qh_mode="a", Rfac=1.0, Nr=90, Nm=18):
    qh = VH**2 / D - (G * 6e10 / D**2 if qh_mode == "b" else 0.0)
    R = Rfac * D * V / (np.sqrt(2) * VH)
    b = Ball(iso(V, rc, Mb, ab), qh, R, Nr, Nm)
    u_pol = np.ones((b.Nr, b.Nm))
    E_pol, _ = b.energy(u_pol.ravel())
    f, u = b.minimise(u_pol)
    # straight path
    ts = np.linspace(0, 1, 11)
    Ep = np.array([b.energy(((1 - t) * u_pol).ravel())[0] for t in ts])
    mono = np.all(np.diff(Ep) < 0)
    s = trap_factor(b, u_pol)
    sc = b.Egrad_scale()
    return dict(name=name, R=R, E_pol=E_pol / sc, E_end=f / sc, wend=b.wmean(u), umax=u.max(),
                mono=mono, Ep=Ep / sc, s=s, b=b)

if __name__ == "__main__":
    import csv
    rows = [r for r in csv.DictReader(l for l in open("/home/claude/depot_gkr/data/astro/dsph_847.csv") if not l.startswith("#"))]
    print("# energies in units K_u R (relative to dust u=0). s_trap = factor on the rotor-cost term needed"
          "\n# for a polarised state to survive descent (equivalently K_u -> K_u/s_trap). s_trap > 1: no trap.")
    print(f"# {'name':9s} {'D':>6s} {'V_s':>5s} {'R=r_J':>6s} {'E(pol)':>8s} {'E(end)':>9s} {'<w>end':>7s} {'umax':>6s} {'path mono':>9s} {'s_trap':>8s}")
    for rr in rows:
        V = np.sqrt(3) * float(rr["sig"]); rc = float(rr["rh_sph"]) / 1e3
        for D, tag in ((float(rr["dGC"]), "now"), (float(rr["rperi"]), "peri")):
            o = run(rr["nom"], V, rc, D)
            print(f"  {rr['nom']:9s} {D:6.1f} {V:5.1f} {o['R']:6.2f} {o['E_pol']:8.3f} {o['E_end']:9.2e} {o['wend']:7.1e} {o['umax']:6.3f} {str(o['mono']):>9s} {o['s']:8.1f}  ({tag})")
    for D in (50.0, 100.0, 300.0):
        for rc in (1.0, 3.0):
            o = run("LMC", 92.0, rc, D, Mb=3.3e9, ab=1.5)
            print(f"  LMC rc={rc:.0f}   {D:6.1f} {92.0:5.1f} {o['R']:6.2f} {o['E_pol']:8.3f} {o['E_end']:9.2e} {o['wend']:7.1e} {o['umax']:6.3f} {str(o['mono']):>9s} {o['s']:8.1f}")
    # variants: host baryons removed (q_h smaller), satellite domain 2 r_J, resolution
    print("# variants (Draco, Fornax, LMC rc=1 D=50)")
    for args, lab in (((("Draco", np.sqrt(3) * 9.55, 0.221, 76.0)), "Draco"),
                      ((("Fornax", np.sqrt(3) * 11.4, 0.71, 147.0)), "Fornax")):
        for kw in (dict(qh_mode="b"), dict(Rfac=2.0), dict(Nr=140, Nm=28)):
            o = run(*args, **kw)
            print(f"  {lab:7s} {kw}: s_trap={o['s']:.1f}  E(pol)={o['E_pol']:.3f}  <w>end={o['wend']:.1e}")
    for kw in (dict(qh_mode="b"), dict(Rfac=2.0), dict(Nr=140, Nm=28)):
        o = run("LMC", 92.0, 1.0, 50.0, Mb=3.3e9, ab=1.5, **kw)
        print(f"  LMC     {kw}: s_trap={o['s']:.1f}  E(pol)={o['E_pol']:.3f}  <w>end={o['wend']:.1e}")
    o = run("Draco", np.sqrt(3) * 9.55, 0.221, 76.0)
    print("# Draco straight path E(t)/(K_u R), t=0..1:", np.array2string(o["Ep"], precision=3))
    o = run("LMC", 92.0, 1.0, 50.0, Mb=3.3e9, ab=1.5)
    print("# LMC   straight path E(t)/(K_u R), t=0..1:", np.array2string(o["Ep"], precision=3))
