"""1121 V -- SPARC loading and gas surface density reconstruction.
Data read with numpy only (python3 -I safe: nothing executed from the data).
Gas method A (default): non-negative, smoothness-regularised inversion of the thin-disc relation
   V_gas|V_gas|(R) = R * g_R[Sigma_gas]   (razor-thin kernel, elliptic integrals),
   Sigma_gas = sum_k c_k B_k(R), c_k >= 0, hat functions on [0, R_max] + exponential tail beyond.
Gas method B: 1.33 M_HI exponential with Sigma_HI(R_HI) = 1 Msun/pc^2 (1120 V), no central hole.
"""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
import numpy as np, glob, os
from scipy.special import ellipk
from scipy.optimize import nnls, brentq
from v1121_core import G, PC2, A0
D = "/home/claude/depot_gkr/data/sparc/"

def read_table():
    lines = open(D + "SPARC_Lelli2016c.mrt").read().splitlines()
    start = max(i for i, l in enumerate(lines) if l.startswith("-----")) + 1
    tab = {}
    for l in lines[start:]:
        p = l.split()
        if len(p) < 18: continue
        tab[p[0]] = dict(T=int(p[1]), D=float(p[2]), eD=float(p[3]), fD=int(p[4]), Inc=float(p[5]), eInc=float(p[6]),
                         L=float(p[7]), Rd=float(p[11]), SB0=float(p[12]), MHI=float(p[13]), RHI=float(p[14]),
                         Vf=float(p[15]), Q=int(p[17]))
    return tab

# ---------------- dimensionless thin-disc kernel on [0, XMAX] (unit = R_max of galaxy)
XMAX, NF = 3.0, 3000
_ae = np.linspace(0, XMAX, NF + 1); _ac = 0.5 * (_ae[1:] + _ae[:-1]); _da = XMAX / NF
_Re = _ae.copy()                                      # potential evaluated at cell edges (staggered)
def _kernel():
    R = _Re[:, None]; a = _ac[None, :]
    m = 4 * a * R / (R + a) ** 2
    return -4 * a * ellipk(np.minimum(m, 1 - 1e-16)) / (R + a) * _da   # Phi = G L * (K @ Sigma)
_K = _kernel()
def vc2_thin(sig_fn, L, Reval):
    """V^2 (km/s)^2 at radii Reval (kpc) for Sigma(R) [Msun/pc^2] = sig_fn(R kpc), disc scaled by L (kpc)."""
    S = sig_fn(_ac * L) * PC2
    Phi = G * L * (_K @ S)
    gR = np.gradient(Phi, _Re * L)                     # dPhi/dR = inward acceleration magnitude
    return np.interp(Reval, _Re * L, gR * _Re * L)

def basis(L, nn):
    nodes = np.linspace(0, 1, nn)                      # in units of R_max
    h = nodes[1] - nodes[0]
    def B(k):
        def f(R):
            x = R / L
            v = np.clip(1 - np.abs(x - nodes[k]) / h, 0, None)
            if k == nn - 1:
                v = np.where(x > 1, np.exp(-(x - 1) / 0.25), v)
            return v
        return f
    return nodes, [B(k) for k in range(nn)]

def invert_gas(R, Vg, lam=1e-2, nn=None):
    """NNLS with 2nd-difference penalty. Returns Sigma_gas(R) function and diagnostics."""
    L = R.max()
    nn = nn or int(np.clip(len(R), 6, 20))
    nodes, Bs = basis(L, nn)
    M = np.array([vc2_thin(b, L, R) for b in Bs]).T        # (ndata, nn): V^2 per unit Sigma (1 Msun/pc2)
    y = Vg * np.abs(Vg)
    s = np.max(np.abs(y)) + 1e-9
    Dm = np.diff(np.eye(nn), 2, axis=0)
    colscale = np.max(np.abs(M), axis=0) + 1e-12
    A = np.vstack([M / colscale / s, np.sqrt(lam) * Dm / colscale])
    b = np.concatenate([y / s, np.zeros(nn - 2)])
    c, _ = nnls(A, b)
    c = c / colscale
    def sig(Rq):
        return sum(ci * Bi(np.asarray(Rq, float)) for ci, Bi in zip(c, Bs))
    fit = M @ c
    rms = np.sqrt(np.mean((fit - y) ** 2)) / s
    return sig, rms, M, c

def gas_expo(R, MHI, RHI):
    if MHI <= 0 or RHI <= 0: return 0 * R
    M = MHI * 1e9
    f = lambda Rg: M / (2 * np.pi * (Rg * 1e3) ** 2) * np.exp(-RHI / Rg) - 1.0
    try: Rg = brentq(f, 0.05 * RHI, 5 * RHI)
    except ValueError: Rg = RHI / 3
    return 1.33 * M / (2 * np.pi * (Rg * 1e3) ** 2) * np.exp(-R / Rg)

def load(Qmax=2, incmin=30.0, lam=1e-2):
    tab = read_table()
    gals = []
    for f in sorted(glob.glob(D + "rotmod/*_rotmod.dat")):
        nm = os.path.basename(f).replace("_rotmod.dat", "")
        t = tab.get(nm)
        if t is None or t["Q"] > Qmax or t["Inc"] < incmin: continue
        d = np.atleast_2d(np.loadtxt(f))
        if len(d) < 5: continue
        o = np.argsort(d[:, 0]); d = d[o]
        R, Vo, eV, Vg, Vd, Vb, SBd, SBb = d.T[:8]
        sigA, rmsA, _, _ = invert_gas(R, Vg, lam=lam)
        gals.append(dict(name=nm, **t, R=R, Vo=Vo, eV=eV, Vg=Vg, Vd=Vd, Vb=Vb, SBd=SBd, SBb=SBb,
                         SgA=np.maximum(sigA(R), 0), gas_rms=rmsA, SgB=gas_expo(R, t["MHI"], t["RHI"]),
                         hasB=bool(np.any(Vb > 0))))
    return gals
