"""Q2-alt (total field), Q3 tidal residual, Q4 central galaxy crossing radius, Q5 Coma UDG numbers."""
import numpy as np
from scipy.optimize import brentq
from common import *
import q2

# ---------- Q2 alternative: cost read on the TOTAL charge field (rejected reading) ----------
def lowest_eig_tot(V, rc, Rout, rho_ext, qext, pen_fac, N=4000):
    x = np.linspace(np.log(1e-3 * rc), np.log(Rout), N); dx = x[1] - x[0]; r = np.exp(x)
    rho = V**2 / (4 * np.pi * G * (r**2 + rc**2))
    qs = G * q2.Ms(r, V, rc) / r**2
    q = np.sqrt(qs**2 + qext**2)          # angle average of |q_s + q_ext|^2
    D = U1(q) / (4 * np.pi * G) - (rho + rho_ext) * SIG**2 + pen_fac * RHOBAR_C * SIG**2
    D = np.where(np.isfinite(D), D, 1e25)
    rh = np.exp(0.5 * (x[1:] + x[:-1])); k = KU / 2 * rh / dx; n = N - 1
    diag = np.zeros(n); diag += k[:n]; diag[1:] += k[:n - 1]; off = -k[:n - 1]
    diag += (np.pi**2 / 4) * D[:n] * r[:n]**3 * dx
    d = diag[0]; nneg = 0
    for i in range(1, n):
        if d < 0: nneg += 1
        d = diag[i] - off[i - 1]**2 / d
    if d < 0: nneg += 1
    return -1.0 if nneg else 1.0

print("=== Q2-alt: V_min if the member's cost read the TOTAL charge field ===")
for M in [1e14, 1e15]:
    n = NFW(M)
    for Rf in [0.2, 0.5, 1.0]:
        R = Rf * n.R200; qext = FC * n.g(R); rho_ext = FC * n.rho(R)
        for rc in [1.0, 3.0]:
            if qext >= A0:
                print(f"M200={M:.0e} R={Rf} rc={rc}: q_ext/a0={qext/A0:.2f} >= 1 -> never polarisable"); continue
            def f(V):
                rj = q2.jacobi(V, rc, n, R)[0]
                if rj <= 1e-2 * rc: return 1.0
                return lowest_eig_tot(V, rc, rj, rho_ext, qext, 12.6)
            Vs = np.logspace(0.5, np.log10(3000), 50); vals = [f(V) for V in Vs]
            idx = [i for i in range(len(Vs) - 1) if vals[i] > 0 and vals[i + 1] < 0]
            Vm = q2.bisect(f, Vs[idx[0]], Vs[idx[0] + 1]) if idx else np.inf
            print(f"M200={M:.0e} R={Rf} rc={rc}: q_ext/a0={qext/A0:.3f}  V_min(total field)={Vm:.1f} km/s")

# ---------- Q3: tidal residual at R_e = 3 kpc, member at 0.5 R200 of 1e15 ----------
print("\n=== Q3: tidal field ===")
n = NFW(1e15); R = 0.5 * n.R200
Om2 = G * n.M(R) / R**3; gam = 4 * np.pi * R**3 * n.rho(R) / n.M(R)
gext = n.g(R); gext_c = FC * gext
Re = 3.0
t_rad = (2 - gam) * Om2 * Re; t_tan = Om2 * Re
print(f"R={R:.0f} kpc  g_ext(total)={gext:.0f} = {gext/A0:.3f} a0 ; charge part {gext_c/A0:.3f} a0 ; Omega^2={Om2:.3f} (km/s/kpc)^2 ; gamma={gam:.2f}")
print(f"tidal accel at Re=3 kpc: radial {t_rad:.2f}, transverse {-t_tan:.2f} (km/s)^2/kpc = {t_rad/A0:.2e} a0 ; ratio to g_ext {t_rad/gext:.2e}")
for sig in [20, 30, 40]:
    Vc = np.sqrt(2) * sig   # isothermal tracer: V = sqrt2 sigma
    gint = Vc**2 / Re
    print(f"  sigma={sig}: internal field V^2/Re={gint:.0f} -> tidal/internal = {t_rad/gint:.3%}")
for Mb in [1e8, 1e9]:
    gN = G * Mb / Re**2; gl = np.sqrt(A0 * gN) + gN
    print(f"  Mb={Mb:.0e}: g_N(Re)={gN:.1f}, law g~{gl:.0f} -> tidal/g = {t_rad/gl:.3%}")

# ---------- Q4: central galaxy ----------
def moster13(M):
    N, M1, b, g = 0.0351, 10**11.590, 1.376, 0.608
    return M * 2 * N / ((M / M1)**(-b) + (M / M1)**g)
def Re_shen(Ms):   # Shen et al. 2003 early types: R_e[kpc] = 10^(0.56 log M* - 5.54)
    return 10**(0.56 * np.log10(Ms) - 5.54)
print("\n=== Q4: radius where cluster CHARGE field = central galaxy baryonic field (Hernquist, a=Re/1.815) ===")
print("M200      M*(Moster13)  Re    q_cl(0)/a0  r_x[kpc]  r_x/Re  r_x(total host field incl. gas)  r(q_cl=a0)")
res = []
for M in [1e13, 3e13, 1e14, 1e15]:
    n = NFW(M); Ms = moster13(M); Re = Re_shen(Ms); a = Re / 1.815
    gb = lambda r: G * Ms / (r + a)**2
    f = lambda r: FC * n.g(r) - gb(r)
    rx = brentq(f, 1e-3, n.R200)
    f2 = lambda r: n.g(r) - gb(r)
    rx2 = brentq(f2, 1e-3, n.R200)
    q0 = FC * 2 * np.pi * G * n.rhos * n.rs
    ra0 = brentq(lambda r: FC * n.g(r) - A0, 1e-4, n.R200) if q0 > A0 else 0.0
    print(f"{M:.0e}  {Ms:.3e}  {Re:5.1f}  {q0/A0:6.3f}   {rx:7.1f}  {rx/Re:5.2f}   {rx2:7.1f}   {ra0:6.1f}")
    res.append((M, Ms, Re, rx))
# variant: Behroozi-like steeper high-mass slope M* ∝ M^0.3 normalised to 1e11 at 1e13
print("variant SMHM: M* = 1e11 (M/1e13)^0.3 ; Re from Shen")
for M in [1e13, 3e13, 1e14, 1e15]:
    n = NFW(M); Ms = 1e11 * (M / 1e13)**0.3; Re = Re_shen(Ms); a = Re / 1.815
    rx = brentq(lambda r: FC * n.g(r) - G * Ms / (r + a)**2, 1e-3, n.R200)
    print(f"{M:.0e}  {Ms:.3e}  Re={Re:5.1f}  r_x={rx:6.1f} kpc  r_x/Re={rx/Re:.2f}")
print("variant: fixed Re = 5 kpc (Moster M*)")
for M in [1e13, 3e13, 1e14, 1e15]:
    n = NFW(M); Ms = moster13(M); a = 5 / 1.815
    rx = brentq(lambda r: FC * n.g(r) - G * Ms / (r + a)**2, 1e-3, n.R200)
    print(f"{M:.0e}  r_x={rx:6.1f} kpc")

# ---------- Q5: Coma ----------
print("\n=== Q5: Coma UDGs ===")
for Mb in [1e8, 3e8, 1e9]:
    Vf = (G * Mb * A0)**0.25; s = Vf / np.sqrt(2)
    print(f"  Mb={Mb:.0e}: isolated-law V_f={Vf:.1f}, sigma_iso=V_f/sqrt2={s:.1f} km/s; "
          f"Newtonian baryons only at Re=3: sigma~sqrt(G Mb/(3 Re))={np.sqrt(G*Mb/(3*3)):.1f}")
for M in [1e15, 2e15]:
    n = NFW(M)
    for Rkpc in [300, 700, 1500, 2500]:
        R = Rkpc
        print(f"  Coma M200={M:.0e} R200={n.R200:.0f}: r={Rkpc} kpc ({Rkpc/n.R200:.2f} R200) g_ext={n.g(R)/A0:.3f} a0, "
              f"charge part {FC*n.g(R)/A0:.3f} a0, rho_cl={FC*n.rho(R):.2e}")
    for Rkpc in [300, 700, 1500]:
        for rc in [1.0, 3.0]:
            Rf = Rkpc / n.R200
            V, rj, _ = q2.vmin_member(n, Rf, rc)
            print(f"    V_min(M200={M:.0e}, r={Rkpc} kpc, rc={rc}) = {V:.1f} km/s (sigma=V/sqrt2={V/np.sqrt(2):.1f}), r_J={rj:.1f} kpc")
