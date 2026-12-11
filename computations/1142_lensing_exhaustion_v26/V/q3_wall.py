"""Q3: independent checks of the author's wall note (analytic relations, numerically)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1142/V")
from lib1142 import *
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre
s = 248.0**2; Pi1 = 2.6e7; g0 = 4 * np.pi * G; B = g0 * Pi1
qs = 2.0; Lc = 750.0; zeta = 0.85; kap = 0.1; ell = np.sqrt(kap); a0 = 3493.0
def U1n(p):
    sp = np.sqrt(1 - p / a0); return p**2 * (4 * (2 + sp) / (3 * (1 + sp)**2) - 0.5)
def dU1(p, h=1e-4): return (U1n(p + h) - U1n(p - h)) / (2 * h)
def ddU1(p, h=1e-3): return (U1n(p + h) - 2 * U1n(p) + U1n(p - h)) / h**2
Vp = lambda p: 2 * p * (1 / np.sqrt(1 - p / a0) - 1)
print("== 0. calU_1 conventions")
for p in (5.0, 50.0, 500.0, 3000.0):
    V_ = lambda x: U1n(x) - x**2 / 2
    dV = (V_(p + 1e-4) - V_(p - 1e-4)) / 2e-4; d2V = (V_(p + 1e-3) - 2 * V_(p) + V_(p - 1e-3)) / 1e-6
    print(f"p={p}: U1'-p={dU1(p)-p:.6g}  V'(article)={Vp(p):.6g} | qV''-V'={p*d2V-dV:.6g}  note: {p**2/(a0*(1-p/a0)**1.5):.6g}  | U1(core)/U1(note)={U1(p)/U1n(p):.6f}")
print("law_q(g) vs root of U1'(q)-q=g:", [(g, float(law_q(g)[0]), brentq(lambda q: dU1(q) - q - g, 1e-6, 0.999 * a0)) for g in (1.0, 30.0, 300.0)])

print("\n== 1. cancellation: d(A eps)/dM at fixed N, R, and A eps - sM on the saturated branch")
def W(d):
    d = abs(d); return np.where(d <= qs, (s / qs) * d**2 / 2, s * (d - qs / 2))
mu0, Dn = 3 * s, 1e-3   # arbitrary (they drop out of the test)
def Aeps(M, N, R):
    A = 4 * np.pi * R**2; n = N / A; q = G * M / R**2
    return A * (mu0 * n + 0.5 * Dn * n**2 + W(q - g0 * n) / g0)
R, M = 300.0, 4e11; N = 0.85 * M; A = 4 * np.pi * R**2
q = G * M / R**2; d = q - g0 * N / A
dM = M * 1e-6; der = (Aeps(M + dM, N, R) - Aeps(M - dM, N, R)) / (2 * dM)
print(f"q={q:.3f} d=q-g0 n={d:.3f} (= (1-zeta) q = {0.15*q:.3f}) q_s={qs}: dAeps/dM = {der:.6g}, s = {s:.6g}, ratio {der/s:.8f}")
lhs = Aeps(M, N, R) - s * M; rhs = (mu0 - s) * N + Dn * N**2 / (2 * A) - s * qs * A / (2 * g0)
print(f"A eps - sM = {lhs:.8e} ; note's formula = {rhs:.8e}")
# unsaturated: d < q_s
M2 = 4e10; q2 = G * M2 / R**2; N2 = 0.85 * M2; d2 = q2 - g0 * N2 / A
der2 = (Aeps(M2 * (1 + 1e-6), N2, R) - Aeps(M2 * (1 - 1e-6), N2, R)) / (2e-6 * M2)
print(f"unsaturated example d={d2:.3f}<q_s: dAeps/dM={der2:.4g} = L_s d = {(s/qs)*d2:.4g}; net pull per unit mass -s+W' = {-s+der2:.4g} (km/s)^2 (= {(-s+der2)/s:.3f} s)")

print("\n== 2. thin-wall balance and K_R: E(R) = int_r0^R 4 pi r^2 H dr + D N^2/(2A) - s q_s A/(2 g0) + T0 A, H=(B+U1(GM/r^2))/g0")
def Ethin(R, M, N, Dn, T0=0.0, r0=100.0):
    vol = quad(lambda r: 4 * np.pi * r**2 * (B + U1n(G * M / r**2)) / g0, r0, R, epsabs=0, epsrel=1e-12)[0]
    A = 4 * np.pi * R**2
    return vol + Dn * N**2 / (2 * A) - s * qs * A / (2 * g0) + T0 * A
M = 4e11; N = zeta * M; Dn = Lc * g0 / zeta**2   # L = D zeta^2 / g0
for R in (200.0, 300.0):
    h = 1e-3 * R; q = G * M / R**2; Hd = B + U1n(q)
    d1 = (Ethin(R + h, M, N, Dn) - Ethin(R - h, M, N, Dn)) / (2 * h)
    print(f"R={R}: dE/dR*g0/(4 pi R) = {d1*g0/(4*np.pi*R):.6g} ; R H_d - s q_s - L q^2 = {R*Hd - s*qs - Lc*q**2:.6g}")
# equilibrium and K_R
Req = brentq(lambda R: R * (B + U1n(G * M / R**2)) - s * qs - Lc * (G * M / R**2)**2, 50, 5000)
h = 1e-2 * Req
d2 = (Ethin(Req + h, M, N, Dn) - 2 * Ethin(Req, M, N, Dn) + Ethin(Req - h, M, N, Dn)) / h**2
q = G * M / Req**2
KR = (s * qs + 5 * Lc * q**2) / Req - 2 * q * dU1(q)
print(f"M={M:.1e}: R_eq={Req:.2f}  E''*g0/(4 pi R) = {d2*g0/(4*np.pi*Req):.6g}  note K_R = {KR:.6g}")

print("\n== 3. shape modes K_j: brute-force second variation of an axisymmetric P_j deformation")
xg, wgt = leggauss(400)
def Eshape(eta, j, R0, M, N, Dn, r0=100.0):
    Y = eval_legendre(j, xg); th = np.arccos(xg)
    Rt = R0 + eta * Y
    # dR/dtheta = eta dP/dtheta = -eta sin(th) P'(x)
    dP = j * (xg * eval_legendre(j, xg) - eval_legendre(j - 1, xg)) / (xg**2 - 1) if j > 0 else 0 * xg
    Rth = -eta * np.sin(th) * dP
    fac = np.sqrt(1 + (Rth / Rt)**2)
    dA = 2 * np.pi * Rt**2 * fac                        # per unit x = cos theta
    A = np.sum(wgt * dA)
    qloc = G * M / Rt**2
    # volume integral: int dOmega int_r0^Rt H r^2 dr  (H = (B+U1)/g0)
    F = lambda R: quad(lambda r: r**2 * (B + U1n(G * M / r**2)) / g0, r0, R, epsabs=0, epsrel=1e-12)[0]
    vol = np.sum(wgt * 2 * np.pi * np.array([F(x) for x in Rt]))
    surf_q = (s / g0) * np.sum(wgt * dA * qloc)          # (s/g0) int q dA  (saturated branch)
    return vol + surf_q + Dn * N**2 / (2 * A) - s * qs * A / (2 * g0)
for j in (1, 2, 3, 6):
    e = 0.02 * Req
    c = (Eshape(e, j, Req, M, N, Dn) - 2 * Eshape(0, j, Req, M, N, Dn) + Eshape(-e, j, Req, M, N, Dn)) / e**2 / 2
    norm = 4 * np.pi / (2 * j + 1)
    Hd = B + U1n(q)
    Kj = 2 * q * (s / Req - dU1(q)) + (j * (j + 1) - 2) * (s * q / Req - Hd / 2)
    print(f"j={j}: numeric 2 g0 c/(R int Y^2) = {2*g0*c/(Req*norm):.6g} ; note K_j = {Kj:.6g}")

print("\n== 4. width of the oriented-square profile: u=(1-t/sqrt(1+t^2))/2, t=(r-R)/w")
t9 = brentq(lambda t: (1 - t / np.sqrt(1 + t * t)) / 2 - 0.9, -10, 10); t1 = brentq(lambda t: (1 - t / np.sqrt(1 + t * t)) / 2 - 0.1, -10, 10)
print(f"t(u=0.9)={t9:.6f}, t(u=0.1)={t1:.6f}, width/w={t1-t9:.6f} (8/3={8/3:.6f})")
# check the profile zeroes the square: du/dr + 4[u(1-u)]^{3/2}/ell * q/sqrt(q^2+qs^2) = 0
w = 1.3; qq = 20.0; tt = np.linspace(-5, 5, 11); u = (1 - tt / np.sqrt(1 + tt**2)) / 2
du = -0.5 * (1 + tt**2)**-1.5 / w
wq = ell * np.sqrt(1 + qs**2 / qq**2)
print("residual of the square on the profile (w = ell sqrt(1+qs^2/q^2)):", np.max(np.abs(-0.5 * (1 + tt**2)**-1.5 / wq + 4 * (u * (1 - u))**1.5 / ell * qq / np.sqrt(qq**2 + qs**2))))
