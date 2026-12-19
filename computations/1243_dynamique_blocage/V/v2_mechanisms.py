"""Q2 - candidate microscopic mechanisms of blocking: what stiffness for the activity does each produce?

(a) clock locking: integrate out the clock tilt with the penalty read through the smoothing W (range ell_Psi).
    Stiffness induced for lambda?  (exact local relaxation K = K0/(1+lambda) when ell_Psi -> 0)
(c) saturation: effective 'blocked' fraction of an active rotor bundle in a field y: 1 - F1''(y).
(d) charge-mediated (phonon) stiffness: integrate out the charge displacement driven by the latent-heat
    force sigma*^2 rho grad(lambda): sign and size; Schur-complement lemma on random matrices.
(e) occupation vs amplitude: Hardy barrier with K_lambda (grad lambda)^2 vs K_u (grad u)^2.
"""
import numpy as np
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1243/V")
from lib1243 import *

out = []
p = out.append
rng = np.random.default_rng(7)

# ---------------------------------------------------------------- (a) clock
p("== (a) clock: stiffness induced by the expansion penalty through the smoothing W ==")
p("energy (units Pi0 = (P/2) lkh K0^2): e = K^2 + lambda (W K)^2, K = K0 - xi'' (zero-mean perturbation), W = (1 - l^2 d^2)^-1")


def clock_energy(lam, l, dx):
    n = lam.size
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    Wk = 1.0 / (1.0 + (l * k)**2)
    # matrix of W in real space (periodic)
    I = np.eye(n)
    W = np.real(np.fft.ifft(np.fft.fft(I, axis=0) * Wk[:, None], axis=0))
    M = I + W.T @ np.diag(lam) @ W
    one = np.ones(n)
    # minimise K^T M K dx subject to mean(K) = 1 (K0 = 1)
    x = np.linalg.solve(M, one)
    Kopt = x / x.mean()
    return (Kopt @ M @ Kopt) * dx, Kopt


L, n = 400.0, 800
dx = L / n
xs = (np.arange(n) + 0.5) * dx
p(" wall width w   l=ell_Psi   E(l)-E(0)      fit c1 in  dE = c1 * l^2 * int (lambda')^2 dx   [units: Pi0, lengths in units of l=1]")
c1s = []
for w in (4.0, 8.0, 16.0):
    lam = 0.5 * (np.tanh((xs - L / 4) / w) - np.tanh((xs - 3 * L / 4) / w))
    lam = np.clip(lam, 0, 1)
    E0, K0opt = clock_energy(lam, 1e-9, dx)
    E1, K1opt = clock_energy(lam, 1.0, dx)
    grad2 = np.sum(np.gradient(lam, dx)**2) * dx
    p(f"   {w:5.1f}       1.0        {E1-E0:+.4e}    c1 = {(E1-E0)/grad2:+.4f}")
    c1s.append((E1 - E0) / grad2)
# local check: K(1+lambda) = const when l -> 0
E0, K0opt = clock_energy(0.5 * (1 + np.tanh((xs - L / 2) / 5.0)), 1e-9, dx)
lam = 0.5 * (1 + np.tanh((xs - L / 2) / 5.0))
p(f"   l -> 0: max |K (1+lambda) / mean - 1| = {np.max(np.abs(K0opt*(1+lam)/np.mean(K0opt*(1+lam))-1)):.2e}  (exact local relaxation)")
c1 = c1s[-1]
p(f"=> clock-induced stiffness K_lambda ~ {c1:+.2f} Pi0 ell_Psi^2 (positive, regular at the poles); in the u-normalisation")
p(f"   K_eff = 2 pi^2 lambda(1-lambda) K_lambda <= {2*np.pi**2*0.25*c1*Pi0()*ELL_PSI**2/KU:.2e} K_u  (ell_Psi = 0.5 pc)")
p(f"   with the clock's own stiffness P*lkh (no smoothing cut-off) one would get ell_clock = {np.sqrt(P_PL*LKH/Pi0())/MPC:.0f} Mpc")

# ---------------------------------------------------------------- (c) saturation
p("\n== (c) saturation: incremental response of an active bundle, F1''(y) = 1 + G~''(y) ==")
p("   'effective blocked fraction' = F1''(y) (curvature 1 = Newtonian = blocked-like); effective activity = 1 - F1''")
h = 1e-5
for y in (0.0, 0.01, 0.05, 0.1, 1/3, 1.0, 3.0, 10.0):
    r = np.sqrt(1 + 9 * y**2)
    F2 = 1 + 6 * y - r - 9 * y**2 / r          # exact: G~'' = 6y - sqrt(1+9y^2) - 9y^2/sqrt(1+9y^2)
    p(f"   y = {y:6.3f}: F1'' = {F2:.4f}  -> effective activity {1-F2:.4f}")
p("   => saturation 'blocks' strong fields (cluster cores) but leaves the zero-field background fully active:")
p("      it cannot be the blocking of the background (wrong side) [D]")

# ---------------------------------------------------------------- (d) phonon
p("\n== (d) charge-mediated stiffness (latent-heat force on the charge, restoring omega0^2 + c_s^2 k^2) ==")
# Schur lemma on random matrices
worst = -np.inf
for t in range(2000):
    m = rng.integers(2, 12)
    A = rng.normal(size=(m, m)); A = A @ A.T + 0.01 * np.eye(m)
    s = rng.normal(size=m)
    worst = max(worst, -0.5 * s @ np.linalg.solve(A, s))
p(f"   Schur lemma: min_phi [phi.A.phi/2 - phi.s] = -s.A^-1.s/2 <= 0 ; max over 2000 random draws = {worst:.3e}")
# 1D numeric: energy of a wall profile, mediated term vs analytic long-wave formula
n, L = 16384, 3000.0
dx = L / n
xs = (np.arange(n) + 0.5) * dx
k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
rho, sig, w0, cs = 1.0, 1.0, 1.0, 0.3
for w in (3.0, 10.0, 30.0):
    lam = 0.5 * (1 + np.tanh((xs - L / 3) / w)) * 0.5 * (1 - np.tanh((xs - 2 * L / 3) / w))
    lk = np.fft.fft(lam) * dx
    Emed = -0.5 * rho * sig**4 * np.sum(k**2 * np.abs(lk)**2 / (w0**2 + cs**2 * k**2)) / L
    Elw = -0.5 * rho * sig**4 / w0**2 * np.sum(np.gradient(lam, dx)**2) * dx
    p(f"   wall width {w:5.1f} (units c_s/omega0 = {cs/w0}): mediated {Emed:+.5e}, long-wave -rho sig^4 int lam'^2/(2 omega0^2) {Elw:+.5e}, ratio {Emed/Elw:.4f}")
p("   => K_lambda = -rho sigma*^4/(2 omega0^2) = -sigma*^4/(8 pi G V'') ; in u: K_eff/K_u = -pi^2 N lambda(1-lambda)/V''")
for q in (0.002, 0.01, 0.046, 0.1, 0.16, 0.5):
    Vpp = Vpp_reduced(q)
    p(f"   charge field q = {q:5.3f} a0: V'' = {Vpp:.4f} ; K_eff/K_u at lambda=1/2 = {-np.pi**2*N_sort()*0.25/Vpp:+.1f}")
p(f"   zero field: V''(0) = {Vpp_reduced(1e-4):.2e} (criticality) -> mediated term limited only by cohesion c_s^2 k^2")
p("   scale: |K| ~ sigma*^4/(4 pi G) = N K_u = 11 K_u : right order, WRONG SIGN, and zero at the poles (lambda(1-lambda))")

# ---------------------------------------------------------------- (e) occupation vs amplitude
p("\n== (e) occupation vs amplitude near the pole lambda = 0 ==")
p("   K_u/2 (grad u)^2 = (2 K_u/pi^2) (grad sqrt(lambda))^2 / (1 - lambda) : stiffness of the AMPLITUDE psi = sqrt(lambda)")
for lam0 in (1e-1, 1e-2, 1e-3, 1e-4):
    u0 = 2 / np.pi * np.arcsin(np.sqrt(lam0))
    du = 1e-7
    dl = np.sin(np.pi * (u0 + du) / 2)**2 - lam0
    K_lam_equiv = 0.5 * (du / dl)**2       # coefficient of (grad lambda)^2 equivalent to (1/2)(grad u)^2
    p(f"   lambda = {lam0:.0e}: (1/2)(du)^2 = C (dlambda)^2 with C = {K_lam_equiv:.4g} ; 1/(2 pi^2 lambda(1-lambda)) = {1/(2*np.pi**2*lam0*(1-lam0)):.4g}")
p("   => in lambda-language the v27 stiffness diverges as 1/lambda at the pole; any stiffness regular in lambda")
p("      (cohesion ~ lambda q^2, clock ~ Pi0 ell_Psi^2, phonon ~ -lambda(1-lambda)) gives E(eps*phi) = eps*int(g phi) + O(eps^2):")
p("      lambda = 0 is unstable wherever the selection gain g < 0, at any size: no Hardy threshold, V_inf -> 0 [D]")

open("/home/claude/gkr/dossier_1243/V/v2_mechanisms_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))

# ---------------------------------------------------------------- (a') microscopic locking frustration
from scipy.optimize import minimize_scalar
out2 = []
q = out2.append
q("\n== (a') two neighbouring rotors whose clock normals differ by theta = K d (expansion), cohesion J|S_i - S_j|^2/2 ==")
q("   rotor of layer Delta tilted by phi from its own normal costs Delta^2 (1 - cos phi) (on-site energy at zero field)")
Dl = 0.2
for J in (0.1, 1.0, 10.0):
    for th in (1e-3, 1e-2):
        Ebb = 0.5 * J * Dl**2 * 2 * (1 - np.cos(th))                          # both blocked (locked to their normals)
        f = lambda ph: 2 * Dl**2 * (1 - np.cos(ph)) + 0.5 * J * Dl**2 * 2 * (1 - np.cos(th - 2 * ph))
        Eaa = minimize_scalar(f, bounds=(0, th), method="bounded", options={"xatol": 1e-14}).fun
        g = lambda ph: Dl**2 * (1 - np.cos(ph)) + 0.5 * J * Dl**2 * 2 * (1 - np.cos(th - ph))
        Eab = minimize_scalar(g, bounds=(0, th), method="bounded", options={"xatol": 1e-14}).fun   # one active, one locked
        q(f"   J={J:5.1f} theta={th:.0e}: E_BB/(Delta theta)^2 = {Ebb/(Dl*th)**2:.4f} ; E_AA = {Eaa/(Dl*th)**2:.4f} "
          f"(analytic J/(2(1+2J)) = {J/(2*(1+2*J)):.4f}) ; E_AB = {Eab/(Dl*th)**2:.4f} (J/(2(1+J)) = {J/(2*(1+J)):.4f})")
for J in (0.1, 1.0, 10.0):
    q(f"   interface cost per bond E_AB - (E_AA+E_BB)/2 = {J/(2*(1+J)) - 0.5*(J/(2*(1+2*J)) + J/2):+.4f} (Delta K d)^2 for J={J} (negative: interfaces favoured)")
q("   -> with cohesion on all rotors, activity LOWERS the expansion frustration (wrong sign for a penalty);")
q("      with cohesion only between active rotors (v27: cohesion ~ lambda), active pairs pay J/(2(1+2J)) (Delta K d)^2 > 0:")
q("      a penalty ~ lambda K^2 of the right form, but its size is kappa eps_L <Delta^2> K^2 ~ 1e-10 Pi0 (see report),")
q("      and per bond it is a lambda_i lambda_j term: its gradient part is negative, of order Pi0-scale x d^2.")
kap_pen = KAPPA * EPS_L * (1 / 27) * 1.5 * (H0 / C)**2
q(f"   size with the v27 cohesion: (kappa/2) eps_L <Delta^2> K_ij K^ij = {kap_pen:.3g} J/m^3 = {kap_pen/Pi0():.2e} Pi0")
open("/home/claude/gkr/dossier_1243/V/v2_mechanisms_out.txt", "a").write("\n".join(out2) + "\n")
print("\n".join(out2))
