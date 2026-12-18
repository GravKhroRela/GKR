#!/usr/bin/env python3
"""V_1204 / script 3: Q2 and Q3.
Static energy functional (derived in V_1204.md, sign of the alpha term from L = +alpha a^2/16piG):
   E = (1/8piG) int[ 2 grad phi.grad psi - |grad psi|^2 - (alpha/2)|grad phi|^2 ]
       + int[ rho_b phi + rho_c (a phi + b psi) ]
Numerics: 3D FFT box, the 2x2 field equations are solved mode by mode with numpy.linalg.solve
(no closed form used), energies evaluated from the functional itself, then normalised to the
Newtonian functional with the *measured* G_N.
Closed forms to compare (derived by hand):
   G_N = G/(1 - alpha/2);  I = a + b;  S = (a+b)^2 - (1 - alpha/2) b^2
   phi_c = (a+b) phi_N[rho_c];  psi_c = (a + alpha b/2) phi_N[rho_c]  (phi_N with G_N)
"""
import numpy as np
G = 1.0
n = 96; Lb = 40.0
xs = np.linspace(-Lb / 2, Lb / 2, n, endpoint=False); dx = xs[1] - xs[0]; V = dx ** 3
X, Y, Z = np.meshgrid(xs, xs, xs, indexing='ij')
k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij'); K2 = KX ** 2 + KY ** 2 + KZ ** 2
def blob(c, s):
    u = np.exp(-((X - c[0]) ** 2 + (Y - c[1]) ** 2 + (Z - c[2]) ** 2) / (2 * s ** 2))
    return u - u.mean()
rho_b = blob((-4, 0, 0), 1.0)
rho_c = blob((4, 1, 0), 1.6) * (1 + 0.3 * np.tanh(Y))
rho_c -= rho_c.mean()

def gsq(u, v):
    Uh, Vh = np.fft.fftn(u), np.fft.fftn(v)
    return sum(np.real(np.fft.ifftn(1j * q * Uh)) * np.real(np.fft.ifftn(1j * q * Vh)) for q in (KX, KY, KZ))

def solve_fields(J1, J2, alpha):
    """E = (k^2/8piG) x^T M x + J.x ;  dE/dx = 0 -> (2k^2/8piG) M x = -J"""
    M = np.array([[-alpha / 2, 1.0], [1.0, -1.0]])
    J1h, J2h = np.fft.fftn(J1), np.fft.fftn(J2)
    phih = np.zeros_like(J1h); psih = np.zeros_like(J1h)
    m = K2 > 0
    A = 2 * K2[m] / (8 * np.pi * G)
    rhs = -np.stack([J1h[m], J2h[m]]) / A
    sol = np.linalg.solve(M, rhs)
    phih[m], psih[m] = sol[0], sol[1]
    return np.real(np.fft.ifftn(phih)), np.real(np.fft.ifftn(psih))

def energy(phi, psi, J1, J2, alpha):
    Eg = np.sum(2 * gsq(phi, psi) - gsq(psi, psi) - 0.5 * alpha * gsq(phi, phi)) * V / (8 * np.pi * G)
    return Eg + np.sum(J1 * phi + J2 * psi) * V

def newton_energy(rho, GN):
    rh = np.fft.fftn(rho); ph = np.zeros_like(rh); m = K2 > 0
    ph[m] = -4 * np.pi * GN * rh[m] / K2[m]
    phi = np.real(np.fft.ifftn(ph))
    return np.sum(gsq(phi, phi)) * V / (8 * np.pi * GN) + np.sum(rho * phi) * V, phi

def analyse(a, b, alpha):
    # measured G_N from baryons alone
    phb, psb = solve_fields(rho_b, 0 * rho_b, alpha)
    _, phN1 = newton_energy(rho_b, 1.0)
    GN = np.sum(phb * phN1) / np.sum(phN1 * phN1)
    slip_b = np.max(np.abs(phb - psb)) / np.max(np.abs(phb))
    J1t, J2t = rho_b + a * rho_c, b * rho_c
    Et = energy(*solve_fields(J1t, J2t, alpha), J1t, J2t, alpha)
    Eb = energy(phb, psb, rho_b, 0 * rho_b, alpha)
    phc, psc = solve_fields(a * rho_c, b * rho_c, alpha)
    Ec = energy(phc, psc, a * rho_c, b * rho_c, alpha)
    ENt, _ = newton_energy(rho_b + rho_c, GN); ENb, _ = newton_energy(rho_b, GN); ENc, phNc = newton_energy(rho_c, GN)
    I = (Et - Eb - Ec) / (ENt - ENb - ENc)
    S = Ec / ENc
    # far-field ratios for the charge alone, at points far from the charge blob
    sel = (np.abs(X + 15) < 1.0)
    dyn = np.sum(phc[sel] * phNc[sel]) / np.sum(phNc[sel] ** 2)
    psr = np.sum(psc[sel] * phNc[sel]) / np.sum(phNc[sel] ** 2)
    return GN, slip_b, I, S, dyn, psr

out = []
out.append("Q2 check: numerical (FFT, mode-by-mode 2x2 solve) vs closed forms")
out.append(" alpha     a       b   | G_N num  G/(1-a/2) | I num    a+b    | S num     (a+b)^2-(1-al/2)b^2 | phi_c/phiN  psi_c/phiN (pred a+b, a+al b/2) | baryon slip")
tests = [(0.0, 1, 0), (0.0, 0.3, 0.5), (0.1, 1.2, -0.7), (1.0, -0.4, 1.4), (1.9, 0.5, 0.5), (1.0, 1 - np.sqrt(2), np.sqrt(2))]
for al, a, b in tests:
    GN, sb, I, S, dyn, psr = analyse(a, b, al)
    out.append(f" {al:4.2f} {a:+7.4f} {b:+7.4f} | {GN:8.5f} {1/(1-al/2):8.5f} | {I:+7.5f} {a+b:+7.5f} | {S:+9.5f} {(a+b)**2-(1-al/2)*b**2:+9.5f} | "
               f"{dyn:+8.5f} {psr:+8.5f} ({a+b:+.4f}, {a+al*b/2:+.4f}) | {sb:.1e}")

out.append("")
out.append("Q2 solutions of (i) I = 1 and (ii) S = 0 : a + b = 1, b^2 = 1/(1-alpha/2) = G_N/G")
out.append("Q3: inertial/active = (a + b/3)/(a + b) = 1 - 2b/3 ;  lensing/dynamics = (phi+psi)/(2 phi) = 1 - b(1-alpha/2)/2")
out.append(" alpha  branch      b          a        G_N/G   inert/active  gamma_c=psi/phi  lens/dyn   dex(lens/dyn)  check S,I (num)")
for al in (0.0, 0.1, 1.0, 1.9):
    for sgn in (+1, -1):
        b = sgn / np.sqrt(1 - al / 2); a = 1 - b
        GN, sb, I, S, dyn, psr = analyse(a, b, al)
        gam = psr / dyn; lens = (dyn + psr) / (2 * dyn)
        out.append(f" {al:4.2f}   b={'+' if sgn>0 else '-'}    {b:+9.5f}  {a:+9.5f}  {1/(1-al/2):7.4f}   {1-2*b/3:+8.5f}     {gam:+8.5f}      {lens:+8.5f}   {np.log10(lens):+7.3f}      S={S:+.1e} I={I:.5f}")

# brute-force search for all solutions on a grid (independent of algebra)
out.append("")
out.append("Brute-force root count of {a+b=1, S=0} along the line a = 1-b, b in [-20,20] (sign changes of S):")
for al in (0.0, 0.1, 1.0, 1.9):
    bb = np.linspace(-20, 20, 400000) + 1.234e-6
    Sv = (1.0) ** 2 - (1 - al / 2) * bb ** 2
    idx = np.where(np.sign(Sv[1:]) != np.sign(Sv[:-1]))[0]
    out.append(f"   alpha={al}: roots b ~ {[round(float(bb[i]),4) for i in idx]}")
out.append("   (alpha >= 2: G_N <= 0, excluded; b=0 (ordinary dust charge) gives S = 1 = delta for every alpha)")

txt = "\n".join(out); print(txt)
open(__file__.replace('.py', '_output.txt'), 'w').write(txt + "\n")
