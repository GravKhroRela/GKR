#!/usr/bin/env python3
"""V_1204 / script 2: Q1 identity
   E_tot = (1/8piG) int[2 grad phi.grad psi - |grad psi|^2] + int(rho phi + 3 p psi)
   on shell  ==?  -(1/8piG) int |grad phi|^2 + (1/8piG) int |grad(phi-psi)|^2
Checks: (A) spherical source on a radial grid (Green-function quadratures),
        (B) non-spherical source in a 3D periodic FFT box (zero-mean sources),
        (C) off-shell signature of the quadratic form in (phi, sigma = phi - psi),
        (D) the same identity for an ordinary Newtonian functional (generic on-shell flip).
p is treated as a given source (its consistency with conservation is discussed in Q4).
"""
import numpy as np
G = 1.0
out = []

# ---------- (A) radial ----------
r = np.linspace(1e-6, 60.0, 600001); dr = r[1] - r[0]
rho = np.exp(-r ** 2)
p = 0.3 * (1 - 0.8 * r ** 2) * np.exp(-1.3 * r ** 2)   # arbitrary sign-changing profile
def cumtrapz(y):
    c = np.zeros_like(y); c[1:] = np.cumsum(0.5 * (y[1:] + y[:-1]) * dr); return c
def potential(src):
    """solve lap u = 4 pi G src, u -> 0 at infinity; return u, u'"""
    Menc = cumtrapz(4 * np.pi * r ** 2 * src)
    outer = cumtrapz(4 * np.pi * r * src); outer = outer[-1] - outer
    u = -G * (Menc / r + outer)
    du = G * Menc / r ** 2
    return u, du
psi, dpsi = potential(rho)
phi, dphi = potential(rho + 3 * p)
w = 4 * np.pi * r ** 2
I = lambda y: np.trapezoid(y * w, r)
# gradient integrals: add the analytic exterior tail int_R^inf (G Ma/r^2)(G Mb/r^2) 4 pi r^2 dr = 4 pi G^2 Ma Mb / R
R = r[-1]
Mpsi = dpsi[-1] * R ** 2 / G; Mphi = dphi[-1] * R ** 2 / G
def IG(a, b, Ma, Mb):
    return I(a * b) + 4 * np.pi * G ** 2 * Ma * Mb / R
E_grav = (2 * IG(dphi, dpsi, Mphi, Mpsi) - IG(dpsi, dpsi, Mpsi, Mpsi)) / (8 * np.pi * G)
E_mat = I(rho * phi + 3 * p * psi)
E_tot = E_grav + E_mat
rhs = (-IG(dphi, dphi, Mphi, Mphi) + IG(dphi - dpsi, dphi - dpsi, Mphi - Mpsi, Mphi - Mpsi)) / (8 * np.pi * G)
out.append("(A) spherical source, radial grid")
out.append(f"   E_grav = {E_grav:+.10f}   E_mat = {E_mat:+.10f}   E_mat/E_grav = {E_mat/E_grav:+.8f} (expected -2)")
out.append(f"   E_tot  = {E_tot:+.10f}")
out.append(f"   RHS    = {rhs:+.10f}    rel.diff = {abs(E_tot-rhs)/abs(rhs):.1e}")
out.append(f"   slip term (1/8piG) int|grad sigma|^2 = {IG(dphi-dpsi, dphi-dpsi, Mphi-Mpsi, Mphi-Mpsi)/(8*np.pi*G):+.10f}  (>0 on shell)")

# ---------- (B) 3D FFT ----------
n = 128; Lb = 30.0
xs = np.linspace(-Lb / 2, Lb / 2, n, endpoint=False); dx = xs[1] - xs[0]
X, Y, Z = np.meshgrid(xs, xs, xs, indexing='ij')
rho3 = np.exp(-((X - 1) ** 2 + 2 * Y ** 2 + Z ** 2)) + 0.5 * np.exp(-((X + 2) ** 2 + (Y - 1) ** 2 + 3 * Z ** 2))
p3 = 0.2 * np.exp(-(X ** 2 + (Y + 0.5) ** 2 + Z ** 2) / 0.7) * (1 + X * Y)
rho3 -= rho3.mean(); p3 -= p3.mean()
k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij'); K2 = KX ** 2 + KY ** 2 + KZ ** 2; K2[0, 0, 0] = 1
def solve(src):
    U = -4 * np.pi * G * np.fft.fftn(src) / K2; U[0, 0, 0] = 0
    return np.real(np.fft.ifftn(U))
def grad2(u, v):
    Uh, Vh = np.fft.fftn(u), np.fft.fftn(v)
    return sum(np.real(np.fft.ifftn(1j * kk * Uh)) * np.real(np.fft.ifftn(1j * kk * Vh)) for kk in (KX, KY, KZ))
psi3 = solve(rho3); phi3 = solve(rho3 + 3 * p3)
V = dx ** 3
Eg3 = np.sum(2 * grad2(phi3, psi3) - grad2(psi3, psi3)) * V / (8 * np.pi * G)
Em3 = np.sum(rho3 * phi3 + 3 * p3 * psi3) * V
rhs3 = (np.sum(-grad2(phi3, phi3) + grad2(phi3 - psi3, phi3 - psi3)) * V) / (8 * np.pi * G)
out.append("")
out.append("(B) non-spherical source, 3D FFT box 128^3")
out.append(f"   E_tot = {Eg3+Em3:+.10f}   RHS = {rhs3:+.10f}   rel.diff = {abs(Eg3+Em3-rhs3)/abs(rhs3):.1e}")

# ---------- (C) off-shell signature ----------
out.append("")
out.append("(C) off-shell quadratic form per Fourier mode, units k^2/8piG")
M_phipsi = np.array([[0.0, 1.0], [1.0, -1.0]])        # 2 phi psi - psi^2
T = np.array([[1.0, 0.0], [1.0, -1.0]])               # (phi, psi) = T (phi, sigma)
M_phisig = T.T @ M_phipsi @ T
out.append(f"   in (phi, psi):   M = {M_phipsi.tolist()}  eigenvalues = {np.round(np.linalg.eigvalsh(M_phipsi),6).tolist()}")
out.append(f"   in (phi, sigma): M = {M_phisig.tolist()}  => E_grav = (1/8piG) int[ |grad phi|^2 - |grad sigma|^2 ]")
out.append("   sigma has stiffness -1/8piG off shell (wrong sign: conformal-mode); the + sign of the")
out.append("   on-shell identity is the generic flip E* = -E_grav* of a quadratic functional with linear source.")

# ---------- (D) generic flip ----------
phiN, dphiN = potential(rho)
EgN = IG(dphiN, dphiN, Mpsi, Mpsi) / (8 * np.pi * G); EmN = I(rho * phiN)
out.append("")
Mtot = np.pi ** 1.5; out.append(f"   (Gaussian check: analytic W = -G M^2/(2 sqrt(pi) s), s^2=1/2 : {-G*Mtot**2/(2*np.sqrt(np.pi)*np.sqrt(0.5)):+.10f})")
out.append("(D) Newtonian functional E = (1/8piG) int|grad phi|^2 + int rho phi")
out.append(f"   E_grav = {EgN:+.10f} (>0)  E_tot = {EgN+EmN:+.10f} = -E_grav ({-EgN:+.10f}) : same flip")

txt = "\n".join(out); print(txt)
open(__file__.replace('.py', '_output.txt'), 'w').write(txt + "\n")
