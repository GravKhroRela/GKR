#!/usr/bin/env python3
"""V_1204 / script 1: independent check of the static Einstein-Hilbert density.

(a) Generic 4D Ricci scalar by nested finite differences for a static metric
        ds^2 = -N^2 dt^2 + Omega^4 dx^2
    compared pointwise with the closed form
        sqrt(-g) R = -8 N Omega lap(Omega) - 2 div(Omega^2 grad N)      (exact)
(b) Integration on a 3D grid of the exact density for N = sqrt(1+2 eps f),
    Omega^4 = 1 - 2 eps g, and extraction of the O(eps^2) coefficient, compared with
        (1/16 pi G) * [ -4 grad(phi).grad(psi) + 2 |grad psi|^2 ]
    i.e. static energy  E_grav = -L = (1/8 pi G) int [ 2 grad phi.grad psi - |grad psi|^2 ].
(c) Acceleration of static observers a_i = d_i ln N  (=> a_i = d_i phi at first order).
No sympy available: everything numerical (numpy).
"""
import numpy as np

rng = np.random.default_rng(1204)

# ---------- (a) generic Ricci scalar ----------
def make_fields(A1, A2):
    k1 = rng.normal(size=3); k2 = rng.normal(size=3); c = rng.normal(size=3)
    def f(x):
        return np.sin(k1 @ x) + 0.5 * np.exp(-np.sum((x - c) ** 2))
    def g(x):
        return np.cos(k2 @ x) * np.exp(-0.3 * np.sum(x ** 2))
    N = lambda x: np.exp(A1 * f(x))
    Om = lambda x: 1.0 + A2 * g(x)
    return N, Om

def metric(X, N, Om):  # X = (t, x, y, z)
    x = X[1:]
    gm = np.zeros((4, 4))
    gm[0, 0] = -N(x) ** 2
    gm[1:, 1:] = np.eye(3) * Om(x) ** 4
    return gm

def dmetric(X, N, Om, h=1e-4):
    d = np.zeros((4, 4, 4))  # d[c,a,b] = d_c g_ab
    for c in range(1, 4):
        e = np.zeros(4); e[c] = h
        d[c] = (metric(X + e, N, Om) - metric(X - e, N, Om)) / (2 * h)
    return d

def christoffel(X, N, Om):
    gm = metric(X, N, Om); gi = np.linalg.inv(gm); d = dmetric(X, N, Om)
    # Gamma^a_bc = 1/2 g^ad (d_b g_dc + d_c g_db - d_d g_bc)
    T = np.einsum('bdc->dbc', d) + np.einsum('cdb->dbc', d) - d  # index (d,b,c)
    return 0.5 * np.einsum('ad,dbc->abc', gi, T)

def ricci_scalar(X, N, Om, h=1e-3):
    G = christoffel(X, N, Om)
    dG = np.zeros((4, 4, 4, 4))  # dG[e,a,b,c] = d_e Gamma^a_bc
    for e_ in range(1, 4):
        e = np.zeros(4); e[e_] = h
        dG[e_] = (christoffel(X + e, N, Om) - christoffel(X - e, N, Om)) / (2 * h)
    Ric = (np.einsum('aabd->bd', dG) - np.einsum('daba->bd', dG)
           + np.einsum('aae,ebd->bd', G, G) - np.einsum('ade,eba->bd', G, G))
    gi = np.linalg.inv(metric(X, N, Om))
    return np.einsum('ab,ab->', gi, Ric)

def closed_form(X, N, Om, h=1e-3):
    x = X[1:]
    lapOm = 0.0; divterm = 0.0
    for i in range(3):
        e = np.zeros(3); e[i] = h
        lapOm += (Om(x + e) - 2 * Om(x) + Om(x - e)) / h ** 2
        F = lambda y: Om(y) ** 2 * (N(y + e) - N(y - e)) / (2 * h)
        divterm += (F(x + e) - F(x - e)) / (2 * h)
    sqrtg = N(x) * Om(x) ** 6
    return sqrtg, -8 * N(x) * Om(x) * lapOm - 2 * divterm

out = []
out.append("(a) pointwise check of sqrt(-g) R = -8 N Om lap(Om) - 2 div(Om^2 grad N)")
maxrel = 0
for trial in range(6):
    N, Om = make_fields(0.3, 0.2)
    X = np.concatenate([[0.0], rng.normal(size=3) * 0.8])
    R = ricci_scalar(X, N, Om)
    sg, cf = closed_form(X, N, Om)
    rel = abs(sg * R - cf) / max(abs(cf), 1e-12)
    maxrel = max(maxrel, rel)
    out.append(f"   trial {trial}: sqrt(-g)R = {sg*R:+.8f}   closed form = {cf:+.8f}   rel.diff = {rel:.1e}")
out.append(f"   max relative difference = {maxrel:.1e}  (finite-difference noise level)")

# ---------- (b) quadratic coefficient on a 3D grid ----------
L = 14.0; n = 96
xs = np.linspace(-L / 2, L / 2, n, endpoint=False); dx = xs[1] - xs[0]
X, Y, Z = np.meshgrid(xs, xs, xs, indexing='ij')
f = np.exp(-((X - 0.7) ** 2 + Y ** 2 + (Z + 0.3) ** 2) / 1.5) * (1 + 0.3 * X)
g = np.exp(-((X + 0.4) ** 2 + (Y - 0.5) ** 2 + Z ** 2) / 2.0) * (1 - 0.2 * Y * Z)
kx = 2 * np.pi * np.fft.fftfreq(n, d=dx)
KX, KY, KZ = np.meshgrid(kx, kx, kx, indexing='ij'); K2 = KX ** 2 + KY ** 2 + KZ ** 2
def grad(u):
    U = np.fft.fftn(u)
    return [np.real(np.fft.ifftn(1j * k * U)) for k in (KX, KY, KZ)]
def lap(u):
    return np.real(np.fft.ifftn(-K2 * np.fft.fftn(u)))
def div(v):
    return sum(np.real(np.fft.ifftn(1j * k * np.fft.fftn(vi))) for k, vi in zip((KX, KY, KZ), v))

def S_density_integral(eps):
    phi, psi = eps * f, eps * g
    N = np.sqrt(1 + 2 * phi); Om = (1 - 2 * psi) ** 0.25
    dens = -8 * N * Om * lap(Om) - 2 * div([Om ** 2 * gi for gi in grad(N)])
    return dens.sum() * dx ** 3

gf, gg = grad(f), grad(g)
quad_pred = np.sum(-4 * sum(a * b for a, b in zip(gf, gg)) + 2 * sum(b * b for b in gg)) * dx ** 3
out.append("")
out.append("(b) int sqrt(-g)R d^3x for phi = eps f, psi = eps g ; coefficient of eps^2")
for eps in (1e-2, 5e-3, 2.5e-3):
    Sp, Sm = S_density_integral(eps), S_density_integral(-eps)
    c2 = (Sp + Sm) / (2 * eps ** 2); c1 = (Sp - Sm) / (2 * eps)
    out.append(f"   eps={eps:.1e}: O(eps) coeff = {c1:+.2e} (total derivative, expected 0); "
               f"O(eps^2) coeff = {c2:+.6f}")
out.append(f"   prediction int[-4 grad f.grad g + 2|grad g|^2] = {quad_pred:+.6f}")
out.append("   => S_EH^(2) = (1/16piG) int [-4 grad phi.grad psi + 2|grad psi|^2]")
out.append("   => E_grav = -L = (1/8piG) int [2 grad phi.grad psi - |grad psi|^2]")
out.append("   no (grad phi)^2 term: phi (lapse) is a Lagrange multiplier [Hamiltonian constraint].")

# ---------- (c) acceleration of static observers ----------
out.append("")
out.append("(c) a_mu = u^nu nabla_nu u_mu for u = N^-1 d_t : a_i = Gamma^0_{00} type term = d_i ln N")
N, Om = make_fields(0.3, 0.2)
Xp = np.concatenate([[0.0], rng.normal(size=3)])
G = christoffel(Xp, N, Om)
# a^i = Gamma^i_00 u^0 u^0 = Gamma^i_00 / N^2 ; a_i = g_ii a^i
a_up = G[1:, 0, 0] / N(Xp[1:]) ** 2
a_low = a_up * Om(Xp[1:]) ** 4
h = 1e-5
dlnN = np.array([(np.log(N(Xp[1:] + h * e)) - np.log(N(Xp[1:] - h * e))) / (2 * h) for e in np.eye(3)])
out.append(f"   a_i (Christoffel) = {a_low}")
out.append(f"   d_i ln N          = {dlnN}")
out.append("   with N = sqrt(1+2phi): a_i = d_i phi + O(phi^2) ; a_mu a^mu = |grad phi|^2 (mostly-plus)")


# ---------- (d) linearised Einstein tensor: G_00 and spatial trace ----------
out.append("")
out.append("(d) linearised Einstein tensor for phi = eps f, psi = eps g (pointwise, eps = 1e-4)")
def einstein(X, N, Om, h=1e-3):
    G = christoffel(X, N, Om)
    dG = np.zeros((4, 4, 4, 4))
    for e_ in range(1, 4):
        e = np.zeros(4); e[e_] = h
        dG[e_] = (christoffel(X + e, N, Om) - christoffel(X - e, N, Om)) / (2 * h)
    Ric = (np.einsum('aabd->bd', dG) - np.einsum('daba->bd', dG)
           + np.einsum('aae,ebd->bd', G, G) - np.einsum('ade,eba->bd', G, G))
    gm = metric(X, N, Om); gi = np.linalg.inv(gm)
    R = np.einsum('ab,ab->', gi, Ric)
    return Ric - 0.5 * gm * R
k1 = np.array([0.7, -0.4, 0.5]); k2 = np.array([-0.3, 0.8, 0.6])
ff = lambda x: np.sin(k1 @ x); gg = lambda x: np.cos(k2 @ x)
eps = 1e-4
Nf = lambda x: np.sqrt(1 + 2 * eps * ff(x)); Omf = lambda x: (1 - 2 * eps * gg(x)) ** 0.25
for trial in range(3):
    Xp = np.concatenate([[0.0], rng.normal(size=3)])
    Gt = einstein(Xp, Nf, Omf)
    x = Xp[1:]
    lap_psi = -eps * (k2 @ k2) * gg(x); lap_phi = -eps * (k1 @ k1) * ff(x)
    out.append(f"   G_00 = {Gt[0,0]:+.6e}   2 lap psi = {2*lap_psi:+.6e}")
    out.append(f"   sum_i G_ii = {np.trace(Gt[1:,1:]):+.6e}   2 lap(phi-psi) = {2*(lap_phi-lap_psi):+.6e}")
out.append("   => G_00 = 8piG rho  : lap psi = 4piG rho ;  G_ii = 8piG*3p : lap(phi-psi) = 12piG p")
out.append("   => lap phi = 4piG(rho+3p) (Tolman). Traceless part: (d_i d_j - delta_ij lap/3)(phi-psi) = -8piG Pi_ij")

txt = "\n".join(out)
print(txt)
open(__file__.replace('.py', '_output.txt'), 'w').write(txt + "\n")
