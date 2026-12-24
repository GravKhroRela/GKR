"""1281 — Réseau BCS en onde p (limite des liens forts).

A. Appariement interne de la cellule sur réseau (orbitales x et y, saut Slater-Koster sigma=1, pi=-1/4) :
   susceptibilité inter-orbitale sans logarithme de Cooper.
B. Bande unique, triplet entre premiers voisins : |Delta|^2 = a^2 (sin^2 kx + sin^2 ky) + b^2 sin^2 kz,
   F = 2a^2/V_perp + b^2/V_z - <E - |xi|>  ->  phases B, PdB, polaire ; seuil ; densité d'états.
C. Au seuil polaire-PdB (surface de Fermi sphérique, quasi-classique) : le terme en a^2 s'annule,
   il reste (pi N_F / 3 Delta_P) |a|^3.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad

def partie_A(L=96, mu=-0.5):
    k = 2 * np.pi * np.arange(L) / L; KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    def eps(a):
        t = [1.0 if a == r else -0.25 for r in range(3)]
        return -2 * (t[0] * np.cos(KX) + t[1] * np.cos(KY) + t[2] * np.cos(KZ)) - mu
    ex, ey = eps(0), eps(1)
    for T in (0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625):
        f = lambda e: 0.5 * (1 - np.tanh(e / (2 * T)))
        s = ex + ey
        chi_inter = np.mean((1 - f(ex) - f(ey)) / np.where(np.abs(s) < 1e-12, 1e-12, s))
        chi_intra = np.mean(np.tanh(ex / (2 * T)) / (2 * np.where(np.abs(ex) < 1e-12, 1e-12, ex)))
        print(f"A  T={T:8.5f}: chi_intra={chi_intra:.4f}  chi_inter={chi_inter:.4f}")

def partie_B(L=96, Vp=3.0):
    k = 2 * np.pi * (np.arange(L) + 0.5) / L; KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    xi = (-2 * (np.cos(KX) + np.cos(KY) + np.cos(KZ)) + 1.0).ravel()
    s2p = (np.sin(KX)**2 + np.sin(KY)**2).ravel(); s2z = (np.sin(KZ)**2).ravel()
    def F(p, Vz):
        a, b = np.abs(p); E = np.sqrt(xi**2 + a * a * s2p + b * b * s2z)
        return 2 * a * a / Vp + b * b / Vz - np.mean(E - np.abs(xi))
    def solve(Vz):
        best = None
        for x0 in ([0.3, 0.3], [0.1, 0.4], [0.001, 0.4], [0.4, 0.1]):
            r = minimize(F, x0, args=(Vz,), method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-13, maxiter=6000))
            if best is None or r.fun < best.fun: best = r
        return np.abs(best.x)
    for r in (1.0, 1.01, 1.02, 1.03, 1.05, 1.07, 1.1, 1.15, 1.2, 1.3):
        a, b = solve(r * Vp); print(f"B  V_z/V_perp={r:4.2f}: a={a:.4f} b={b:.4f} a/b={a / b:.3f}")
    for r in (1.10, 1.105, 1.11):
        bp = abs(minimize(lambda p: F([0.0, p[0]], r * Vp), [0.14], method='Nelder-Mead',
                          options=dict(xatol=1e-8, fatol=1e-14)).x[0])
        Eb = np.sqrt(xi**2 + bp * bp * s2z)
        print(f"B  r={r}: courbure d2F/da2 en a=0 ∝ {4 / Vp - np.mean(s2p / Eb):+.5f}")

def partie_C(W=1e4, b=1.0):
    def avg(a):
        f = lambda u: (b * b * u * u + a * a * (1 - u * u)) * (0.5 + np.log(2 * W) - 0.5 * np.log(b * b * u * u + a * a * (1 - u * u) + 1e-300))
        return quad(f, 0, 1, points=[a / b] if a > 0 else None, limit=400, epsabs=1e-14, epsrel=1e-13)[0]
    c2 = quad(lambda u: (1 - u * u) * (np.log(2 * W) - np.log(b * u)), 0, 1)[0]
    A0 = avg(0.0)
    for a in (0.1, 0.02, 0.005, 0.002):
        print(f"C  a={a}: (F(a)-F(0))/a^3 au seuil = {(c2 * a * a - (avg(a) - A0)) / a**3:.5f}  (pi/3b = {np.pi / 3 / b:.5f})")

if __name__ == '__main__':
    partie_A(); partie_B(); partie_C()
