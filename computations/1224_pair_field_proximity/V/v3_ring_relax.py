"""V3: can a POSED pair field (ring h(r) >= 0, -h|A| in the energy) hold a wall beyond r_ex?
Gradient flow of u on [r_ex, 3000] kpc, rho = 0 there, q = G N / r^2 (law charge inside r_ex, lam = 1),
anchor u(r_ex) = 1 (favourable to the wall: in reality the charge would be pulled in, 1215/1216).
dE/du = pi A phi_lam(lam, q) - h(r) d|A|/du,  phi_lam = Pi'(lam) + [U1(q) + (1-2 lam) q^2/2]/4piG.
"""
import numpy as np
from lib1224 import *

N = N_mw()
dr = 2.0
r = np.arange(REX, 3000 + dr, dr)
q = G * N / r**2
U1q = U1(q)
def dPi(l): return PI0 / (1 + l)**2
Ul0 = (dPi(0) + (U1q + q**2 / 2) / FOURPIG)
print("U_lam(0) beyond r_ex (Pi0): r=180: %.2f, 300: %.2f, 480: %.2f, 550: %.2f, 800: %.2f"
      % tuple(np.interp([180, 300, 480, 550, 800], r, Ul0) / PI0))

def force(u, h):
    l = lam_of(u); A = A_of(u)
    phi = dPi(l) + (U1q + (1 - 2 * l) * q**2 / 2) / FOURPIG
    dAbs = np.pi / 2 * np.cos(np.pi * u)          # d|A|/du on the branch 0 <= u <= 1
    return -(np.pi * A * phi - h * dAbs) / KU      # in 1/kpc^2

def relax(h, u0, tmax=4e5):
    u = u0.copy(); dt = 0.4 * dr**2 / 2
    nsteps = int(tmax / dt)
    for it in range(nsteps):
        lap = np.empty_like(u)
        lap[1:-1] = (u[2:] - 2 * u[1:-1] + u[:-2]) / dr**2 + (u[2:] - u[:-2]) / (dr * r[1:-1])
        un = u + dt * (lap + force(u, h))
        un[0] = 1.0; un[-1] = un[-2]
        u = np.abs(un); u = np.where(u > 1, 2 - u, u)   # stay on the physical branch (lam is even, 2-periodic)
    return u

def Rh(u):
    l = lam_of(u); i = np.where(l < 0.5)[0]
    return r[i[0]] if len(i) else np.nan

u0 = step_u(r, 250, 600)          # 1216 widest family start, R_h = 550
def ring(h0, r1, r2, s=30.0):
    return h0 * PI0 * 0.5 * (np.tanh((r - r1) / s) - np.tanh((r - r2) / s))

if __name__ == "__main__":
    print("\nh0(Pi0)  ring[r1,r2]  ->  R_h(final)  lam(r2+100)  lam(r2+300)  max lam beyond r2+300")
    for h0, r1, r2 in [(0, 0, 0), (1, 400, 700), (2, 400, 700), (4, 400, 700), (8, 400, 700), (16, 400, 700),
                       (4, 500, 600), (8, 300, 450), (40, 300, 450)]:
        h = ring(h0, r1, r2) if h0 > 0 else np.zeros_like(r)
        u = relax(h, u0)
        l = lam_of(u)
        if h0 == 0:
            print("  %4.0f    none        ->  %6.0f kpc" % (h0, Rh(u)))
            continue
        print("  %4.0f   [%3d,%3d]   ->  %6.0f kpc    %.3f        %.2e     %.2e"
              % (h0, r1, r2, Rh(u), np.interp(r2 + 100, r, l), np.interp(r2 + 300, r, l), l[r > r2 + 300].max()))
