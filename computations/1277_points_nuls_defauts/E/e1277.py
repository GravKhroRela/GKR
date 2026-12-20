# E 1277 — points nuls et défauts : tailles des régions y < y_s, tourbillons
# Champ faible : y ≈ (1/6) sqrt(g_b/a0) => y < y_s <=> g_b < 36 y_s² a0. Près d'un zéro, g_b ≈ T s (T : gradient du champ newtonien).
import numpy as np
Gk = 4.30091e-6           # kpc (km/s)^2 / Msun
A0 = 1.132e-10/(1e6/3.0857e19)   # (km/s)^2/kpc
out = []
def P(s): out.append(s); print(s, flush=True)
P(f"a0 = {A0:.1f} (km/s)²/kpc")
def saddle(M1, M2, D):
    d1 = D/(1+np.sqrt(M2/M1)); d2 = D - d1
    T = 2*Gk*M1/d1**3 + 2*Gk*M2/d2**3     # gradient longitudinal du champ newtonien au point nul
    return d1, d2, T
for lab, M1, M2, D in [("Voie lactée–M31", 6e10, 1e11, 780.0), ("galaxie–satellite (M2/M1 = 0,1)", 6e10, 6e9, 50.0)]:
    d1, d2, T = saddle(M1, M2, D)
    P(f"{lab} : point nul à {d1:.0f} kpc du premier, {d2:.0f} kpc du second ; gradient T = {T:.3e} (km/s)²/kpc²")
    for ys in [1e-3, 1e-4]:
        gs = 36*ys*ys*A0
        s = gs/T
        # forme du domaine : ellipsoïde, demi-axes s (longitudinal) et ~2 s (transverse, gradient moitié) ; volume ~ 4/3 pi s (2s)^2
        V = 4/3*np.pi*s*(2*s)**2
        P(f"   y < {ys:.0e} : g_b < {gs:.3e} (km/s)²/kpc ; demi-taille longitudinale {s*1e3:.3g} pc, volume ~ {V:.2e} kpc³")
P("Centre d'une galaxie : g_b ≈ (4π/3) G ρ_b0 r")
for rho0 in [1e8, 1e9, 1e10]:
    k = 4*np.pi/3*Gk*rho0
    for ys in [1e-3, 1e-4]:
        r = 36*ys*ys*A0/k
        P(f"   ρ_b0 = {rho0:.0e} M☉/kpc³, y < {ys:.0e} : r < {r*3.0857e19/1.496e11:.3g} UA")
# tourbillons : rotation rigide Omega = v/r ; densité n_v = 2 Omega m/h ; espacement ; cœur ~ ξ_h
hP = 6.62607015e-34; eV = 1.602176634e-19; c = 2.998e8; m = 3*eV/c**2
for vrot, r in [(8.0, 100.0), (20.0, 100.0)]:
    Om = vrot*1e3/(r*3.0857e19)
    nv = 2*Om*m/hP
    a = 1/np.sqrt(nv)
    P(f"Rotation {vrot} km/s à {r} kpc : Ω = {Om:.2e} s⁻¹ ; quantum h/m = {hP/m:.1f} m²/s ; densité de tourbillons {nv:.2e} m⁻² ; espacement {a:.2e} m = {a/1.496e11:.2e} UA ; fraction de surface des cœurs (ξ_h = 2 cm) ~ {(0.02/a)**2:.1e}")
open("/home/claude/dossiers/1277_points_nuls_defauts/E/e1277_out.txt", "w").write("\n".join(out) + "\n")
