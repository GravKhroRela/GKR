"""1227 / V - numbers for the GKR: scales of a dynamic pseudo-spin, bounds on a phase-born linear term, on a transverse field,
and the s_B-independent holding bound  dX >= F w_psi / (8 D_birth)  for the Milky Way.
Inherited halo (NFW, Dutton-Maccio c(M,z), Fakhouri+2010 histories) taken from dossier_1220/V/lib1220.py (read-only import)."""
import sys, numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1220/V")
import lib1220 as L

hbar, c, Gs = 1.054571817e-34, 2.99792458e8, 6.674e-11
kpc = 3.0857e19
Pi0 = 3.45e-15                    # J/m^3
sig = 248e3; Vinf = 16.5e3
Ku = np.pi * sig**2 * Vinf**2 / (2 * Gs)
print(f"K_u = pi sigma*^2 V_inf^2/(2G) = {Ku:.3e} J/m   (article 4e29); ell = sqrt(K_u/Pi0) = {np.sqrt(4e29/Pi0)/kpc:.0f} kpc (with 4e29)")
Ku = 4e29
I = Ku / (np.pi**2 * c**2)
print(f"inertia of the state angle theta = pi u : I = K_u/(pi^2 c^2) = {I:.3e} J s^2/m^3")
sstar = np.sqrt(2 * I * Pi0)
print(f"s_B* = sqrt(2 I Pi0) = {sstar:.3e} J s/m^3  (b = s_B^2/(2 I Pi0) = 1 doubles the birth threshold)")
print(f"   = hbar n_r/2 with n_r = {2*sstar/hbar:.2e} m^-3, pitch {(2*sstar/hbar)**(-1/3):.2e} m")
lP = 1.616255e-35
sP = hbar / (2 * lP**3)
print(f"Planck-pitch rotors (spin 1/2): s_B = {sP:.2e} J s/m^3 -> b = {sP**2/(2*I*Pi0):.1e};  nutation rate s_B/I = {sP/I:.1e} s^-1")
H0 = 67.4e3 / 3.0857e22
print(f"phase locked at omega = H0 with Planck rotors: linear term 2 s_B H0 = {2*sP*H0:.2e} J/m^3 = {2*sP*H0/Pi0:.1e} Pi0")
print(f"omega = H0 needs s_B = c_lin/(2 H0): for c_lin = 1.6 Pi0 -> s_B = {1.6*Pi0/(2*H0):.2e} J s/m^3 (a new constant, b = {(1.6*Pi0/(2*H0))**2/(2*I*Pi0):.0f})")

print("\n--- a linear term -c*lam from a phase rotating at a fixed rate (E's remark), bounds from the background ---")
print(f"  big bubbles today:      c < Pi0 (1/2 - 1/25.1)      = {0.5-1/25.1:.3f} Pi0")
print(f"  big bubbles, worst z:   c < Pi0(z) (1/2 - 1/7.8)     = {0.5-1/7.8:.3f} Pi0(z)")
# non-percolation (article): coexistence density 12.6 rho_bar must stay above 5-8 rho_bar at z ~ 1-1.5 with alpha at 3e-6 vs required 2.4-3e-6
for need in (2.4e-6, 3.0e-6):
    margin = 3e-6 / need          # Pi0 scales with alpha: coexistence density scales as (Pi0/2 - c)
    cmax = 0.5 * (1 - 1 / margin)
    print(f"  non-percolation (alpha_min = {need:.1e}): c < {cmax:.3f} Pi0(z~1-1.5) = {cmax*L.Ez(1.0)**2:.3f}-{cmax*L.Ez(1.5)**2:.3f} Pi0(today) if c const")
print("  wall needs c >= 1.6 Pi0 (broad wall), 13-17 (R_h 230-300 kpc), 55-76 (thin, r_ex)  => short by >= 3.5x (bubbles), >= 6x (percolation)")

print("\n--- uniform transverse field -Gamma sin(theta) cos(phi): pole shifts and push ---")
print("  lam_bg = (Gamma/a0)^2, 1 - lam_in = (Gamma/a1)^2, push = Gamma^2 (1/a1 - 1/a0); criticality eps_G < 1e-4 => 1 - lam_in < 1e-4")
a0 = 1 - 1 / 25.1
for Lbg in (1e-4, 1e-3, 1e-2):
    best = 0
    for a1 in np.geomspace(0.05, 100, 400):
        Gam = min(a0 * np.sqrt(Lbg), 1e-2 * a1)
        best = max(best, Gam**2 * (1 / a1 - 1 / a0))
    print(f"  lam_bg <= {Lbg:.0e}: max push = {best:.2e} Pi0")

print("\n--- holding bound dX >= F w_psi /(8 D_max(R)), D = sigma*^2 rho - Pi0 E^2 - (U1(q)+q^2/2)/4piG at birth, max over history ---")
zs = np.linspace(0, 3, 31)
for M0 in (1.0e12, 1.2e12, 1.5e12):
    for kind in ("mean", "median"):
        Ms = L.mah(M0, zs, kind)
        row = []
        for R in (180, 230, 300, 400, 500):
            D = []
            for M, z in zip(Ms, zs):
                Hh = L.NFW(M, z)
                q = L.G * Hh.M_c(R) / R**2
                D.append((L.SIGS**2 * Hh.rho_c(R) - L.PI0 * L.Ez(z)**2 - (L.U1(q) + q**2 / 2) / L.FOURPIG) / L.PI0)
            row.append(max(D))
        print(f"  M200(0)={M0:.1e} {kind:6s}: D_max/Pi0 at R=180,230,300,400,500 kpc: " + " ".join(f"{d:6.2f}" for d in row))
        if M0 == 1.2e12 and kind == "mean": Dref = dict(zip((180, 230, 300, 400, 500), row))

print("\n  recoil bound (M200 = 1.2e12, mean history):")
cases = [("thin wall at r_ex", 180, 55, 25), ("wall centred 230 kpc", 230, 13, 100), ("wall centred 300 kpc", 300, 13, 200),
         ("broad wall centred 500", 500, 1.6, 600)]
for name, R, F, w in cases:
    wpsi = 0.55 * w
    D = Dref[R]
    if D <= 0:
        print(f"  {name:24s}: D_max = {D:6.2f} Pi0 <= 0 -> no Hamiltonian birth there at any s_B > 0 (gyrotropic wall cannot be placed)")
    else:
        dX = F * wpsi / (8 * D)
        print(f"  {name:24s}: F = {F:5.1f} Pi0, w_psi = {wpsi:5.0f} kpc, D_max = {D:6.2f} Pi0 -> dX >= {dX:7.1f} kpc;"
              f" wall then at <= {R-dX:6.0f} kpc (needs > 180)")
