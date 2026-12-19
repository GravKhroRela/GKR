"""Q2 - candidate A: activity as an internal (paired / unpaired) state of the condensate quanta.
(a) check of the spinor identity |grad Psi|^2 = (grad sqrt rho)^2 + rho (pi^2/4)(grad u)^2 on a random profile;
(b) K_A = (pi^2/4) hbar^2 rho/m^2 against K_u, mass needed;
(c) Hardy problem in a cored isothermal halo: constant K (v27, V_inf) versus K = k rho (size threshold);
(d) wall thickness and consequences for the mass window."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1235/V")
import numpy as np
from scipy.linalg import eigh_tridiagonal
from lib1235 import *

out = []
p = out.append
rng = np.random.default_rng(1235)

# ---------- (a) spinor identity, 1D finite differences ----------
x = np.linspace(0, 1, 4001)
h = x[1] - x[0]
rho = 1 + 0.5 * np.sin(2 * np.pi * x) + 0.2 * np.cos(6 * np.pi * x) ** 2
u = 0.5 + 0.4 * np.tanh((x - 0.4) / 0.05) * np.cos(3 * x)
S = 3 * np.sin(5 * x)                          # global phase
Psi = np.sqrt(rho)[:, None] * np.exp(1j * S)[:, None] * np.stack([np.cos(np.pi * u / 2), np.sin(np.pi * u / 2)], 1)
dPsi = np.gradient(Psi, h, axis=0, edge_order=2)
lhs = np.sum(np.abs(dPsi) ** 2, 1)
rhs = np.gradient(np.sqrt(rho), h, edge_order=2) ** 2 + rho * np.gradient(S, h, edge_order=2) ** 2 \
    + rho * np.pi ** 2 / 4 * np.gradient(u, h, edge_order=2) ** 2
p("== (a) |dPsi|^2 = (d sqrt rho)^2 + rho (dS)^2 + rho (pi^2/4)(du)^2 for a real unit spinor ==")
p(f"max relative error (interior): {np.max(np.abs(lhs-rhs)[5:-5]/lhs[5:-5]):.2e}")
# amplitude version lambda = |f|^2 of a single component: (d sqrt lambda)^2 = (pi^2/4) cos^2(pi u/2) (du)^2
f = np.sin(np.pi * u / 2)
e1 = np.gradient(f, h, edge_order=2) ** 2
e2 = np.pi ** 2 / 4 * np.cos(np.pi * u / 2) ** 2 * np.gradient(u, h, edge_order=2) ** 2
p(f"amplitude version (single component, lambda=|f|^2): K(1-lambda) form, max rel err {np.max(np.abs(e1-e2)[5:-5])/np.max(e1):.2e}")
# Fisher-Rao identity used by v27: (d lambda)^2/(lambda(1-lambda)) = pi^2 (du)^2
lam = np.sin(np.pi * u / 2) ** 2
fr = np.gradient(lam, h, edge_order=2) ** 2 / (lam * (1 - lam))
p(f"Fisher-Rao (dlam)^2/(lam(1-lam)) / (pi^2 du^2) - 1 : max {np.max(np.abs(fr/(np.pi**2*np.gradient(u,h,edge_order=2)**2)-1)[5:-5]):.2e}")

# ---------- (b) magnitudes ----------
p("\n== (b) K_A = (pi^2/4) hbar^2 rho / m^2 = (pi^2/4) rho c^2 lambda_C^2 ==")
rhos = {"cosmic mean charge 0.262 rho_crit": RHOBAR,
        "birth density 25 rho_bar": 25 * RHOBAR,
        "MW charge at r_ex (1.73e4 Msun/kpc3)": RHO_REX_MW,
        "1e-22 kg/m3": 1e-22,
        "dwarf centre 1e8 Msun/kpc3": 1e8 * MSUN_KPC3,
        "1e-20 kg/m3": 1e-20}
masses = [2e-20, 6e-3, 1.2e-2, 1.8, 4.5]
p("rho (kg/m^3)                         " + "".join(f"  m={m:<8g}eV" for m in masses) + "   m needed for K_u (eV)")
for name, r in rhos.items():
    row = "".join(f"  {K_charge(r, m)/KU:12.3g}" for m in masses)
    p(f"{name:36s}{row}   {m_for_K(r):.3g}   (rho={r:.3g})")
p("(entries: K_A/K_u with K_u = 4e29 J/m)")
p(f"E's estimate check: rho = 1e-22..1e-20 -> m = {m_for_K(1e-22):.2g} .. {m_for_K(1e-20):.2g} eV ; "
  f"without the pi^2/4 (K = hbar^2 n/4m): {m_for_K(1e-22)/np.pi:.2g} .. {m_for_K(1e-20)/np.pi:.2g} eV")
p(f"Lyman-alpha bound (Rogers & Peiris 2021): m > 2e-20 eV -> needed m is {2e-20/m_for_K(1e-20):.2g}..{2e-20/m_for_K(1e-22):.2g} times too small")
lamK = np.sqrt(4 * KU / (np.pi**2 * 1e-22 * C**2))
p(f"reduced Compton length needed at rho = 1e-22: {lamK/PC:.3g} pc")

# consequences of m_needed for the fluid picture
p("\n-- if m were tuned to give K_u (dwarf centre density) --")
rd = 1e8 * MSUN_KPC3
mK = m_for_K(rd)
mkg = mass_kg(mK)
kJ = (16 * np.pi * G * rd * mkg**2 / HBAR**2) ** 0.25
lam_dB = 2 * np.pi * HBAR / (mkg * 20e3)
p(f"m = {mK:.3g} eV : quantum Jeans length 2pi/k_J = {2*np.pi/kJ/KPC:.3g} kpc ; de Broglie at 20 km/s = {lam_dB/KPC:.3g} kpc")
mw = mass_kg(1e-2)
p(f"(m = 1e-2 eV for comparison: Jeans {2*np.pi/((16*np.pi*G*rd*mw**2/HBAR**2)**0.25)/(1.496e11):.3g} AU, de Broglie(200 km/s) = {2*np.pi*HBAR/(mw*200e3):.3g} m)")

# ---------- (c) Hardy problem ----------
p("\n== (c) Hardy threshold, cored isothermal halo rho = V^2/(4 pi G (r^2 + rc^2)), truncated at R ==")
p("second variation near u = 0: E2 = int [ (K/2)(u')^2 - (pi^2/4) sigma*^2 rho u^2 ] dV  (penalty and field cost dropped)")


def lowest(Kfun, rhofun, R, n=4000):
    """lowest eigenvalue of -(1/r^2)(r^2 K u')' - (pi^2/2) sig^2 rho u on (0,R), u'(0)=0, u(R)=0 (r-grid units)
    symmetric form with w = r^2 : use v = r u ; for the generalized problem use the Rayleigh quotient discretised."""
    r = (np.arange(n) + 0.5) * R / n
    hh = R / n
    rf = np.arange(1, n + 1) * hh            # faces between cells i and i+1 (last face = R, Dirichlet)
    Kf = Kfun(rf) * rf**2
    diag = np.zeros(n); off = np.zeros(n - 1)
    diag[:-1] += Kf[:-1] / hh**2; diag[1:] += Kf[:-1] / hh**2; off -= Kf[:-1] / hh**2
    diag[-1] += 2 * Kf[-1] / hh**2           # Dirichlet at R (ghost)
    diag -= (np.pi**2 / 2) * SIGS**2 * rhofun(r) * r**2
    # mass matrix r^2 (diagonal): transform to standard problem
    w = r**2
    d2 = diag / w; o2 = off / np.sqrt(w[:-1] * w[1:])
    return eigh_tridiagonal(d2, o2, select='i', select_range=(0, 0))[0][0]


def Vcrit_constK(K, R, rc):
    lo, hi = 1e2, 3e5
    for _ in range(60):
        V = np.sqrt(lo * hi)
        ev = lowest(lambda r: K + 0 * r, lambda r: V**2 / (4 * np.pi * G * (r**2 + rc**2)), R)
        if ev < 0: hi = V
        else: lo = V
    return np.sqrt(lo * hi)


Vi = V_inf(KU_165)
p(f"v27: V_inf = (2GK_u/pi sigma*^2)^1/2 = {Vi/1e3:.2f} km/s for K_u = 3.94e29 J/m ({V_inf(KU)/1e3:.2f} for 4e29)")
for R_rc in [10, 100, 1000]:
    rc = 0.3 * KPC
    R = R_rc * rc
    Vc = Vcrit_constK(KU_165, R, rc)
    pred = Vi * np.sqrt(1 + 4 * np.pi**2 / (np.log(R / rc) + 1.4)**2)
    p(f"constant K: R/rc = {R_rc:5d}: V_crit = {Vc/1e3:6.2f} km/s ; v27 formula {pred/1e3:6.2f} km/s")
p("constant K: the threshold is a velocity, independent of the halo size up to the log correction [N]")

# K = k rho : size threshold R_crit = sqrt(k/2)/sigma*  (independent of V and rc when rc << R)
k = 1.0  # units: lengths in sqrt(k)/sigma*  -> set sigma* via scaling below
p("\nK = k rho (candidate A): predicted R_crit = sqrt(k/2)/sigma* = pi hbar/(2 sqrt2 m sigma*), independent of V")
for m_eV in [1e-2, 1e-23]:
    kk = np.pi**2 * HBAR**2 / (4 * mass_kg(m_eV)**2)          # K_A = kk * rho
    Rpred = np.sqrt(kk / 2) / SIGS
    res = []
    for V in [10e3, 30e3, 100e3]:
        for rc_fac in [1e-3, 1e-2]:
            rc = rc_fac * Rpred
            lo, hi = 0.05 * Rpred, 50 * Rpred
            for _ in range(50):
                R = np.sqrt(lo * hi)
                ev = lowest(lambda r: kk * V**2 / (4 * np.pi * G * (r**2 + rc**2)),
                            lambda r: V**2 / (4 * np.pi * G * (r**2 + rc**2)), R)
                if ev < 0: hi = R
                else: lo = R
            res.append(np.sqrt(lo * hi) / Rpred)
    p(f"m = {m_eV:g} eV: R_pred = {Rpred:.3g} m = {Rpred/KPC:.3g} kpc ; numerical R_crit/R_pred over V=10,30,100 km/s, rc/R=1e-3,1e-2: "
      + ", ".join(f"{x:.3f}" for x in res))
p("-> with K proportional to rho the threshold is a size of order a quarter de Broglie wavelength at sigma*: "
  "the velocity sorting of the dwarfs disappears [D, N]")

# ---------- (d) wall thickness ----------
p("\n== (d) local coherence length sqrt(K_A/(sigma*^2 rho)) = (pi/2) hbar/(m sigma*) (independent of rho) ==")
for m_eV in [6e-3, 1.2e-2, 2e-20]:
    xi = np.pi / 2 * HBAR / (mass_kg(m_eV) * SIGS)
    p(f"m = {m_eV:g} eV: xi_A = {xi:.3g} m = {xi/KPC:.3g} kpc")
p(f"v27 value at r_ex of the MW, sqrt(K_u/(sigma*^2 rho)) = {np.sqrt(KU/(SIGS**2*RHO_REX_MW))/KPC:.3g} kpc")
p("K_A = 0 where rho = 0 : beyond r_ex the state field has neither stiffness nor inertia ; the wall sits inside the charge, thin.")

# ---------- (e) latent heat as an internal energy splitting ----------
p("\n== (e) latent heat read as the internal splitting of the quantum: m sigma*^2 ==")
for m_eV in [6e-3, 1.2e-2]:
    p(f"m = {m_eV:g} eV: m sigma*^2 = {m_eV*(SIGS/C)**2:.3g} eV  (sigma*^2/c^2 = {(SIGS/C)**2:.3g}) ; eps_p = 5.6e-4 eV")

# ---------- (f) dynamics of the internal spinor: Berry vs inertia ----------
p("\n== (f) NR dynamics of the internal state: Berry term hbar n lam dphi/dt vs inertia (hbar^2 n/(m c^2)) (du/dt)^2 ==")
p("ratio inertia/Berry ~ hbar omega/(m c^2) << 1 : first-order (magnon-like) dynamics, omega = hbar k^2/2m ; front speed c via the full KG term")
for m_eV, r in [(1e-2, 1e-22), (1e-2, RHO_REX_MW), (1e-2, 1e8 * MSUN_KPC3)]:
    n = r / mass_kg(m_eV)
    sB = HBAR * n / 2
    I_A = HBAR**2 * n / (4 * mass_kg(m_eV) * C**2)       # K_A/(pi^2 c^2)
    b = sB**2 / (2 * I_A * PI0)
    p(f"m = {m_eV} eV, rho = {r:.3g}: s_B = hbar n/2 = {sB:.3g} J s m^-3 ; I_A = K_A/(pi^2 c^2) = {I_A:.3g} ; "
      f"b = s_B^2/(2 I_A Pi0) = rho c^2/(2 Pi0) = {b:.3g} (check {r*C**2/(2*PI0):.3g})")
    p(f"   gyroscopic stabilisation of the pole lambda=0 while the gain |E'| < s_B^2/(2 I_A) = rho c^2/2 ; "
      f"latent-heat gain sigma*^2 rho / (rho c^2/2) = {2*SIGS**2/C**2:.3g} -> pole never destabilised (1227 criterion) [D]")
open('v2_candA_out.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
