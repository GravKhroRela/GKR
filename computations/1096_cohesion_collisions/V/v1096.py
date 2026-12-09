"""Study 1096 - independent verification (V).
Rotor cohesion as contact collisions of the charge: numbers for T1c, T2, T3."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import zeta

# SI constants
G = 6.674e-11; hbar = 1.0546e-34; c = 2.998e8; kB = 1.381e-23
eV = 1.783e-36            # kg per eV/c^2
kpc = 3.0857e19; pc = kpc / 1e3; Msun = 1.989e30
Gyr = 3.156e16; tH = 13.8 * Gyr
kappa = 0.1 * kpc**2
cm2g = 0.1                # 1 cm^2/g in m^2/kg
rho_pc = Msun / pc**3     # 1 Msun/pc^3 in kg/m^3

def a_scat(m_eV, lam=1.0):
    m = m_eV * eV
    return G * kappa * lam**3 * m**3 / hbar**2

def sig_m(m_eV, lam=1.0):
    return 8 * np.pi * a_scat(m_eV, lam)**2 / (m_eV * eV)   # m^2/kg

# ---------- T1: numerical check of the identity on a periodic box ----------
def check_identity(N=64, L=1.0, seed=1):
    rng = np.random.default_rng(seed)
    k = 2 * np.pi * np.fft.fftfreq(N, d=L / N)
    KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
    K2 = KX**2 + KY**2 + KZ**2
    rho = rng.normal(size=(N, N, N)); rho -= rho.mean()
    rk = np.fft.fftn(rho)
    # smooth it
    rk *= np.exp(-K2 / (2 * (2 * np.pi * 6)**2))
    phik = np.where(K2 > 0, -rk / np.where(K2 > 0, K2, 1), 0)
    Ks = [KX, KY, KZ]
    lhs = 0.0
    for i in range(3):
        for j in range(3):
            dij = np.real(np.fft.ifftn(-Ks[i] * Ks[j] * phik))
            lhs += np.sum(dij**2)
    lap = np.real(np.fft.ifftn(-K2 * phik))
    r = np.real(np.fft.ifftn(rk))
    return lhs, np.sum(lap**2), np.sum(r**2)

def check_sphere_boundary():
    """Spherical top-hat excess in a ball of radius R: compare int_ball |D^2 phi|^2
    with int_ball (Lap phi)^2 - 8 pi R phi'(R)^2."""
    R = 1.0; r = np.linspace(1e-6, R, 200001)
    rho = np.where(r < 0.5, 1.0, 0.0) - 0.125     # mean over ball = 0 -> phi'(R)=0
    rho2 = np.where(r < 0.5, 1.0, 0.0)              # nonzero net excess
    out = []
    for rh in (rho, rho2):
        Menc = np.concatenate([[0], np.cumsum(0.5 * (rh[1:] * r[1:]**2 + rh[:-1] * r[:-1]**2) * np.diff(r))])
        dphi = Menc / r**2
        d2phi = rh - 2 * dphi / r
        hess2 = d2phi**2 + 2 * (dphi / r)**2
        lap2 = rh**2
        I_h = np.trapezoid(4 * np.pi * r**2 * hess2, r)
        I_l = np.trapezoid(4 * np.pi * r**2 * lap2, r)
        out.append((I_h, I_l, I_l - 8 * np.pi * R * dphi[-1]**2))
    return out

print("T1 identity, periodic box: sum|D2phi|^2, sum(Lap phi)^2, sum rho^2 =", check_identity())
for o in check_sphere_boundary():
    print("T1 ball: int|D2phi|^2=%.6f  int(Lap)^2=%.6f  int(Lap)^2-8piR phi'^2=%.6f" % o)

# ---------- T1c / T2 table ----------
v150 = 150e3
print("\n m(eV)   a(m)       lambda_dB(m)  k a      sigma/m(cm2/g)  sigma/m unitarity-capped")
for m_eV in [1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 1.8]:
    m = m_eV * eV; a = a_scat(m_eV)
    lam_dB = 2 * np.pi * hbar / (m * v150)
    k = m * v150 / (2 * hbar)               # relative momentum, reduced mass m/2
    s = sig_m(m_eV)
    s_cap = 8 * np.pi * a**2 / (1 + (k * a)**2) / m
    print(f"{m_eV:7.0e} {a:10.3e} {lam_dB:10.3e} {k*a:10.3e} {s/cm2g:12.3e} {s_cap/cm2g:12.3e}")
print("sigma/m = %.3e (m/eV)^5 cm^2/g" % (sig_m(1.0) / cm2g))

# thermalisation radius in SIS: rho(r) = V^2/(4 pi G r^2); rho (s/m) v tH = 1
def r_th(m_eV, V, v):
    return np.sqrt(V**2 * sig_m(m_eV) * v * tH / (4 * np.pi * G))

def m_min(r_target, V, v):
    s_need = 4 * np.pi * G * r_target**2 / (V**2 * v * tH)
    return (s_need / sig_m(1.0))**0.2, s_need

print("\nT2 thermalisation radius (kpc), no Bose enhancement")
for V in (200e3, 50e3):
    vrel = 4 / np.sqrt(np.pi) * V / np.sqrt(2)
    for m_eV in [3e-4, 1e-3, 3e-3, 1e-2, 0.1, 1.0]:
        print(f"V={V/1e3:.0f} m={m_eV:.0e}: v=V/sqrt2 -> {r_th(m_eV,V,V/np.sqrt(2))/kpc:10.3g}; v=V -> {r_th(m_eV,V,V)/kpc:10.3g}; v=<vrel>=1.6V -> {r_th(m_eV,V,vrel)/kpc:10.3g}")
for V, R in ((200e3, 300 * kpc), (50e3, 100 * kpc)):
    for lab, v in (("V/sqrt2", V / np.sqrt(2)), ("V", V), ("<vrel>", 4 / np.sqrt(np.pi) * V / np.sqrt(2))):
        mm, s = m_min(R, V, v)
        print(f"m_min (V={V/1e3:.0f}, r={R/kpc:.0f} kpc, v={lab}) = {mm:.3e} eV  (sigma/m = {s/cm2g:.3g} cm2/g)")

print("\nMean free path at rho=0.01 Msun/pc^3")
for m_eV in [1e-3, 3e-3, 1e-2, 0.1, 1.0, 1.8]:
    l = 1 / (0.01 * rho_pc * sig_m(m_eV))
    print(f"m={m_eV:.0e} eV: l = {l/kpc:.3e} kpc = {l:.3e} m")

# ---------- T3: degeneracy ----------
z32, z52 = zeta(1.5), zeta(2.5)
def T_BEC(rho, m_eV):
    m = m_eV * eV; n = rho / m
    return 2 * np.pi * hbar**2 / (m * kB) * (n / z32)**(2 / 3)

def local_fn(rho, m_eV, e):
    """Fixed energy per unit mass e (velocity^2): ideal Bose gas below Tc,
    U/N = (3/2)(z52/z32) kT (T/Tc)^{3/2}. Returns T, Tc, f_n."""
    m = m_eV * eV; Tc = T_BEC(rho, m_eV)
    # (3/2)(z52/z32) (kT/m) (T/Tc)^1.5 = e
    T = (e * m / (1.5 * z52 / z32 * kB) * Tc**1.5)**(1 / 2.5)
    if T >= Tc:   # not degenerate: classical
        T = e * m / (1.5 * kB); return T, Tc, 1.0
    return T, Tc, (T / Tc)**1.5

Gpc = G  # SI
rho_bar = 0.12 / 0.674**2 * 3 * (100e3 / 3.0857e22 * 0.674)**2 / (8 * np.pi * G) * 0.674**2 / 0.674**2
# simpler: Omega_c h^2 = 0.12 -> rho = 0.12 * 1.8785e-26 kg/m^3
rho_bar = 0.12 * 1.8785e-26
rho_dom = 12.6 * rho_bar
print("\nrho_bar_c = %.3e Msun/pc^3 ; rho_dom = %.3e Msun/pc^3" % (rho_bar / rho_pc, rho_dom / rho_pc))

sstar = 248e3
def T3(V, with_latent):
    sig2 = V**2 / 2
    e = 1.5 * sig2 + (sstar**2 if with_latent else 0)
    return e
for V in (200e3,):
    for lat in (False, True):
        e = T3(V, lat)
        print(f"\nT3 V={V/1e3:.0f} km/s, latent={lat}: e = {e/1e6:.3g} (km/s)^2")
        print(" m(eV)   rho(Msun/pc3)  T_BEC(K)    T_eq(K)    f_n=(T/Tc)^1.5   sqrt(kT/m) km/s")
        for m_eV in [1e-3, 1e-2, 0.1, 1.0, 1.8]:
            for rho in (1e-2, 1e-4):
                T, Tc, fn = local_fn(rho * rho_pc, m_eV, e)
                print(f" {m_eV:6.0e} {rho:8.0e} {Tc:11.3e} {T:11.3e} {fn:11.3e} {np.sqrt(kB*T/(m_eV*eV))/1e3:11.3e}")

# global equilibrium: one T, normal density saturated & uniform rho_n = m z32 (m k T/2pi hbar^2)^1.5
# energy closure on the whole domain: (3/2)(z52/z32) theta rho_n = rho_dom e   (theta = kT/m)
def global_eq(m_eV, e, rhoD=rho_dom):
    m = m_eV * eV
    C = z32 * m**4 / (2 * np.pi * hbar**2)**1.5
    theta = (rhoD * e / (1.5 * z52 / z32 * C))**0.4
    rho_n = C * theta**1.5
    return theta, rho_n

print("\nT3 global: uniform normal density, r* where rho_law(r*) = rho_n (V=200)")
V = 200e3
Rd = np.sqrt(3 * V**2 / (4 * np.pi * G * rho_dom))
print("SIS domain radius with mean 12.6 rho_bar: %.0f kpc" % (Rd / kpc))
for lat in (False, True):
    e = T3(V, lat)
    for m_eV in [1e-3, 3e-3, 1e-2, 0.1, 1.0, 1.8]:
        th, rn = global_eq(m_eV, e)
        rstar = V / np.sqrt(4 * np.pi * G * rn)
        print(f" latent={lat!s:5} m={m_eV:6.0e}: rho_n={rn/rho_pc:9.3e} Msun/pc3 (rho_n/rho_dom={rn/rho_dom:8.2e}), "
              f"sqrt(kT/m)={np.sqrt(th)/1e3:9.3e} km/s, r*={rstar/kpc:9.3e} kpc")
    # m such that r* = 300 kpc
    f = lambda lm: np.log(V / np.sqrt(4 * np.pi * G * global_eq(10**lm, e)[1]) / (300 * kpc))
    lm = brentq(f, -8, 2)
    print(f"  m for r*=300 kpc: {10**lm:.3e} eV (r* ∝ m^-4/5)")
