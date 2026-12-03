"""V-833 Partie I : inventaire cosmologique (Planck 2018 plat, matière + Λ ; rayonnement négligé)."""
import numpy as np
from scipy.integrate import quad
G = 6.674e-11; CL = 2.998e8; MPC = 3.0857e22; A0 = 1.132e-10; B = 6 * A0
H0 = 67.4e3 / MPC; OM, OL, OB, OC = 0.315, 0.685, 0.049, 0.264
GYR = 3.15576e16
E = lambda z: np.sqrt(OM * (1 + z)**3 + OL)
rc0 = 3 * H0**2 / (8 * np.pi * G); rhoL = OL * rc0; Lam = 3 * OL * H0**2 / CL**2
def Om(z): return OM * (1 + z)**3 / E(z)**2
def OLz(z): return OL / E(z)**2
def q(z): return 0.5 * Om(z) - OLz(z)
def Dgr(z):  # croissance linéaire exacte (Heath), normalisée D(0)=1
    a = 1 / (1 + z)
    f = lambda a: quad(lambda x: 1 / (x * E(1 / x - 1))**3, 0, a)[0]
    return (2.5 * OM * E(z) * f(a)) / (2.5 * OM * f(1.0))
def fexact(z, h=1e-4):
    a = 1 / (1 + z); D = lambda a: Dgr(1 / a - 1)
    return (np.log(D(a * (1 + h))) - np.log(D(a * (1 - h)))) / (np.log(1 + h) - np.log(1 - h))
def age(z): return quad(lambda zz: 1 / ((1 + zz) * E(zz)), z, np.inf)[0] / H0 / GYR
print(f"H0 = {H0:.4e} s^-1 ; c H0 = {CL*H0:.4e} m/s² ; c H0/2π = {CL*H0/2/np.pi:.4e} ; a0 = {A0:.4e} ; a0/(cH0/2π) = {A0/(CL*H0/2/np.pi):.4f}")
print(f"B = 6 a0 = {B:.4e} ; B/(c H0) = {B/(CL*H0):.4f} ; 2π a0/(c H0) = {2*np.pi*A0/(CL*H0):.4f}")
print(f"Λ = {Lam:.4e} m^-2 ; c² sqrt(Λ/3) = c H0 sqrt(Ω_Λ) = {CL**2*np.sqrt(Lam/3):.4e} ; a0/(c²√(Λ/3)) = {A0/(CL**2*np.sqrt(Lam/3)):.4f} ; 2π a0/(c²√(Λ/3)) = {2*np.pi*A0/(CL**2*np.sqrt(Lam/3)):.4f}")
print(f"ρ_Λ = {rhoL:.4e} kg/m³ ; ρ_crit,0 = {rc0:.4e}")
zeq = (OL / OM)**(1 / 3) - 1; zq = (2 * OL / OM)**(1 / 3) - 1
print(f"égalité matière–Λ : z = {zeq:.4f} (âge {age(zeq):.2f} Gyr) ; q = 0 : z = {zq:.4f} (âge {age(zq):.2f} Gyr) ; âge(0) = {age(0):.2f} Gyr")
print("\n| z | âge [Gyr] | H [km/s/Mpc] | c H [m/s²] | cH/a0 | cH/(2π a0) | ρ_crit [kg/m³] | ρ̄_m [kg/m³] | ρ̄_m/ρ_Λ | Ω_m(z) | Ω_Λ(z) | q | f≈Ω_m^0,55 | f exact | D(z)/D(0) | D·(1+z) |")
print("|" + "---|" * 16)
for z in [5, 2, 1, zq, 0.3, 0.2, 0]:
    Hz = H0 * E(z); D = Dgr(z)
    print(f"| {z:.3g} | {age(z):.2f} | {67.4*E(z):.1f} | {CL*Hz:.3e} | {CL*Hz/A0:.2f} | {CL*Hz/(2*np.pi*A0):.3f} | {rc0*E(z)**2:.3e} | {OM*rc0*(1+z)**3:.3e} | {OM*(1+z)**3/OL:.3g} | {Om(z):.3f} | {OLz(z):.3f} | {q(z):+.3f} | {Om(z)**0.55:.3f} | {fexact(z):.3f} | {D:.3f} | {D*(1+z):.3f} |")
# arrêt de la croissance : D/a relatif à EdS
print("\nfreinage de la croissance : D(1+z)/[D(1+z)]_{z=100} :")
ref = Dgr(100) * 101
for z in [5, 2, 1, zq, 0.3, 0.2, 0]: print(f"  z = {z:.3g} : {Dgr(z)*(1+z)/ref:.3f}")
for ft in [0.9, 0.8, 0.7]:
    from scipy.optimize import brentq
    print(f"  f exact = {ft} à z = {brentq(lambda z: fexact(z)-ft, 0, 10):.3f}")
