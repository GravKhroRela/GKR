# 1267 / V — v2 : chiffres « gravitons » (Dvali–Gomez), Kaup, khronon, élasticité.
import numpy as np
G, c, hb = 6.67430e-11, 2.99792458e8, 1.054571817e-34
Msun, kpc, Mpc, eV = 1.98892e30, 3.0857e19, 3.0857e22, 1.602176634e-19
MP = np.sqrt(hb*c/G); lP = np.sqrt(hb*G/c**3); EP_GeV = MP*c**2/eV/1e9
a0 = 1.132e-10
H0 = 67.4e3/Mpc
print(f"M_P = {MP:.4e} kg, l_P = {lP:.4e} m, E_P = {EP_GeV:.4e} GeV")

def DG(M, R):
    N = (M/MP)**2          # Dvali–Gomez : N = M r_g / hbar = (M/M_P)^2, independant de R
    alpha = (lP/R)**2      # couplage a la longueur d'onde R
    return N, alpha, N*alpha, (G*M/(c**2*R))**2

print("\n=== 1. Dvali–Gomez : N, alpha, alpha N = (GM/c^2 R)^2 (hbar s'elimine) ===")
Mb = 6e10*Msun
rM = np.sqrt(G*Mb/a0); Vf = (G*Mb*a0)**0.25
print(f"Voie lactee : M_b = 6e10 Msun, r_M = {rM/kpc:.2f} kpc, V_f = (G M_b a0)^(1/4) = {Vf/1e3:.1f} km/s")
cases = []
cases.append(("baryons a r_M", Mb, rM))
R = 400*kpc; cases.append(("halo plat a 400 kpc (M = V_f^2 R/G)", Vf**2*R/G, R))
RH = c/H0; MH = 4*np.pi/3*(3*H0**2/(8*np.pi*G))*RH**3
cases.append(("sphere de Hubble (rho_crit, R=c/H0)", MH, RH))
cases.append(("trou noir 10 Msun a R=2GM/c^2", 10*Msun, 2*G*10*Msun/c**2))
for name, M, R in cases:
    N, al, aN, chk = DG(M, R)
    print(f"{name:40s} M={M/Msun:9.3e} Msun  N={N:9.3e}  alpha={al:9.3e}  alphaN={aN:9.3e}  (GM/c2R)^2={chk:9.3e}")
print(f"(V_f/c)^4 = {(Vf/c)**4:.3e} = G M_b a0/c^4 = {G*Mb*a0/c**4:.3e}")
HL = H0*np.sqrt(0.6847)
print(f"a0/(c H_Lambda) = {a0/(c*HL):.4f} ; 1/sqrt(24) = {1/np.sqrt(24):.4f} (surface gravity de Sitter = c H_Lambda)")

print("\n=== 2. La charge : couplage des rotors g_r^2/4pi = G m^2/hbar c = alpha_DG(lambda = hbar/mc) ; Kaup ===")
for mc2 in [1.0, 2.5, 3.0]:
    m = mc2*eV/c**2
    aG = G*m**2/(hb*c)
    lam = hb/(m*c)
    aDG = (lP/lam)**2
    MK = 0.633*MP**2/m        # masse maximale de Kaup (bosons sans auto-interaction), coefficient de memoire
    NK = MK/m
    Mc = 1e12*Msun
    print(f"mc2={mc2} eV : G m^2/hbar c = {aG:.3e}  alpha_DG(hbar/mc) = {aDG:.3e}  hbar/mc = {lam*1e6:.3f} um")
    print(f"     Kaup : M_K = 0.633 M_P^2/m = {MK:.3e} kg = {MK/Msun:.3e} Msun ; N_K alpha = {NK*aG:.3f} ; rayon ~ 2GM_K/c^2 x qq = {2*G*MK/c**2*1e6:.3f} um")
    print(f"     charge galactique 1e12 Msun : alpha N_c = {Mc/m*aG:.3e} (>> 1 : pas un condensat critique au sens DG)")

print("\n=== 3. Khronon : echelle de Horava M_* <~ sqrt(alpha) M_P (BPS 2010, Phys.Lett.B 688, 350) ===")
for al in [3e-6, 5e-6]:
    Ms = np.sqrt(al)*EP_GeV
    Lstar = hb*c/(Ms*1e9*eV)
    print(f"alpha={al:g}: sqrt(alpha) M_P = {Ms:.3e} GeV ; hbar c/M_* = {Lstar:.3e} m = {Lstar/lP:.0f} l_P ; 1/alpha = {1/al:.2e} ; kappa_l = pi alpha = {np.pi*al:.2e}")

print("\n=== 4. Solide elastique isotrope : c_L = c_T ? ===")
mu = 1.0
lamL = -mu  # c_L^2 = (lam+2mu)/rho = c_T^2 = mu/rho  =>  lam = -mu
K = lamL + 2*mu/3
print(f"lam_Lame = {lamL}, mu = {mu}  =>  module de compression K = {K:.4f} mu (<0 : instable) ; c_L/c_T usuel (nu=1/4) = {np.sqrt((0.25*2*mu/(1-2*0.25)+2*mu)/mu):.3f}")

print("\n=== 5. Graphene et 3He : ordres de grandeur (de memoire) ===")
vF_gr = 1.0e6; vph_gr = 2.1e4
print(f"graphene : v_ph/v_F ~ {vph_gr/vF_gr:.3f} ; GKR : c_GW = c_kh = c, pas de vitesse de Dirac (spectre interne)")

print("\n=== 3bis. Meme echelle avec la masse de Planck reduite M_P/sqrt(8 pi) (convention probable de BPS) ===")
for al in [3e-6, 5e-6]:
    Ms = np.sqrt(al)*EP_GeV/np.sqrt(8*np.pi)
    Lstar = hb*c/(Ms*1e9*eV)
    print(f"alpha={al:g}: sqrt(alpha) M_P,red = {Ms:.3e} GeV ; hbar c/M_* = {Lstar:.3e} m = {Lstar/lP:.0f} l_P")

print("\n=== 6. Largeur de bande : UV (graphene) contre IR (GKR) ===")
L_band = c**2/a0
Lam = 3*HL**2/c**2
print(f"c^2/a0 = {L_band:.3e} m = {L_band/Mpc/1e3:.1f} Gpc = {L_band/(c/HL):.3f} c/H_Lambda (sqrt24 = {np.sqrt(24):.3f})")
print(f"Lambda = {Lam:.3e} m^-2 ; Lambda l_P^2 = {Lam*lP**2:.3e} ; pas v27 d = sqrt(pi) l_P/sqrt(kappa_l) : d/L_band (kappa_l=1) = {np.sqrt(np.pi)*lP/L_band:.3e}")
a_gr = 1.42e-10*np.sqrt(3); t = 2.7  # graphene : maille 2.46 A, saut t ~ 2.7 eV (de memoire)
print(f"graphene : v_F = 3 t a_cc / 2 hbar = {3*t*eV*1.42e-10/(2*hb):.3e} m/s (a_cc = 1.42 A, t = 2.7 eV, de memoire) ; largeur 6t = {6*t:.1f} eV")

print("\n=== 7. Vent du cristal : effet de referentiel |alpha_1| w^2/c^2, w = 370 km/s (CMB) ===")
for al in [3e-6, 5e-6]:
    print(f"alpha={al:g}: |alpha_1| (w/c)^2 = {4*al*(370e3/c)**2:.2e}")
