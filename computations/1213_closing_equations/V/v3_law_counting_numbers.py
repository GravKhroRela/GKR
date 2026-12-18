"""V-1213 / Q2, Q4: single counting of the mass, Tully-Fisher, plateau approach, orders of magnitude.

Units for the law part: a0 = 1, G = 1, M_b = 1 (r_M = 1).  Charge at rest, lambda = 1, kappa = 0:
   calV'(q) = g_b  (support = self-gravity + calV'),  g = g_b + q,  M_c(<r) = q r^2 / G  (Gauss: charge = phantom).
"""
import numpy as np
from scipy.optimize import brentq

def q_of_gb(g):
    f = lambda t: 2*t**2*(2-t)/(1-t) - g
    t = brentq(f, 0.0, 1-1e-15, xtol=1e-16, rtol=1e-15)
    return t*(2-t)

# --- law: parametric form of the article vs calV'(q) = g_b --------------------------------------------
B = 6.0
for y in (1e-3, 0.05, 0.3, 2.0):
    D = y*(np.sqrt(1+9*y*y) - 3*y)
    gN, g = 2*B*(y - D), B*(2*y - D)
    q = q_of_gb(gN)
    print(f"law check y={y:<6}: g(param) = {g:.10f}  g_b + q(calV') = {gN+q:.10f}")

# --- Tully-Fisher and the 5/8 coefficient (point mass M_b = 1) ----------------------------------------
print("\n r/r_M    V^4/(G M_b a0)   (V^2 - Vf^2) r/(G M_b)   M_c(<r)/M_b   (Vf^2 r/G - 3/8 M_b)/M_b   'direct add' V^4/(G a0 (M_b+M_c))")
for r in (10, 100, 1e3, 1e4, 1e5):
    gb = 1/r**2
    q = q_of_gb(gb)
    V2 = (gb + q)*r
    Mc = q*r**2
    print(f" {r:8.0e}   {V2**2:.8f}        {(V2-1.0)*r:.6f}            {Mc:10.4f}     {r - 3/8:10.4f}          {V2**2/(1+Mc):.3e}")
print(" -> V^4 -> G M_b a0 while M_c(<r) grows ~ r: the gravitating mass is M_b + M_c (Newton, single counting),")
print("    and TF holds with M_b only because the law fixes M_c; 'adding' M_c to the TF source would count it twice.")

# --- orders of magnitude (SI) ------------------------------------------------------------------------
c = 2.99792458e8; G = 6.674e-11; Msun = 1.989e30; kpc = 3.0857e19
a0 = 1.132e-10; sig = 248e3
print("\n(sigma*/c)^2 =", (sig/c)**2, " -> latent-heat mass defect / WEP offset of the charge in polarised phase")
for V in (100e3, 200e3, 300e3):
    print(f"V = {V/1e3:.0f} km/s : polarisation energy / rest energy of the charge ~ V^2/(2c^2) = {V**2/(2*c**2):.2e}")
r = 10*kpc
print("near saturation q ~ a0 at r = 10 kpc: calU1(a0)/(4piG) / (rho_c c^2) with rho_c ~ a0/(2 pi G r):",
      (13/6*a0**2/(4*np.pi*G))/((a0/(2*np.pi*G*r))*c**2))

# --- khronometric couplings ---------------------------------------------------------------------------
for alpha in (3e-6, 5e-6):
    lam = alpha/(1-2*alpha)
    GN_out = 1/(1-alpha/2)                       # G_N / G outside domains (alpha_hat = alpha)
    ah_in = 2*lam/(1+4*lam)                      # completion, lambda = 1, scales >> l_Psi
    GN_in = 1/(1-ah_in/2)
    Gcos = 1/(1+1.5*lam)
    print(f"\nalpha = {alpha:.0e}: lam_kh = {lam:.6e}; alpha_hat(domain) = {ah_in:.6e} ; lam_eff = {2*lam:.6e}; "
          f"alpha_hat/(1-2 alpha_hat) = {ah_in/(1-2*ah_in):.6e} (alpha2 = 0 condition kept)")
    print(f"   G_N/G out = {GN_out:.8f}, in domain = {GN_in:.8f}, ratio in/out - 1 = {GN_in/GN_out-1:.2e}")
    print(f"   G_cos/G_N = {Gcos/GN_out:.8f} (1-2alpha = {1-2*alpha:.8f}) ;  G_cos/G = {Gcos:.8f}")
    eps = 1/GN_in - 1
    print(f"   if the postulate uses bare G: eps = G/G_N(domain) - 1 = {eps:.2e} (threshold of 1211: 1.35e-4)")
    rho = 1e-22                                  # kg/m^3, typical galactic charge density
    print(f"   long-wavelength growth time 1/sqrt(4 pi G rho |eps|) for rho = 1e-22 kg/m^3: "
          f"{1/np.sqrt(4*np.pi*G*rho*abs(eps))/3.156e16:.0f} Gyr ; non-convex zone q < |eps| a0 = {abs(eps)*a0:.1e} m/s^2")
    Mmw = 1e12*Msun
    print(f"   radius where the MW field (1e12 Msun) drops to |eps| a0: {np.sqrt(G*Mmw/(abs(eps)*a0))/kpc/1e3:.1f} Mpc")
