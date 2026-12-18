"""Q3: external-field effect for wide binaries, AQUAL form div[mu(a) grad Phi] = 4 pi G rho (verifier V, 1208)."""
import numpy as np
from hybrid_model import A0, mu, logslope_mu, mu_simple, mu_mcgaugh, logslope, a_of_gN

def report(label, mu_e, L_e):
    """Exact EFE-dominated AQUAL point-mass solution (linearised about g_e):
    mu_e[lap_perp + (1+L_e) d_z^2] phi = 4 pi G rho  ->  phi = -GM / (mu_e r sqrt(1 + L_e sin^2 theta)),
    theta measured from the external-field axis. Radial force factor ranges over
    [1/(mu_e sqrt(1+L_e)) (perpendicular), 1/mu_e (along g_e)]."""
    perp = 1/(mu_e*np.sqrt(1 + L_e)); along = 1/mu_e
    prot_low = 1/(mu_e*(1 + L_e))
    th = np.linspace(0, np.pi, 200001)
    w = np.sin(th)
    avg = np.trapezoid(w/np.sqrt(1 + L_e*np.sin(th)**2), th)/np.trapezoid(w, th)/mu_e
    print(f"{label:28s} mu_e={mu_e:.4f} L_e={L_e:.4f}  G_eff/G in [{perp:.3f}, {along:.3f}]  "
          f"sky-avg={avg:.3f}  v-boost in [{np.sqrt(perp):.3f}, {np.sqrt(along):.3f}]  (protocol low bound 1/(mu(1+L))={prot_low:.3f})")

for ge in [1.8, 1.5, 2.2]:
    print(f"\n--- external total acceleration g_e = {ge} a0 (interpreted as |grad Phi| = a) ---")
    a = ge*A0
    report("hybrid (lambda=1)", mu(a), logslope_mu(a))
    report("simple mu=x/(1+x)", mu_simple(ge), logslope(mu_simple, ge))
    report("McGaugh/RAR", mu_mcgaugh(ge), logslope(mu_mcgaugh, ge))
    report("'standard' x/sqrt(1+x^2)", ge/np.sqrt(1 + ge**2), logslope(lambda x: x/np.sqrt(1 + x*x), ge))

# Alternative reading: g_e = 1.8 a0 is the Newtonian (baryonic) field
print("\n--- if instead g_N,e = 1.8 a0 (baryonic) ---")
a = a_of_gN(1.8*A0)
print(f"hybrid: a_e = {a/A0:.3f} a0"); report("hybrid (lambda=1)", mu(a), logslope_mu(a))

# Shape check: hybrid mu(x) vs simple and McGaugh over a range
print("\n x=a/a0   mu_hyb   mu_simple  mu_McG   L_hyb   L_simple  L_McG")
for x in [0.1, 0.3, 1, 1.8, 3, 10, 30, 100]:
    print(f" {x:6.2f}  {mu(x*A0):.4f}   {mu_simple(x):.4f}    {mu_mcgaugh(x):.4f}   {logslope_mu(x*A0):.4f}  {logslope(mu_simple, x):.4f}    {logslope(mu_mcgaugh, x):.4f}")

# Isolated deep-MOND limit for reference (no EFE): boost g/gN at gN = 0.1 a0
for x in [0.1, 0.3, 1.0]:
    a = a_of_gN(x*A0); print(f"isolated: gN={x} a0 -> a/gN = {a/(x*A0):.3f}")

# numerical check of the EFE Green function: solve mu_e[(d_x^2+d_y^2) + (1+L) d_z^2] phi = delta via FFT on a grid
mu_e, L = mu(1.8*A0), logslope_mu(1.8*A0)
N = 128; Lbox = 1.0
k = 2*np.pi*np.fft.fftfreq(N, d=Lbox/N)
KX, KY, KZ = np.meshgrid(k, k, k, indexing='ij')
den = mu_e*(KX**2 + KY**2 + (1 + L)*KZ**2); den[0, 0, 0] = 1.0
rho_k = np.ones_like(den)  # unit point source
phi_k = -rho_k/den; phi_k[0, 0, 0] = 0
phi = np.real(np.fft.ifftn(phi_k))*N**3/Lbox**3  # continuous Green function (unit source)
h = Lbox/N; i0 = 0; m = 8
# derivative along x (perpendicular) and z (along g_e) at distance m cells; compare to Newtonian -1/(4 pi r)
def grad(arr_line):
    return (arr_line[m + 1] - arr_line[m - 1])/(2*h)
fx = grad(phi[:, 0, 0]); fz = grad(phi[0, 0, :])
fN = 1/(4*np.pi*(m*h)**2)
print(f"\nFFT check (periodic box, r = {m} cells): force_z/force_N = {fz/fN:.3f} (expect 1/mu_e = {1/mu_e:.3f}), "
      f"force_x/force_N = {fx/fN:.3f} (expect 1/(mu_e sqrt(1+L)) = {1/(mu_e*np.sqrt(1+L)):.3f})")
# same grid, isotropic Newtonian operator (mu=1, L=0) to remove the discretisation bias
den0 = KX**2 + KY**2 + KZ**2; den0[0, 0, 0] = 1.0
p0k = -1/den0; p0k[0, 0, 0] = 0
phi0 = np.real(np.fft.ifftn(p0k))*N**3/Lbox**3
f0 = grad(phi0[0, 0, :])
print(f"grid-normalised: force_z/force_N(grid) = {fz/f0:.3f} (1/mu_e = {1/mu_e:.3f}); "
      f"force_x/force_N(grid) = {fx/f0:.3f} (1/(mu_e sqrt(1+L)) = {1/(mu_e*np.sqrt(1+L)):.3f}; protocol 1/(mu_e(1+L)) = {1/(mu_e*(1+L)):.3f})")
