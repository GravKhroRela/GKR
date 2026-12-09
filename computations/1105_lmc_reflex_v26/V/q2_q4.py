# Q2: transparency window; Bose enhancement orders of magnitude.
# Q4: best allowed retention with the u=0 boundary layer (lambda<1 near R_J).
import numpy as np, sys
sys.path.insert(0, '/home/claude/gkr/dossier_1105/V')
from scipy.optimize import brentq
G = 4.30091e-6; a0 = 1.132e-10*3.0857e19/1e6
Msun_g = 1.989e33; kpc_cm = 3.0857e21
SIG = lambda m: 1.48e15*m**5          # sigma/m in cm^2/g, m in eV (lambda=1)
def m_of(sig): return (sig/1.48e15)**0.2
import importlib.util
spec = importlib.util.spec_from_file_location("q1", "/home/claude/gkr/dossier_1105/V/q1_retention.py")
# re-define what we need (avoid re-running the orbit)
def Mexp(r, M, Rd): x = r/Rd; return M*(1 - (1+x)*np.exp(-x))
def Mb_LMC(r): return Mexp(r, 2.7e9, 1.5) + Mexp(r, 0.6e9, 2.5)
def gb_LMC(r): return G*Mb_LMC(r)/r**2
def q_of_gb(g): t = brentq(lambda t: 2*a0*t*t*(2-t)/(1-t) - g, 1e-14, 1-1e-12); return a0*t*(2-t)
def q_LMC(r): return q_of_gb(gb_LMC(r))
def rho_c(rfun_q, r, h=1e-3):   # charge density from q(r): rho = d(q r^2)/dr /(4 pi G r^2)
    f = lambda x: rfun_q(x)*x**2
    return (f(r*(1+h)) - f(r*(1-h)))/(2*r*h)/(4*np.pi*G*r**2)
print("=== Q2: optical depth of the LMC charge to the MW charge ===")
for rt in [6.0, 7.5]:
    # projected column of LMC charge (sphere truncated at rt)
    rr = np.linspace(1e-3, rt, 4000); rho = np.array([rho_c(q_LMC, r) for r in rr])
    def Sigma(b):
        z = np.sqrt(np.maximum(rr**2 - b**2, 0)); m = rr > b
        return 2*np.trapezoid(rho[m]*rr[m]/np.sqrt(rr[m]**2 - b**2 + 1e-12), rr[m]) if m.sum() > 2 else 0
    Mc = np.trapezoid(4*np.pi*rr**2*rho, rr)
    S_mean = Mc/(np.pi*rt**2); S_half = Sigma(0.5*rt); S_c = Sigma(0.3)
    conv = Msun_g/kpc_cm**2
    for lab, S in [("mean", S_mean), ("b=r_t/2", S_half), ("b=0.3 kpc", S_c)]:
        sig1 = 1/(S*conv)
        print(f"r_t={rt}: M_c={Mc:.2e}  Sigma_{lab:9s}={S:.2e} Msun/kpc^2 = {S*conv:.3e} g/cm^2 -> tau=1 at sigma/m={sig1:.1f} cm2/g, m={m_of(sig1):.2e} eV")
# MW charge swept by the LMC charge along the infall (MW M_b = 6e10 law charge)
def gb_MW(r): return G*6e10*r**2/(r+3.)**2/r**2
def q_MW(r): return q_of_gb(gb_MW(r))
print(f"MW law: Vc(50)={np.sqrt((gb_MW(50)+q_MW(50))*50):.0f} km/s, rho_c(50)={rho_c(q_MW,50):.2e} Msun/kpc^3")
# straight-in path from 300 kpc to 50 kpc (radial projection of orbit, path ~ 1.3 x radial)
rr = np.linspace(50, 300, 500); col = 1.3*np.trapezoid([rho_c(q_MW, r) for r in rr], rr)
sig1 = 1/(col*Msun_g/kpc_cm**2)
print(f"swept MW charge column 300->50 kpc: {col:.2e} Msun/kpc^2 -> one collision per LMC quantum at sigma/m={sig1:.1f}, m={m_of(sig1):.2e} eV")

print("\nthermalisation thresholds (1096, no Bose): MW to 300 kpc m>=2.4-2.9e-3; dwarf domain m>=4e-3 eV;")
print("1101 fluid stopping/fusion: m>=5e-3 to 1e-2 eV.  sigma/m ratio (4e-3/2e-3)^5 =", (4e-3/2e-3)**5)

print("\n=== Q2: Bose occupation numbers ===")
hbar_c = 1.9733e-5   # eV cm
def occupation(rho_Msun_pc3, sig_kms, m):
    rho_eV = rho_Msun_pc3*Msun_g/(3.0857e18)**3*5.61e32   # eV/cm^3
    n = rho_eV/m
    p = m*sig_kms/2.998e5                                  # eV (momentum*c)
    return n*(2*np.pi*hbar_c/p)**3/(2*np.pi)**1.5
for lab, rho, s in [("MW 50 kpc", 3e-4, 120), ("dwarf outer (V=50, 100 kpc)", 1e-5, 35), ("LMC 5 kpc", 3e-3, 60)]:
    for m in [1e-4, 1e-3, 4e-3]:
        print(f"{lab:28s} m={m:.0e} eV: f ~ {occupation(rho, s, m):.1e}")
# Bose-enhanced thermalisation threshold in dwarf: rate x f(m); classical threshold sigma/m >= SIG(4e-3)
s0 = SIG(4e-3)
for lab, F in [("F = f (wave-kinetic, Semikoz-Tkachev)", lambda m: occupation(1e-5, 35, m)),
               ("F = f^(1/2) (conservative)", lambda m: np.sqrt(occupation(1e-5, 35, m))),
               ("F = 1e3 (only marginal enhancement)", lambda m: 1e3)]:
    mth = brentq(lambda lm: np.log(SIG(10**lm)*F(10**lm)) - np.log(s0), -25, -1)
    print(f"dwarf thermalisation threshold with {lab}: m >= {10**mth:.1e} eV")
print("stream-stream scattering at 320 km/s: final states at |dp| ~ m*160 km/s lie outside both streams")
print(f"  (phase-space fraction of 'occupied' final states ~ (sigma_v/V)^2 ~ {(20/320)**2:.0e}) -> no stimulated gain on opacity")

print("\n=== Q4: retention with the u=0 boundary layer of the LMC domain ===")
# lambda(r) = sin^2(pi u/2), u linear in ln r from 1 at R_J e^{-Delta} to 0 at R_J, Delta = 4.4 V_inf/V
# charge feels fraction w(lambda) of its own field: (1-lambda)^2 (1104 V) or (1-lambda) (generous)
def retained(den, Vinf, V=88., wfun=lambda l: (1-l)):
    Delta = 4.4*Vinf/V
    best = None
    for RJ in np.linspace(3, 60, 571):
        ok = True
        for r in np.linspace(0.3, RJ, 300):
            u = np.clip(np.log(RJ/r)/Delta, 0, 1); lam = np.sin(np.pi*u/2)**2
            if gb_LMC(r) + wfun(lam)*q_LMC(r) < den*r: ok = False; break
        if ok: best = RJ
    return best
def Mtot(r): return Mb_LMC(r) + q_LMC(r)*r**2/G
for Vc, lab, den in [(200, "circ", 2*200**2/50**2), (200, "peri", (310/50)**2 + 200**2/50**2)]:
    for Vinf in [16.5, 28.0]:
        for wl, wf in [("(1-l)", lambda l: 1-l), ("(1-l)^2", lambda l: (1-l)**2)]:
            RJ = retained(den, Vinf, wfun=wf)
            print(f"Vc={Vc} {lab}: V_inf={Vinf}, w={wl:8s}: R_J={RJ:.1f} kpc  M_att={Mtot(RJ):.2e}  reflex ~ {21*Mtot(RJ)/1.4e11:.1f}-{25*Mtot(RJ)/1.4e11:.1f} km/s")
print("\nmass needed for 20 km/s (linear scaling of 21-25 for 1.4e11):", f"{20/25*1.4e11:.2e} - {20/21*1.4e11:.2e}")
# radius within which a law-charge LMC (V~88) would hold that mass
for M in [1.12e11, 1.33e11]:
    print(f"  M={M:.2e}: law LMC would need r = {brentq(lambda r: Mtot(r)-M, 5, 2000):.0f} kpc")
