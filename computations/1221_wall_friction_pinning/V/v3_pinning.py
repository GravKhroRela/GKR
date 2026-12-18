"""1221 / V - Q2: pinning of the wall by inhomogeneities of the charge (L1: latent heat reads the total density).
Wall energy per area at position X:  E(X) = -sig*^2 int rho(x) lam(x - X) dx  (+ terms without rho).
 mean part     -> outward push P_dust = sig*^2 int rho |lam'| dx (already in the 1220 bound, <= 0.63 F);
 fluctuations  -> random pinning force f = sig*^2 int drho |lam'| dx.
Substructure: Poisson clumps (subhalos), dN/dm ~ m^-1.9 on [1e5, m_max], mass fraction f_sub of the local NFW density.
 n<m^2> = rho_sub m_eff,  m_eff = <m^2>/<m>.
 coherent (absolute) bound:   P_coh = f_sub P_dust
 collective (Larkin, 2D interface, force correlation length xi = w along the normal, >= w across):
     patch L: F_rms = L sig*^2 sqrt(n<m^2> J),  J = int lam'^2 dx;  elastic ~ gamma xi^2;  L_c = gamma xi/(sig*^2 sqrt(n<m^2>J))
     P_c = sig*^2 sqrt(n<m^2>J)/max(L_c, w)   (L_c < pi R);  rigid sphere if L_c > pi R: sig*^2 sqrt(n<m^2>J/(4 pi R^2))
 strong pin (Labusch) parameter for the largest clump: kappa = f_p / (gamma * xi / ln(R/xi)) with f_p = sig*^2 m_max max|lam'|.
(ii) hold test: smooth push + coherent absolute clump bound vs F (dust only beyond the labelled radius).
"""
import numpy as np
from scipy.optimize import brentq
from lib1221 import *

g = SAMPLE[2]
H = NFW(1.2e12, 0.0)
m_lo = 1e5


def m_eff(mmax, alpha=1.9):
    m = np.geomspace(m_lo, mmax, 4000)
    dn = m**(-alpha)
    return np.trapezoid(m**2 * dn, m) / np.trapezoid(m * dn, m)


print("=== (i) pinning pressure vs F (MW, NFW 1.2e12 counted as dust at full density beyond r0: generous) ===")
print("  r0    w   R_h |  F    | P_dust | P_coh(f=.1/.3) | Larkin P_c (m_max=1e10 / 1e11, f=0.3) | L_c (kpc) | kappa_Labusch(1e11) | t_cross(Gyr)")
for r0 in [180.0, 250.0]:
    for w in [25.0, 100.0, 300.0, 600.0]:
        F = F_wall(g, r0, g.Mc, w)[0]
        r, u, up, lam, lamp, dr = quintic(r0, w)
        rho = H.rho_c(r)
        Pd = SIGS**2 * np.sum(rho * np.abs(lamp)) * dr
        J = np.sum(lamp**2) * dr
        Rh = r0 + w / 2
        rho_h = H.rho_c(Rh)
        gam = KU * np.sum(up**2) * dr
        xi = 1.0 / (np.max(np.abs(lamp)))               # normal correlation length of the pinning force (~ w/1.9)
        res = []
        for mmax in [1e10, 1e11]:
            nm2 = 0.3 * rho_h * m_eff((1 - FB) * mmax)
            Lc = gam * xi / (SIGS**2 * np.sqrt(nm2 * J))
            if Lc > np.pi * Rh:
                Pc = SIGS**2 * np.sqrt(nm2 * J / (4 * np.pi * Rh**2))
            else:
                Pc = SIGS**2 * np.sqrt(nm2 * J) / max(Lc, w)
            res.append((Pc, Lc))
        fp = SIGS**2 * (1 - FB) * 1e11 * np.max(np.abs(lamp))
        kappa = fp / (gam * xi / np.log(max(Rh / xi, 1.5)))
        tcr = w / 100.0 * GYR
        print(f"  {r0:4.0f} {w:4.0f} {Rh:5.0f} | {F/PI0:5.2f} | {Pd/PI0:5.2f}  | {0.1*Pd/PI0:5.2f} / {0.3*Pd/PI0:5.2f}  |"
              f"   {res[0][0]/PI0:.2e} / {res[1][0]/PI0:.2e}            | {res[0][1]:5.0f}/{res[1][1]:5.0f} |   {kappa:.2e}        | {tcr:5.2f}")

print("\n  required clumpiness to pin (Larkin, rigid or patch regime, P_c = F): n<m^2> needed vs available")
for r0, w in [(180.0, 25.0), (180.0, 100.0), (180.0, 600.0), (250.0, 600.0)]:
    F = F_wall(g, r0, g.Mc, w)[0]
    r, u, up, lam, lamp, dr = quintic(r0, w)
    J = np.sum(lamp**2) * dr; Rh = r0 + w / 2
    gam = KU * np.sum(up**2) * dr; xi = 1.0 / np.max(np.abs(lamp))
    # patch regime with L_c -> w (strongest non-coherent): P = sig^2 sqrt(nm2 J)/w  => nm2 = (F w/sig^2)^2 / J
    nm2_req = (F * w / SIGS**2)**2 / J
    nm2_av = 0.3 * H.rho_c(Rh) * m_eff((1 - FB) * 1e11)
    print(f"   r0={r0:4.0f} w={w:4.0f}: n<m^2> required >= {nm2_req:.2e} Msun^2/kpc^3 (even with L_c = w), available <= {nm2_av:.2e}"
          f" -> factor {nm2_req/nm2_av:.1e}; equivalently clumps of {nm2_req/(0.3*H.rho_c(Rh)):.1e} Msun at f_sub=0.3")

print("\n=== (ii) hold test with the coherent absolute bound, dust only beyond the labelled radius R_lab ===")
print("  scenario: local birth (unaffected by pinning) labels the charge inside R_lab ~ R_birth,cost ~ 311 kpc; law contracts")
print("  it inside r_ex = 180; dust (smooth + clumps) at full NFW density beyond R_lab; wall lam<1 from r0 >= r_ex.")
print("  total outward <= (1-f) P_dust + f * sig*^2 int rho_d dr_column * max|lam'|  (every clump at the steepest point, static)")
worst = {}
for M0 in [1.2e12, 1.5e12]:
    Hm = NFW(M0, 0.0)
    Rlab = brentq(lambda r: (1 - FB) * Hm.M(r) - g.Mc, 50, 3000)
    for Rl, tag in [(Rlab, "R_lab"), (180.0, "dust from r_ex (1220 generous)")]:
        for r0 in [180.0, 250.0, 311.0]:
            for w in [25.0, 100.0, 300.0, 600.0, 1000.0]:
                F = F_wall(g, r0, g.Mc, w)[0]
                r, u, up, lam, lamp, dr = quintic(r0, w)
                rd = Hm.rho_c(r) * (r >= Rl)
                Pd = SIGS**2 * np.sum(rd * np.abs(lamp)) * dr
                for f in [0.1, 0.3]:
                    Pcoh = f * SIGS**2 * np.sum(rd) * dr * np.max(np.abs(lamp))
                    tot = (1 - f) * Pd + Pcoh
                    if tot / F > worst.get(tag, (0,))[0]:
                        worst[tag] = (tot / F, (M0, r0, w, f, round(F / PI0, 2), round(Pd / PI0, 2), round(Pcoh / PI0, 2)))
                    if f == 0.3 and M0 == 1.2e12:
                        print(f"  M200={M0:.1e} [{tag:30s}] r0={r0:4.0f} w={w:5.0f}: F={F/PI0:6.2f}  P_dust={Pd/PI0:5.2f}  "
                              f"coherent clumps={Pcoh/PI0:5.2f}  total/F={tot/F:5.3f}")
for k, v in worst.items():
    print(f"  worst [{k}] (M200, r0, w, f_sub, F, P_dust, P_coh): {v[1]}  total/F = {v[0]:.3f}")
