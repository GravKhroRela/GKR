"""Q3: entry and wall with a toll dmu > 0.  Q4: engine (b) with toll: closed core in excess, open envelope in deficit.
Equilibrium (thermalised charge, isothermal across each wall): density jump exp(+dmu/sigma_w^2) toward the closed side.
Charge mass conserved; redistribution iterated with the wall positions (potential and sigma kept fixed: first order)."""
import numpy as np
from scipy.integrate import cumulative_trapezoid
from core import *

# ---------------- Q3
print("=== Q3: entry into the open phase (per unit mass, normal motion relative to the wall)")
print("v26 latent heat (1071): v_in^2 = v^2 + 2 sigma*^2 -> slow wall: v_in = sqrt2 sigma* = %.1f km/s (heating)" % (np.sqrt(2) * SIGMA_STAR))
for dmu in [1.0, 20.0, 120.0, 1e3, 1e4, 2e4]:
    print("toll dmu=%8.1f (km/s)^2: reflection below v_n = sqrt(2 dmu) = %6.1f km/s; v_n=100 -> v_in=%6.1f ; v_n=200 -> v_in=%6.1f km/s"
          % (dmu, np.sqrt(2 * dmu), np.sqrt(max(100**2 - 2 * dmu, 0)), np.sqrt(max(200**2 - 2 * dmu, 0))))
print("Edge pressure from the toll at the wall: +rho_c dmu (compressive on the open domain). With the H1 bound,")
for rc in [1e3, 1e4, 1e5, 1e6]:
    d = (PI_BIRTH - PI_RET) / (rc - RHO_BAR_C)
    print("   rho_c=%.0e: rho_c dmu_max = %.3e = %.2f B  (B = Pi(1) = sigma*^2 rho_coex = %.3e)" % (rc, rc * d, rc * d / PI_COEX, PI_COEX))


# ---------------- Q4
def walls(H, r, rho_mult, dmu, Pi=PI_COEX):
    rc = H.rho_c(r) * rho_mult
    Mc = H.M_c(r[0]) * rho_mult[0] + cumulative_trapezoid(4 * np.pi * r**2 * rc, r, initial=0)
    b = G * H.M_b(r) / (A0 * r**2)
    h = G * Mc / (A0 * r**2)
    p = pstar(b)
    Gq = gain_open(b, h, p) * U
    op = (Gq - rc * dmu - Pi) > 0
    return op, b, h, p, rc


def run(H, dmu, Rbox_factor, nit=60, Pi=PI_COEX):
    r = np.geomspace(1e-3 * H.R500, 6 * H.R200, 1500)
    sig2 = H.Vc2(r) / 2
    mult = np.ones_like(r)
    w4 = 4 * np.pi * r**2 * H.rho_c(r)
    for it in range(nit):
        op, b, h, p, rc = walls(H, r, mult, dmu, Pi)
        # build relative factor: start 1 in the innermost region, jump at each wall by exp(-+ dmu/sigma_w^2)
        fac = np.ones_like(r); cur = 1.0
        for k in range(1, len(r)):
            if op[k] and not op[k - 1]:
                cur *= np.exp(-dmu / sig2[k])
            elif op[k - 1] and not op[k]:
                cur *= np.exp(dmu / sig2[k])
            fac[k] = cur
        iv = intervals(op, r)
        Rout = (iv[-1][1] if iv else H.R200) * Rbox_factor
        Rout = min(Rout, r[-1])
        m = r <= Rout
        A = np.trapezoid(w4[m], r[m]) / np.trapezoid((w4 * fac)[m], r[m])
        new = np.where(m, A * fac, 1.0)
        if np.max(abs(new - mult)) < 1e-6:
            break
        mult = 0.5 * mult + 0.5 * new
    op, b, h, p, rc = walls(H, r, mult, dmu, Pi)
    return r, op, b, h, p, mult, A, iv



for Pi, lab in [(PI_COEX, "Pi = Pi_coex"), (0.0, "Pi = 0 (most favourable to opening)")]:
    print("\n=== Q4: engine (b) with a toll; %s, eps_v = 0" % lab)
    for M200 in [1e11, 1e12, 3.2e12]:
        H = Halo(M200)
        r0 = np.geomspace(1e-3 * H.R500, 6 * H.R200, 1500)
        b0, h0, p0 = H.fields(r0)
        exc0 = h0 > p0
        hp0max = (h0 / p0)[np.argmax(np.where(r0 < H.R500, h0 / p0, 0))]
        print("\nM200=%.1e R500=%.1f R200=%.1f ; excess intervals without toll (kpc): %s ; max h/p(<R500)=%.4f" %
              (M200, H.R500, H.R200, ["%.1f-%.1f" % iv for iv in intervals(exc0, r0)], hp0max))
        for dmu in [0.0, 10.0, 50.0, 150.0, 1e3]:
            for Rb in [1.0, 3.0]:
                r, op, b, h, p, mult, A, iv = run(H, dmu, Rb, Pi=Pi)
                hp = h / p
                closed_def = (~op) & (h < p) & (r < 2 * H.R200)
                ratio = (b + np.where(op, np.maximum(h, p), h)) / (b + p)
                jmax = np.argmax(np.where(r < H.R500, hp, 0))
                print("  dmu=%7.1f box=%.0fx: open(kpc)=%s  A_core=%.5f  max h/p(<R500)=%.4f  "
                      "min pred/law in closed deficit (<2R200)=%s"
                      % (dmu, Rb, ["%.1f-%.1f" % x for x in iv][:3], mult[0], hp[jmax],
                         ("%.3f" % ratio[closed_def].min()) if closed_def.any() else "none"))
