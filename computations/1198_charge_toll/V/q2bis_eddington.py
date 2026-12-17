"""Q2bis: collisionless charge. Upper bound on the charge mass a constant toll can remove from r < R:
fraction of the charge inside R whose binding energy lets it reach the wall R_w (E >= Phi(R_w)).
Isotropic Eddington DF of the charge NFW, (A) in the pure NFW potential, (B) as a tracer in the total potential
(charge + Moster stars + gas). Compared with the required fraction 1 - p/h at 0.1 R500 and R500."""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.interpolate import interp1d
from core import *


def build(H, variant):
    # radial grid in kpc
    r = np.geomspace(1e-5 * H.rs, 1e5 * H.rs, 6000)
    rho = H.rho_c(r)
    if variant == "A":
        M = H.M_c(r)
    else:
        M = H.M_c(r) + H.M_b(r)
    # Psi(r) = G int_r^inf M/r'^2 dr'  (plus tail beyond grid: G M(rmax)/rmax approx, M grows ~ln)
    integrand = G * M / r**2
    tail = G * M[-1] / r[-1]
    cum = cumulative_trapezoid(integrand[::-1], r[::-1], initial=0)[::-1]   # int_r^rmax (negative order)
    Psi = -cum + tail
    return r, rho, Psi, M


def eddington(r, rho, Psi, M):
    """f(eps) = 1/(sqrt8 pi^2) int_0^eps rho''(Psi) dPsi/sqrt(eps-Psi) (NFW: boundary term vanishes).
    rho'' computed along r: drho/dPsi = rho'(r)/Psi'(r), Psi'(r) = -G M/r^2."""
    dPsi = -G * M / r**2
    lr = np.log(r)
    drho_dr = np.gradient(rho, r, edge_order=2)
    d1 = drho_dr / dPsi
    d2 = np.gradient(d1, r, edge_order=2) / dPsi
    # interpolate log d2 vs log Psi (Psi decreasing in r -> reverse)
    lP = np.log(Psi[::-1]); ld2 = np.log(np.maximum(d2[::-1], 1e-300))
    if (d2 <= 0).any():
        print("    warning: rho'' <= 0 at %d points" % (d2 <= 0).sum())
    d2_of = interp1d(lP, ld2, bounds_error=False, fill_value="extrapolate")
    eps_grid = np.geomspace(Psi[-1] * 1.5, Psi[0] * 0.999, 1500)
    f = np.empty_like(eps_grid)
    for k, e in enumerate(eps_grid):
        # Psi = e - u^2 ; u in [0, sqrt(e - Psi_min)], integrand 2 rho''(Psi) du ; use log-spaced points in w = e - Psi
        w = np.geomspace(1e-9 * e, e - Psi[-1], 3000)   # w = e - Psi
        val = np.exp(d2_of(np.log(e - w)))
        # dPsi/sqrt(e-Psi) = dw/sqrt(w)
        f[k] = np.trapezoid(val / np.sqrt(w), w) + 2 * np.sqrt(w[0]) * val[0]
    f /= (np.sqrt(8) * np.pi**2)
    return eps_grid, f


def rho_bound(r, Psi, eps_grid, f, psi_w):
    """density at each r from particles with relative energy eps <= psi_w (E >= Phi(R_w)), and total."""
    lfi = interp1d(np.log(eps_grid), np.log(np.maximum(f, 1e-300)), bounds_error=False, fill_value="extrapolate")
    out_w = np.zeros_like(r); out_t = np.zeros_like(r)
    e0 = eps_grid[0]
    for i, ps in enumerate(Psi):
        for target, arr in ((min(psi_w, ps), out_w), (ps, out_t)):
            if target <= e0:
                continue
            # eps from e0 to target; refine near target (where sqrt(ps-eps) matters) and log in eps
            e = np.unique(np.concatenate([np.geomspace(e0, target, 3000),
                                          target - np.geomspace(1e-10 * target, target - e0, 2000)]))
            e = e[(e >= e0) & (e <= target)]
            arr[i] = 4 * np.pi * np.trapezoid(np.exp(lfi(np.log(e))) * np.sqrt(2 * np.maximum(ps - e, 0)), e)
    return out_w, out_t


for M200 in [1e11, 1e12, 3.2e12]:
    H = Halo(M200)
    for variant in ["A", "B"]:
        r, rho, Psi, M = build(H, variant)
        eps_grid, f = eddington(r, rho, Psi, M)
        Psi_of = interp1d(np.log(r), Psi)
        print("\n=== M200=%.1e variant %s (A: pure charge-NFW potential; B: charge tracer in total potential)  R500=%.1f R200=%.1f rs=%.1f"
              % (M200, variant, H.R500, H.R200, H.rs))
        print("    f(eps) min = %.3e (must be >= 0)" % f.min())
        # check reconstruction of rho on a sub-grid
        rs_ = np.geomspace(0.01 * H.R500, 3 * H.R200, 40)
        Ps_ = Psi_of(np.log(rs_))
        _, rt = rho_bound(rs_, Ps_, eps_grid, f, 1e30)
        print("    Eddington check: max |rho_rec/rho - 1| on 0.01 R500..3 R200 = %.3e" % np.max(abs(rt / H.rho_c(rs_) - 1)))
        rq = np.geomspace(1e-4 * H.R500, H.R500, 300)
        Pq = Psi_of(np.log(rq))
        b, h, p = H.fields(rq)
        for Rw_lab, Rw in (("R500", H.R500), ("R200", H.R200), ("2.4R200", 2.4 * H.R200)):
            psi_w = float(Psi_of(np.log(Rw)))
            rw_dens, rt_dens = rho_bound(rq, Pq, eps_grid, f, psi_w)
            # rescale reconstructed total to the true profile to remove the small numerical error
            frac_loc = rw_dens / rt_dens
            m_w = cumulative_trapezoid(frac_loc * H.rho_c(rq) * 4 * np.pi * rq**2, rq, initial=0)
            m_t = cumulative_trapezoid(H.rho_c(rq) * 4 * np.pi * rq**2, rq, initial=0)
            # add the innermost mass (r<1e-4 R500) as unaffected: negligible
            for Rlab, R in (("0.1R500", 0.1 * H.R500), ("R500", H.R500)):
                j = np.argmin(abs(rq - R))
                need = 1 - p[j] / h[j]
                print("    R_w=%-8s |Phi(R_w)|=%.3e (km/s)^2  R=%-8s bound on removable fraction = %.4f ; required 1-p/h = %+.4f (h/p=%.3f)"
                      % (Rw_lab, psi_w, Rlab, m_w[j] / m_t[j], need, h[j] / p[j]))


# Escape: a wall-crossing orbit leaving the open (toll) region gains dmu; it leaves the halo if its binding
# energy eps <= dmu. Fraction of the charge inside R that a toll dmu can unbind (variant B, wall at R_w = R500).
print("\n=== Escape fraction: charge inside R with binding eps <= min(dmu, Psi(R_w)), variant B, R_w = R500")
for M200 in [1e11, 1e12, 3.2e12]:
    H = Halo(M200)
    r, rho, Psi, M = build(H, "B")
    eps_grid, f = eddington(r, rho, Psi, M)
    Psi_of = interp1d(np.log(r), Psi)
    rq = np.geomspace(1e-4 * H.R500, H.R500, 300)
    Pq = Psi_of(np.log(rq))
    psi_w = float(Psi_of(np.log(H.R500)))
    for dmu in [1.0, 20.0, 120.0, 1e3, 1e4]:
        rw, rt = rho_bound(rq, Pq, eps_grid, f, min(dmu, psi_w))
        m_w = cumulative_trapezoid(rw / np.maximum(rt, 1e-300) * H.rho_c(rq) * 4 * np.pi * rq**2, rq, initial=0)
        m_t = cumulative_trapezoid(H.rho_c(rq) * 4 * np.pi * rq**2, rq, initial=0)
        j1 = np.argmin(abs(rq - 0.1 * H.R500)); j2 = len(rq) - 1
        print("M200=%.1e dmu=%8.1f (km/s)^2 : unbound fraction inside 0.1R500 = %.2e, inside R500 = %.2e"
              % (M200, dmu, m_w[j1] / m_t[j1], m_w[j2] / m_t[j2]))
