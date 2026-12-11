"""Order-of-magnitude bar braking vs ell_v (dossier 1140, V).

Model: v26 cold-charge resonant absorption (1115 V, Tremaine-Weinberg for cold
oscillators). With the soft vacuum each Fourier component of the drive and the
restoring stiffness are multiplied by eps(k) = (kL)^2/(1+(kL)^2), L = ell/sqrt(nu):
  omega_eff = omega0*sqrt(eps),  torque density ~ eps^2 * rho F^2 * delta(omega_eff - 2 Om_p).
k is the bar's effective wavenumber at the resonant radius, k = c/r (c = 2..4).
Sheet (layer in the disc plane): eps_sheet = kL/sqrt(1+(kL)^2) (vacuum response
of a thin layer integrated over k_z).
Profiles: MW model E of 1115 V (out_gkr_torque.txt), extrapolated inward as power laws.
"""
import numpy as np

r_tab = np.arange(1.0, 13.0)
w_par = np.array([180.5, 123.3, 100.9, 85.6, 72.1, 60.3, 50.5, 42.5, 36.0, 30.8, 26.5, 23.2])
w_perp = np.array([92.4, 63.0, 50.8, 43.0, 36.6, 31.2, 26.8, 23.1, 20.0, 17.5, 15.4, 13.6])
s_par = np.array([142.6, 110.3, 91.7, 74.8, 60.1, 47.8, 38.0, 30.5, 24.6, 20.1, 16.7, 14.0])
s_perp = np.array([73.0, 56.3, 46.1, 37.6, 30.5, 24.8, 20.2, 16.6, 13.7, 11.4, 9.7, 8.2])
nu_par = np.array([7.07, 7.17, 7.76, 7.84, 7.38, 6.62, 5.79, 5.01, 4.33, 3.76, 3.29, 2.90])
nu_perp = np.array([1.85, 1.87, 1.96, 1.98, 1.90, 1.78, 1.63, 1.48, 1.34, 1.21, 1.10, 1.01])
Phi2 = -np.array([2764.7, 2456.1, 1740.9, 1211.8, 860.0, 626.4, 468.1, 357.9, 279.3, 221.9, 179.0, 146.5])
wf = 71.0  # 2 Omega_p

r = np.exp(np.linspace(np.log(0.2), np.log(12.0), 6000))
def interp_log(y, extrap_pow=True):
    ly = np.log(np.abs(y)); lr = np.log(r_tab)
    out = np.interp(np.log(r), lr, ly)
    # power-law extrapolation inward from the first two points
    slope = (ly[1] - ly[0]) / (lr[1] - lr[0])
    m = r < r_tab[0]
    out[m] = ly[0] + slope * (np.log(r[m]) - lr[0])
    return np.exp(out)

W = {"round_par": interp_log(w_par), "round_perp": interp_log(w_perp),
     "sheet_par": interp_log(s_par), "sheet_perp": interp_log(s_perp)}
NU = {"par": interp_log(nu_par), "perp": interp_log(nu_perp)}
# inside the bar Phi2 is roughly flat: cap the inward extrapolation
P2 = np.abs(np.interp(r, r_tab, Phi2)); P2[r < 1] = abs(Phi2[0])
dP2 = np.abs(np.gradient(P2, r))
rho = W["round_par"] ** 2 / NU["par"]  # 4 pi G rho (arbitrary units)

def torque(family, ell, c, sheet=False):
    kind = family.split("_")[1]
    nu = NU[kind]; w0 = W[family]
    if ell is None:
        eps = np.ones_like(r)
    else:
        x = (c / r) * ell / np.sqrt(nu)
        eps = x**2 / (1 + x**2)
        if sheet:
            eps = np.sqrt(eps)
    weff = w0 * np.sqrt(eps)
    G = rho * r**2 * dP2**2 if kind == "par" else rho * P2**2
    if family.startswith("sheet"):
        G = G / r  # 2D: surface measure ~ r dr instead of r^2 dr (relative only)
    f = weff - wf
    idx = np.where(np.sign(f[:-1]) != np.sign(f[1:]))[0]
    tot = 0.0; roots = []
    for i in idx:
        dwdr = (weff[i + 1] - weff[i]) / (r[i + 1] - r[i])
        tot += eps[i] ** 2 * G[i] * r[i] ** 2 / abs(dwdr)
        roots.append(round(r[i], 2))
    return tot, roots

# weights from 1115 V: outer par resonances (round+sheet) ~ half of the v26 total,
# inner perp resonances (saturated) ~ the other half; perp split round 0.62 / sheet 0.38
fams = {"round_par": 0.25, "sheet_par": 0.25, "round_perp": 0.31, "sheet_perp": 0.19}
ref = {f: torque(f, None, 2.5, sheet=f.startswith("sheet"))[0] for f in fams}
print("v26 resonances:", {f: torque(f, None, 2.5)[1] for f in fams})
print("%6s %4s | %8s %8s %8s %8s | %7s | Omdot (v26 -15..-22)" % ("ell", "c", *[f[:9] for f in fams], "S"))
res = {}
for c in [2.0, 2.5, 3.0, 4.0]:
    for ell in [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 15.0]:
        Sf = {}
        for f in fams:
            t, roots = torque(f, ell, c, sheet=f.startswith("sheet"))
            Sf[f] = t / ref[f]
        S = sum(fams[f] * Sf[f] for f in fams)
        res[(c, ell)] = S
        print("%6.2f %4.1f | %8.3f %8.3f %8.3f %8.3f | %7.3f | %6.1f .. %6.1f" % (
            ell, c, *[Sf[f] for f in fams], S, -15 * S, -22 * S))
    print()

# window for Chiba 2 sigma: -7.3 <= Omdot <= -1.7
print("Chiba 2sigma window (S in [1.7/22, 7.3/15] = [%.3f, %.3f]):" % (1.7 / 22, 7.3 / 15))
for c in [2.0, 2.5, 3.0, 4.0]:
    ells = np.exp(np.linspace(np.log(0.05), np.log(30), 400))
    Ss = []
    for ell in ells:
        Ss.append(sum(fams[f] * torque(f, ell, c, sheet=f.startswith("sheet"))[0] / ref[f] for f in fams))
    Ss = np.array(Ss)
    ok_lo = ells[(Ss >= 1.7 / 22) & (Ss <= 7.3 / 15)]
    ok_R = ells[Ss <= 0.3]
    print("  c=%.1f: Chiba window ell_v in [%.2f, %.2f] kpc; S<=0.3 (R<=1.4, bar growth) for ell_v <= %.2f; S<=0.1 for ell_v <= %.2f" % (
        c, ok_lo.min() if ok_lo.size else np.nan, ok_lo.max() if ok_lo.size else np.nan,
        ok_R.max() if ok_R.size else np.nan, ells[Ss <= 0.1].max() if (Ss <= 0.1).any() else np.nan))
