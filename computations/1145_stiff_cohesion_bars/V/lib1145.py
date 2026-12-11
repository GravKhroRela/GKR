"""1145 V -- cohesion ('springs between rotors') and bar braking.
Common tools: MW charge profiles of 1115 V (extended by power laws), cohesion forms,
shifted resonance frequencies, delta-rule torques, 1D forced radial problem.
Units kpc, km/s, Msun. Reuses lib1115 (law, bar profile)."""
import sys, pickle
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
sys.path.insert(0, "/home/claude/gkr/dossier_1115/V")
from lib1115 import G, A0, GYR, Vp, Vpp, Phi2, dPhi2, bar_inertia, q_of_gb

PR = pickle.load(open("/home/claude/gkr/dossier_1115/V/mw_profiles.pkl", "rb"))
MODELS = {"E": "E (Rd 2.4, Sthin 33, bulge 1.5e10)", "D": "D (McKee, Rd 2.0, bulge 1.5e10)",
          "F": "F (Rd 2.2, bulge 2e10)"}
OMP, RCR, VC = 35.5, 6.6, 229.0

def U1pp(q):
    return 1.0 + Vpp(q)

def mu(q):
    return Vp(q) / q

def extend(p, r):
    """profiles on an arbitrary grid r: power-law extrapolation of rho_round, Sigma_layer,
    rho_sph outside [1,12]; q interpolated in log-log, held/extrapolated gently."""
    rr = p["r"]
    out = {"r": r}
    for key in ["rho_round", "rho_sph", "Sigma_layer", "q", "Vc"]:
        y = np.maximum(p[key], 1e-30)
        ly = np.interp(np.log(r), np.log(rr), np.log(y))
        sin = np.log(y[3] / y[0]) / np.log(rr[3] / rr[0])
        sout = np.log(y[-1] / y[-9]) / np.log(rr[-1] / rr[-9])
        if key == "q":
            sin = 0.0
        ly = np.where(r < rr[0], np.log(y[0]) + sin * np.log(r / rr[0]), ly)
        ly = np.where(r > rr[-1], np.log(y[-1]) + sout * np.log(r / rr[-1]), ly)
        out[key] = np.exp(ly)
    out["q"] = np.minimum(out["q"], 0.999 * A0)
    return out

def kappas(form, kap, q):
    """(kappa_par, kappa_perp) [kpc^2] for the longitudinal (delta q along q) and transverse
    components.  A: constant.  B: cohesion on g = U1'(|q|) q_hat:
      longitudinal: kappa0 U1''^2 ; transverse: kappa0 (U1'/q)^2 = kappa0 (1 + V'/q)^2.
    'Blit': the protocol's literal kappa0 U1''^2 for both components."""
    q = np.asarray(q, float)
    if form == "A":
        return kap * np.ones_like(q), kap * np.ones_like(q)
    if form == "B":
        return kap * U1pp(q) ** 2, kap * (1 + mu(q)) ** 2
    if form == "Blit":
        k = kap * U1pp(q) ** 2
        return k, k
    raise ValueError(form)

def round_freqs(e, form, kap, use="rho_round"):
    """w0^2 (par, perp) and cohesion c^2 (par, perp) for the round part."""
    rho = e[use]; q = e["q"]
    fg = 4 * np.pi * G * rho
    kp, kt = kappas(form, kap, q)
    return fg * Vpp(q), fg * mu(q), fg * kp, fg * kt

def layer_freqs(e, form, kap, kfac=2.0, variant="central", Hd=0.5):
    """layer: w_L^2 = 2piG Sig k [s + cohesion].  Variants:
      'low'    : + kappa k^2 (in-plane gradient only, the protocol's minimal reading)
      'central': + 2 kappa_s k^2 (evanescent field doubles |grad|^2) + 2 kappa_perp k / H
                 (jump of delta q_z across a layer of full thickness H = sqrt(Hd^2 + (2 l_perp)^2),
                  i.e. the pressure term 4piG kappa rho_L k^2 with rho_L = Sig/H)."""
    r = e["r"]; q = e["q"]; S = np.maximum(e["Sigma_layer"], 0)
    k = kfac / r
    kp, kt = kappas(form, kap, q)
    lperp = np.sqrt(kt / mu(q))
    H = np.sqrt(Hd ** 2 + (2 * lperp) ** 2)
    base = 2 * np.pi * G * S * k
    out = {}
    for name, s, ks in [("par", Vpp(q), kp), ("perp", mu(q), kt)]:
        if variant == "low":
            coh = ks * k ** 2
        else:
            coh = 2 * ks * k ** 2 + 2 * kt * k / H
        out[name] = (base * s, base * (s + coh))
    return out, H

# ---------- delta rule
def roots(r, f):
    s = np.sign(f); idx = np.where(s[:-1] * s[1:] < 0)[0]
    return [(r[i] - f[i] * (r[i + 1] - r[i]) / (f[i + 1] - f[i]), i) for i in idx]

ANG = {"par": 2 * np.pi * 16 / 15, "perp": 2 * np.pi * 6.4}

def Feff(kind, r, K):
    return np.abs(dPhi2(r, K, RCR)) if kind == "par" else np.abs(Phi2(r, K, RCR)) / r

def delta_round(r, rho, w2, kind, K, Om_p=OMP):
    """resonant torque of the round part (3D shells) at roots of w(r) = 2 Om_p."""
    w = np.sqrt(w2); T = 0; det = []
    for x, i in roots(r, w - 2 * Om_p):
        dw = abs((w[i + 1] - w[i]) / (r[i + 1] - r[i]))
        rh = np.interp(x, r, rho)
        P = np.pi / 4 * rh * x ** 2 * ANG[kind] * Feff(kind, x, K) ** 2 / dw
        T += P / Om_p; det.append((x, P / Om_p))
    return T, det

def delta_layer(r, S, w2, kind, K, Om_p=OMP):
    w = np.sqrt(w2); T = 0; det = []
    for x, i in roots(r, w - 2 * Om_p):
        dw = abs((w[i + 1] - w[i]) / (r[i + 1] - r[i]))
        Sx = np.interp(x, r, S)
        F2 = dPhi2(x, K, RCR) ** 2 if kind == "par" else (2 * Phi2(x, K, RCR) / x) ** 2
        P = np.pi / 4 * Sx * 2 * np.pi * x * F2 / dw
        T += P / Om_p; det.append((x, P / Om_p))
    return T, det

# ---------- 1D forced radial problem (round part)
def forced_round(e, w02, c2, kind, K, eps, Om_p=OMP, r_sponge=None, sponge=None, l2=6.0):
    """Solve  -(1/(rho r^2)) (rho r^2 c^2 u')' + (w0^2 + l2 c^2/r^2 - w^2 - i eps w) u = F
    on the grid of e, u'(r_in)=0, u(r_out)=0, with eps ramped up (sponge) beyond r_sponge.
    Returns absorbed torque T = P/Om_p, P = int ANG rho r^2 (w/2) F Im u dr, and u."""
    r = e["r"]; rho = e["rho_round"]; n = len(r); dr = r[1] - r[0]
    w = 2 * Om_p
    F = Feff(kind, r, K)
    epsr = eps * np.ones(n)
    if r_sponge is not None:
        x = np.clip((r - r_sponge) / (r[-1] - r_sponge), 0, 1)
        epsr = epsr + sponge * x ** 2
    A = rho * r ** 2 * c2
    Ah = 0.5 * (A[1:] + A[:-1])                       # at i+1/2
    wgt = 1.0 / (rho * r ** 2 * dr ** 2)
    diag = (w02 + l2 * c2 / r ** 2 - w ** 2 - 1j * epsr * w).astype(complex)
    lo = np.zeros(n - 1, complex); up = np.zeros(n - 1, complex)
    diag[:-1] += wgt[:-1] * Ah                         # right flux
    diag[1:] += wgt[1:] * Ah                           # left flux
    up[:] = -wgt[:-1] * Ah
    lo[:] = -wgt[1:] * Ah
    # Dirichlet at last point
    diag[-1] = 1.0; lo[-1] = 0.0
    rhs = F.astype(complex); rhs[-1] = 0
    M = sp.diags([lo, diag, up], [-1, 0, 1], format="csc")
    u = spl.spsolve(M, rhs)
    P = np.sum(ANG[kind] * rho * r ** 2 * 0.5 * w * F * u.imag) * dr
    return P / Om_p, u
