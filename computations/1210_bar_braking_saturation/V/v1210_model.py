"""V_1210 - independent check: MW model, charge, frequencies, ceilings, Lambda, self-consistent braking, pressure.
Units: kpc, km/s, Msun. Time unit = kpc/(km/s) = 0.9778 Gyr."""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

G = 4.30091e-6
A0 = 3493.0
GYR = 1.0227  # time units per Gyr
OMB = 35.5
M_AZ = 2

def u_(p): return 1.0 - abs(p) / A0
def Vp(p):  # odd extension
    return 2 * p * (u_(p) ** -0.5 - 1)
def V(p):
    u = u_(p); return (8/3) * A0**2 - 4 * A0**2 * np.sqrt(u) + (4/3) * A0**2 * u**1.5 - p**2
def Vpp(p):
    u = u_(p); return 2 * (u**-0.5 - 1) + (abs(p) / A0) * u**-1.5

# --- baryon models (spherical equivalent, enclosed mass) ---
def M_hern(r, M, a): return M * r**2 / (r + a)**2
def M_exp(r, M, Rd): x = r / Rd; return M * (1 - (1 + x) * np.exp(-x))
MODELS = {
    # McMillan 2017-like
    "A_McMillan17": dict(bul=(0.92e10, 0.4), thin=(3.5e10, 2.5), thick=(1.05e10, 3.02), gas=(1.2e10, 5.0)),
    # heavier bulge/bar (Portail 2017: bulge+bar 1.88e10), shorter thick disc (Bland-Hawthorn & Gerhard 2016)
    "B_heavy_bulge": dict(bul=(1.8e10, 0.7), thin=(3.0e10, 2.6), thick=(0.6e10, 2.0), gas=(1.0e10, 7.0)),
    # lighter discs (MOND-friendly)
    "C_light": dict(bul=(0.9e10, 0.5), thin=(2.6e10, 2.3), thick=(0.6e10, 2.0), gas=(0.9e10, 6.0)),
}
def Menc(r, m):
    return (M_hern(r, *m["bul"]) + M_exp(r, *m["thin"]) + M_exp(r, *m["thick"]) + M_exp(r, *m["gas"]))
def gb(r, m): return G * Menc(r, m) / r**2
def q0_of(g): return brentq(lambda q: Vp(q) - g, 1e-9, A0 * (1 - 1e-14))

class Charge:
    def __init__(self, m, variant="phantom"):
        self.m = m; self.variant = variant
    def q0(self, r): return q0_of(gb(r, self.m))
    def s(self, r, h=1e-4):
        f = lambda x: x**2 * self.q0(x)
        sp = (f(r + h) - f(r - h)) / (2 * h) / r**2
        if self.variant == "phantom": return sp
        if self.variant == "total":  # 4piG(rho_b+rho_c), from total field
            fb = lambda x: x**2 * gb(x, self.m)
            return sp + (fb(r + h) - fb(r - h)) / (2 * h) / r**2
        if self.variant == "2q_over_r": return 2 * self.q0(r) / r
    def w_perp(self, r): q = self.q0(r); return np.sqrt(self.s(r) * Vp(q) / q)
    def w_par(self, r): return np.sqrt(self.s(r) * Vpp(self.q0(r)))
    def dMdr(self, r):  # charge mass per kpc (phantom density only)
        f = lambda x: x**2 * self.q0(x); h = 1e-4
        return (f(r + h) - f(r - h)) / (2 * h) / G

def eps_perp(q0, s): return (V(A0) - V(q0)) / s
def eps_par(q0, s): return (V(A0) - V(q0) - Vp(q0) * (A0 - q0)) / s

# --- bar quadrupole (Chiba, Friske & Schoenrich 2021 form), 3D: Phi2(r) sin^2(theta) cos 2(phi - Om t)
def Phi2(r, A=0.02, vc=235.0, Om=OMB, b=0.28):
    rcr = vc / Om; x = r / rcr
    return -(A * vc**2 / 2) * x**2 * ((b + 1) / (b + x))**5
def dPhi2(r, **k): h = 1e-5; return (Phi2(r + h, **k) - Phi2(r - h, **k)) / (2 * h)
# angular weights (mu = cos theta), uniform average over the sphere
fperp = lambda mu: (1 - mu**2) * (1 + mu**2)   # |F_perp|^2 = 4 (Phi2/r)^2 f_perp
fpar = lambda mu: (1 - mu**2)**2               # |F_par|^2 = Phi2'^2 f_par
avg = lambda f: quad(f, -1, 1)[0] / 2          # <f_perp>=0.8, <f_par>=8/15

def F2mean(r, kind, A=0.02):
    if kind == "perp": return 4 * (Phi2(r, A=A) / r)**2 * avg(fperp)
    return dPhi2(r, A=A)**2 * avg(fpar)

def resonance(ch, kind, Om=OMB):
    w = ch.w_perp if kind == "perp" else ch.w_par
    rr = np.linspace(0.5, 30, 600); ww = np.array([w(x) for x in rr])
    i = np.where(np.diff(np.sign(ww - M_AZ * Om)))[0]
    if len(i) == 0: return None
    r = brentq(lambda x: w(x) - M_AZ * Om, rr[i[0]], rr[i[0] + 1])
    h = 1e-3; dwdr = (w(r + h) - w(r - h)) / (2 * h)
    dMdOm = ch.dMdr(r) * M_AZ / abs(dwdr)
    q = ch.q0(r); s = ch.s(r)
    eps = eps_perp(q, s) if kind == "perp" else eps_par(q, s)
    return dict(r=r, dwdr=dwdr, dMdOm=dMdOm, q0=q, s=s, eps=eps, gb=gb(r, ch.m))

def solve_selfconsistent(chans):
    """chans: list of (R_lin [|Omdot_lin| in any unit], Lambda, f). Solve sum <min(R f/<f>/X, Lam)> = 1 for X=|Omdot|.
    Returns X or 0 if no solution (sum Lambda < 1)."""
    def lhs(X):
        tot = 0
        for Rl, Lam, f in chans:
            fm = avg(f)
            tot += quad(lambda mu: min(Rl * f(mu) / fm / X, Lam), -1, 1, limit=200)[0] / 2
        return tot
    if sum(c[1] for c in chans) <= 1: return 0.0
    return brentq(lambda X: lhs(X) - 1, 1e-8, 1e6)

if __name__ == "__main__":
    out = []
    P = lambda *a: out.append(" ".join(str(x) for x in a))
    P("=== Q0: frequencies (km/s/kpc), 1179 table: 2:169/419  4:111/267  6.6:63/129  9:42/77 ===")
    for name, m in MODELS.items():
        for var in ["phantom", "total", "2q_over_r"]:
            ch = Charge(m, var)
            row = []
            for r in [2, 4, 6.6, 9]:
                row.append(f"{r}:{ch.w_perp(r):.0f}/{ch.w_par(r):.0f}")
            P(f"{name:14s} s={var:10s}", "  ".join(row))
        ch = Charge(m)
        P(f"   {name}: r, g_b, q0/a0, s=4piG rho_c, rho_c[Msun/pc^3], Vc_tot")
        for r in [2, 4, 6.6, 8.2, 9]:
            q = ch.q0(r); s = ch.s(r)
            P(f"     r={r:4.1f} g_b={gb(r,m):7.0f} q0/a0={q/A0:.3f} s={s:7.1f} rho_c={s/(4*np.pi*G)/1e9:.4f} Vc={np.sqrt(r*(gb(r,m)+q)):.0f}")
    P("")
    P("=== Q0/Q1/Q3: resonances (omega = 2 Omega_b = 71), ceilings, Lambda ===")
    Ivals = [5e10, 1e11, 2e11, 2.4e11, 6e11]
    for name, m in MODELS.items():
        ch = Charge(m)
        P(f"--- model {name}")
        res = {}
        for kind in ["perp", "par"]:
            R = resonance(ch, kind); res[kind] = R
            if R is None: P(kind, "no resonance"); continue
            F2 = F2mean(R["r"], kind)
            wcrit = np.pi * F2 / (4 * M_AZ * R["eps"])  # |Omdot| at which E_LZ(<F2>) = eps (internal)
            P(f"  {kind:4s}: r_res={R['r']:.2f} kpc  dω/dr={R['dwdr']:.1f}  q0/a0={R['q0']/A0:.3f}  s={R['s']:.0f}"
              f"  eps={R['eps']:.3e} (km/s)^2 [sqrt(2eps)={np.sqrt(2*R['eps']):.0f} km/s]"
              f"  dM/dΩb={R['dMdOm']:.3e} Msun/(km/s/kpc)  <F^2>^0.5={np.sqrt(F2):.0f} (km/s)^2/kpc"
              f"  |Ωdot|crit(E_LZ=eps)={wcrit*GYR:.3g} km/s/kpc/Gyr")
            R["F2"] = F2
            for I in Ivals:
                Lam = R["eps"] * R["dMdOm"] / (I * OMB)
                Wlin = np.pi * F2 / (4 * M_AZ) * R["dMdOm"] / (I * OMB) * GYR
                P(f"      I={I:.1e}: Lambda_{kind}={Lam:9.3g}   own |Ωdot_lin|(A=0.02)={Wlin:8.3g} km/s/kpc/Gyr")
        # self-consistent braking
        for I in Ivals:
            Lp = res["perp"]["eps"] * res["perp"]["dMdOm"] / (I * OMB)
            Lq = res["par"]["eps"] * res["par"]["dMdOm"] / (I * OMB)
            Wp = np.pi * res["perp"]["F2"] / (4 * M_AZ) * res["perp"]["dMdOm"] / (I * OMB) * GYR
            Wq = np.pi * res["par"]["F2"] / (4 * M_AZ) * res["par"]["dMdOm"] / (I * OMB) * GYR
            X_own = solve_selfconsistent([(Wp, Lp, fperp), (Wq, Lq, fpar)])
            X_1179lo = solve_selfconsistent([(94, Lp, fperp), (3.7, Lq, fpar)])
            X_1179hi = solve_selfconsistent([(101, Lp, fperp), (4.8, Lq, fpar)])
            X_perp_only = solve_selfconsistent([(94, Lp, fperp)])
            P(f"   I={I:.1e}: self-consistent |Ωdot|: own-forcing {X_own:.3g} (lin {Wp+Wq:.3g}); "
              f"with 1179 Ωdot_lin: {X_1179lo:.3g}..{X_1179hi:.3g} (lin 97.7..105.8); perp-only(94): {X_perp_only:.3g}")
        # forcing amplitude implied by 1179's -94 in this model
        for I in [1e11]:
            R = res["perp"]
            F2_needed = 94 / GYR * 4 * M_AZ * I * OMB / (np.pi * R["dMdOm"])
            P(f"   1179 check: |Ωdot_lin,perp|=94 at I={I:.0e} needs <F_perp^2>^0.5={np.sqrt(F2_needed):.0f} (km/s)^2/kpc,"
              f" i.e. bar A≈{0.02*np.sqrt(F2_needed/R['F2']):.2f} (CFS21 A=0.02); g_tot(r_res)={R['gb']+R['q0']:.0f}")
    P("")
    P("=== Q5: pressure. dispersion w^2 = w0(r)^2 + c^2 k^2 ; Airy scale l=(c^2/|d w0^2/dr|)^(1/3) ===")
    ch = Charge(MODELS["A_McMillan17"])
    for kind in ["perp", "par"]:
        R = resonance(ch, kind); F = np.sqrt(F2mean(R["r"], kind) / 0.8 if kind == "perp" else F2mean(R["r"], kind) / (8/15))  # equatorial F
        w0 = M_AZ * OMB; dw2 = 2 * w0 * abs(R["dwdr"])
        for c in [20.0, 40.0]:
            l = (c**2 / dw2)**(1/3)
            vg = c**2 / (l * w0)            # group velocity at k ~ 1/l
            t_leak = l / vg
            t_fill = np.sqrt(8 * R["eps"]) / F   # exact resonance, linear growth E = F^2 t^2 / 8
            xi_ss = F * l**2 / c**2         # driven amplitude in the Airy zone (detuning ~ c^2/l^2)
            E_ss = 0.5 * w0**2 * xi_ss**2
            for W in [4.5, 94.0]:
                Wi = W / GYR
                tau_res = np.sqrt(2 * np.pi / (M_AZ * Wi))
                dr_sw = np.sqrt(M_AZ * Wi) / abs(R["dwdr"])   # sweep-defined resonance width
                P(f"  {kind:4s} c={c:.0f} |Ωdot|={W:5.1f}: l_Airy={l:.3f} kpc  dr_sweep={dr_sw:.3f} kpc  vg={vg:.1f} km/s"
                  f"  t_leak={t_leak/GYR*1e3:.0f} Myr  tau_res={tau_res/GYR*1e3:.0f} Myr  t_fill(eps)={t_fill/GYR*1e3:.0f} Myr"
                  f"  E_driven(Airy)={E_ss:.3g} vs eps={R['eps']:.3g}")
    txt = "\n".join(out); print(txt)
    open("/home/claude/gkr/dossier_1210/V/v1210_model_output.txt", "w").write(txt + "\n")
