"""Amendment A of dossier 1194: Q6 (expulsion variant, no coupling) and Q7 (a-d).

Variant: no coupling (c = 0). Excess charge physically leaves the polarised domain; the remaining charge q'
weighs fully (n = b + q'); the contrast A completes up to the law; clusters are unpolarised (A = 0: g = n).
"""
import io, contextlib, os
import importlib.util
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

V = "/home/claude/gkr/dossier_1194/V"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(m)
    return m


alg = load("alg", f"{V}/q123_algebra.py")
q4 = load("q4", f"{V}/q4_sparc.py")
q5 = load("q5", f"{V}/q5_clusters.py")
G, CONV = q4.G, q4.CONV
out = []
P = out.append

# ------------------------------------------------------------------ Q6
P("## Q6 (no coupling, n = b + q')")
rng = np.random.default_rng(6)
mx_lo = mx_hi = 0.0
mono = True
for _ in range(200):
    b = 10 ** rng.uniform(-3, 2)
    qp = rng.uniform(0, 3) * alg.pstar(b)
    n = b + qp
    gs = np.array([alg.G(A, n) for A in np.linspace(0, 1, 51)])
    mono &= bool(np.all(np.diff(gs) > 0))
    mx_lo = max(mx_lo, abs(gs[0] / n - 1))
    mx_hi = max(mx_hi, abs(gs[-1] / (n + alg.pstar(n)) - 1))
P(f"  g(A=0) = b+q' (max dev {mx_lo:.1e}); g(A=1) = g*(b+q') (max dev {mx_hi:.1e}); strictly increasing in A: {mono}")
# attainability of g*(b)
bad = 0
for _ in range(400):
    b = 10 ** rng.uniform(-3, 2)
    p = alg.pstar(b)
    qp = rng.uniform(0, 2) * p
    n = b + qp
    target = b + p
    attainable = n <= target <= n + alg.pstar(n)
    bad += attainable != (qp <= p)
P(f"  law g*(b) attainable  <=>  q' <= p*(b): mismatches over 400 draws = {bad}")
# A required in the variant: G_A(b+q') = g*(b)  -> a = (g* - n/2)/2, A = (1 - n/(4a))/d(a)
mx = 0
for _ in range(200):
    b = 10 ** rng.uniform(-3, 2)
    p = alg.pstar(b)
    qp = rng.uniform(0, 1) * p
    n = b + qp
    a = (b + p - n / 2) / 2
    A = (1 - n / (4 * a)) / alg.d(a)
    mx = max(mx, abs(alg.G(A, n) / (b + p) - 1))
P(f"  closed form A'(b,q') = [1 - n/(4a)]/(sqrt(1+a^2)-a), a = (g*(b) - n/2)/2 : max dev {mx:.1e}")

# ------------------------------------------------------------------ Q7a
P("\n## Q7(a) SPARC, halos (b) [and (a) for context]: charge to expel so that g_c <= p* at every observed point")
rows = [r for r in q4.read_mrt(os.path.join(q4.ROOT, "SPARC_Lelli2016c.mrt")) if r["Q"] <= 2 and r["Inc"] >= 30]
res = {"a": [], "b": []}
for r in rows:
    d = np.loadtxt(os.path.join(q4.ROOT, "rotmod", r["name"] + "_rotmod.dat"), comments="#")
    R, Vobs, eV, Vg, Vd, Vb = d.T[:6]
    gb = (Vg * abs(Vg) + .5 * Vd * abs(Vd) + .7 * Vb * abs(Vb)) / R * CONV
    ok = gb > 0
    R, gb = R[ok], gb[ok]
    Lbul = min(Vb[-1] ** 2 * d[-1, 0] / G / 1e9, r["L"])
    Ms = 1e9 * (.5 * (r["L"] - Lbul) + .7 * Lbul)
    Ma = q4.moster_M200(Ms)
    for key, M in [("a", Ma), ("b", min(Ma, Ms / q4.NMO))]:
        gc = q4.g_nfw(R, M)
        p = q4.pstar(gb)
        # (i) uniform rescaling of the halo: keep k = min(1, min p*/g_c)
        k = min(1.0, np.min(p / gc))
        # (ii) minimal removal (cumulative, from the inside out): max_R (Mc(<R) - p* R^2/G)^+
        Mc = gc * R ** 2 / G / CONV
        cap = p * R ** 2 / G / CONV
        dM = np.max(np.maximum(Mc - cap, 0))
        res[key].append((1 - k, dM / Mc[-1], dM / M))
for key in "ab":
    A_ = np.array(res[key])
    P(f"  ({key}) uniform rescaling: expelled fraction median {np.median(A_[:,0]):.3f}, mean {A_[:,0].mean():.3f}, "
      f"p90 {np.percentile(A_[:,0],90):.3f}; galaxies needing none {np.mean(A_[:,0]==0)*100:.1f} %, "
      f">= 50 % {np.mean(A_[:,0]>=0.5)*100:.1f} %")
    P(f"      minimal inner removal: median {np.median(A_[:,1])*100:.2f} % of Mc(<R_last), "
      f"{np.median(A_[:,2])*100:.3f} % of M200; max {A_[:,1].max()*100:.1f} % of Mc(<R_last)")

# ------------------------------------------------------------------ Q7b
P("\n## Q7(b) Milky-Way-like galaxy: energy to expel half of the charge to a wall at 1 and 2 Mpc")
Mbul, abul = 1.0e10, 0.6
Md, Rd = 5.0e10, 2.6
Mg, Rg = 1.0e10, 7.0
Ms = Mbul + Md
Mb = Ms + Mg
M200 = min(q4.moster_M200(Ms), Ms / q4.NMO)
R200 = q4.R200_of(M200)
c = q4.c200(M200)
rs = R200 / c
P(f"  baryons: M* = {Ms:.2e}, Mb = {Mb:.2e} Msun (Hernquist bulge + spherically-averaged exponential disc and gas) [P]")
P(f"  halo (b): Moster M200 = {q4.moster_M200(Ms):.3e}, capped M200 = {M200:.3e}, R200 = {R200:.0f} kpc, c200 = {c:.2f}")


def Mb_enc(r):
    return (Mbul * r ** 2 / (r + abul) ** 2 + Md * (1 - (1 + r / Rd) * np.exp(-r / Rd))
            + Mg * (1 - (1 + r / Rg) * np.exp(-r / Rg)))


def Mc_enc(r, frac=1.0):
    return frac * M200 * q4.mu(min(r, R200) / rs) / q4.mu(c)


def b_of(r):
    return G * Mb_enc(r) / r ** 2 * CONV


def g_in(r, frac_kept=0.5):
    """field inside the polarised domain, variant: g = max(g*(b), b + q')"""
    b = b_of(r)
    qp = G * Mc_enc(r, frac_kept) / r ** 2 * CONV
    return max(b + alg.pstar(b), b + qp)


def g_newton(r, frac=1.0):
    return G * (Mb_enc(r) + Mc_enc(r, frac)) / r ** 2 * CONV


# V_f^4 = G Mb a0, with a0 = 1/CONV in (km/s)^2/kpc
Vf = (G * Mb / CONV) ** 0.25
P(f"  V_f = (G Mb a0)^(1/4) = {Vf:.1f} km/s")

KMS2_MSUN_J = 1.989e30 * 1e6           # Msun (km/s)^2 -> J
A0J = q4.A0
Gsi = 6.674e-11
MPC = 3.0857e22
u_a0 = A0J ** 2 / (4 * np.pi * Gsi)    # J/m^3
P(f"  a0^2/(4 pi G) = {u_a0:.3e} J/m^3 ; B^2/(4 pi G) with B = 6 a0: {36*u_a0:.3e} J/m^3 "
  f"(rho_Lambda c^2 from rho_crit=136, Omega_L=0.685: {0.685*136*1.989e30/(3.0857e19)**3*(2.998e8)**2:.3e} J/m^3)")

rr_chk = np.logspace(-1, np.log10(R200), 200)
ratio = np.array([G * Mc_enc(x, 0.5) / x ** 2 * CONV / alg.pstar(b_of(x)) for x in rr_chk])
P(f"  half kept: max q'/p*(b) over 0.1 kpc..R200 = {ratio.max():.3f} at r = {rr_chk[ratio.argmax()]:.1f} kpc (law reachable iff <= 1)")
Aprof = []
for x in [1, 3, 10, 30, 100, 247]:
    b = b_of(x); qp = G * Mc_enc(x, 0.5) / x ** 2 * CONV; n = b + qp
    a = (b + alg.pstar(b) - n / 2) / 2
    Aprof.append(f"{x} kpc: {(1 - n/(4*a))/alg.d(a):.3f}")
P("  contrast required with half kept, A'(r): " + ", ".join(Aprof) + " (A' = 1 only if q' = 0)")
for Rw in [1000.0, 2000.0]:
    # mass elements of the expelled half: dm = 0.5 * dMc
    def work_law(r):
        return quad(lambda x: g_in(x) / CONV, r, Rw, limit=400)[0]          # (km/s)^2 per Msun
    def work_newton(r):
        return quad(lambda x: g_newton(x) / CONV, r, Rw, limit=400)[0]
    rr = np.logspace(-2, np.log10(R200), 400)
    dMdr = np.gradient(np.array([Mc_enc(x, 0.5) for x in rr]), rr)
    Wl = np.trapezoid(dMdr * np.array([work_law(x) for x in rr]), rr)
    Wn = np.trapezoid(dMdr * np.array([work_newton(x) for x in rr]), rr)
    Vvol = 4 / 3 * np.pi * (Rw / 1000 * MPC) ** 3
    Evac = 36 * u_a0 * Vvol
    Espec = (8 / 3) * u_a0 * Vvol
    P(f"  wall {Rw/1000:.0f} Mpc: W(law field) = {Wl*KMS2_MSUN_J:.3e} J = {Wl/(0.5*M200*Vf**2):.2f} x (M200/2) V_f^2 ; "
      f"W(Newton, full mass) = {Wn*KMS2_MSUN_J:.3e} J")
    P(f"      vacuum energy B^2/4piG x volume = {Evac:.3e} J -> W/E_vac = {Wl*KMS2_MSUN_J/Evac:.2e} ; "
      f"spectral offset 72[F_0(0)-F_1(0)] = 8/3 a0^2/4piG x volume = {Espec:.3e} J -> W/E = {Wl*KMS2_MSUN_J/Espec:.2e}")
    # full expulsion (q' = 0, A = 1 uniform): field during removal ~ law of baryons (lower bound) 
    def work_law0(r):
        return quad(lambda x: (b_of(x) + alg.pstar(b_of(x))) / CONV, r, Rw, limit=400)[0]
    dMdr1 = np.gradient(np.array([Mc_enc(x, 1.0) for x in rr]), rr)
    W1 = np.trapezoid(dMdr1 * np.array([work_law0(x) for x in rr]), rr)
    P(f"      full expulsion (q' = 0, A = 1 everywhere): W = {W1*KMS2_MSUN_J:.3e} J -> W/E_vac = {W1*KMS2_MSUN_J/Evac:.2e}")
    P(f"      rest-mass energy of expelled charge (M200/2) c^2 = {0.5*M200*1.989e30*(2.998e8)**2:.3e} J ; "
      f"W/(M c^2) = {Wl*1e6/(2.998e8)**2 / (0.5*M200) * 1:.2e}")

# field-dependent polarisation energy of the domain (constant offsets removed): integral of E_min(A=1)-E_min(A=0)
def Emin(A, n):
    a = alg.a_of_n(A, n)
    y = a / 3
    return 72 * (alg.F(A, y) - alg.F(A, 0) - n * y / 12) - n ** 2 / 4


for Rw in [1000.0, 2000.0]:
    rr = np.logspace(-1, np.log10(Rw), 300)
    dens = np.array([Emin(1.0, b_of(x)) - Emin(0.0, b_of(x)) for x in rr])  # units a0^2/4piG
    Epol = np.trapezoid(4 * np.pi * (rr * 3.0857e19) ** 2 * dens * u_a0, rr * 3.0857e19)
    P(f"  field-dependent polarisation gain inside {Rw/1000:.0f} Mpc (baryons only, offsets removed): {Epol:.3e} J")

# ------------------------------------------------------------------ Q7c
P("\n## Q7(c) circular velocity with the expelled half in a shell at the wall")
P("| r (Mpc) | wall 1 Mpc: region | V (km/s) | wall 2 Mpc: region | V (km/s) | Newton, all charge in place | law (baryons) |")
P("|---|---|---|---|---|---|---|")
for r in [0.3, 0.5, 0.8, 0.99, 1.01, 1.5, 1.99, 2.01, 2.5, 3.0]:
    rk = r * 1000
    cells = []
    for Rw in [1000.0, 2000.0]:
        if rk < Rw:
            g = g_in(rk)
            reg = "inside (law)"
        else:
            g = G * (Mb_enc(rk) + M200) / rk ** 2 * CONV  # kept half + shell + baryons, Newton (A = 0)
            reg = "outside (Newton)"
        cells += [reg, np.sqrt(g / CONV * rk)]
    vn = np.sqrt(g_newton(rk) / CONV * rk)
    b = b_of(rk)
    vl = np.sqrt((b + alg.pstar(b)) / CONV * rk)
    P(f"| {r} | {cells[0]} | {cells[1]:.1f} | {cells[2]} | {cells[3]:.1f} | {vn:.1f} | {vl:.1f} |")

# shell fall-back time if there is no barrier (field just inside = law; outside starting point at rest)
for Rw in [1000.0, 2000.0]:
    def gtot(x):  # field felt by the shell when it falls inside the domain: law (max with b+q'), shell self-field ignored
        return g_in(x) / CONV
    # energy: v(r)^2/2 = int_r^Rw g dx ; t = int dr / v
    def v(x):
        return np.sqrt(2 * quad(gtot, x, Rw, limit=400)[0])
    t = quad(lambda x: 1 / v(x), R200, Rw * (1 - 1e-6), limit=400)[0]  # kpc/(km/s)
    tn = quad(lambda x: 1 / np.sqrt(2 * quad(lambda y: G * (Mb + M200) / y ** 2, x, Rw)[0]), R200, Rw * (1 - 1e-6), limit=400)[0]
    P(f"  wall {Rw/1000:.0f} Mpc: fall-back time of the shell from rest to R200 without barrier: law field {t*0.9778:.2f} Gyr; "
      f"Newton (Mb+M200) {tn*0.9778:.2f} Gyr")
    gw = G * (Mb + M200) / Rw ** 2  # (km/s)^2/kpc, Newton just outside
    gwin = g_in(Rw * 0.999) / CONV
    Sigma = 0.5 * M200 / (4 * np.pi * Rw ** 2)  # Msun/kpc^2
    Pw = Sigma * gwin  # Msun (km/s)^2 / kpc^3  -> pressure
    Pw_SI = Pw * 1.989e30 * 1e6 / (3.0857e19) ** 3
    P(f"      inward field on the shell: law side {gwin*CONV:.2e} a0, Newton side {gw*CONV:.2e} a0; "
      f"shell Sigma = {Sigma:.2e} Msun/kpc^2; barrier pressure Sigma g = {Pw_SI:.2e} Pa = {Pw_SI/u_a0:.2e} a0^2/4piG")

# ------------------------------------------------------------------ Q7d
P("\n## Q7(d) unpolarised clusters: A = 0, no coupling -> g = n, M(<R500) = M500 by construction")
for lm in [13.0, 14.0, 15.0]:
    R5, M5 = q5.r500_m500(10 ** lm)
    k = G / R5 ** 2 * CONV
    Ms_ = 10 ** lm * q4.moster_ratio(10 ** lm)
    Mg_ = 0.125 * (M5 / 1e15) ** 0.135 * M5
    b = (Ms_ + Mg_) * k
    q = (M5 - Ms_ - Mg_) * k
    g = alg.G(0.0, b + q)
    P(f"  log M200 = {lm}: M_tot(R500)/M500 = {g/k/M5:.4f} ; law alone would give {(b+alg.pstar(b))/k/M5:.3f}")

txt = "\n".join(out)
open(f"{V}/q6_q7_out.txt", "w").write(txt + "\n")
print(txt)
