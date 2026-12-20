# v1277_chiffres.py -- V, dossier 1277 : chiffrage Q2-Q5
import numpy as np
from scipy.integrate import solve_bvp, quad
from scipy.optimize import brentq

out = []
def P(s):
    print(s); out.append(s)

G = 6.674e-11; Msun = 1.989e30; kpc = 3.0857e19; pc = kpc / 1e3
a0 = 1.132e-10
kap = 0.1  # kpc^2
hP = 6.626e-34; hbar = hP / (2 * np.pi); eV = 1.602e-19; c = 2.998e8

def gap_y(q_over_a0):
    # q = 6 a0 y K(y), K = sqrt(1+9y^2) - 3y ; inversion exacte
    return brentq(lambda y: 6 * y * (np.sqrt(1 + 9 * y * y) - 3 * y) - q_over_a0, 0, 1e3)

# ---------- verification de la loi de champ faible
for ys in (1e-3, 1e-4):
    gb = 2 * 6 * ys * (1 - (np.sqrt(1 + 9 * ys**2) - 3 * ys))   # g_b/a0 exact
    P(f"y={ys:g}: g_b/a0 exact = {gb:.4e} (approx 36 y^2 = {36*ys**2:.4e}) ; q/a0 = {6*ys*(np.sqrt(1+9*ys**2)-3*ys):.4e}")

# ---------- Q2 : point-selle
# facteurs du solveur AQUAL profond (v1277_aqual_selle_out.txt, h = 0.01 D)
f_aq = {0.6: 0.247, 0.1: 0.364}
shift = {0.6: 0.5719 - 0.5635, 0.1: 0.7848 - 0.7597}
cases = [("Voie lactee - M31", 1.0e11, 6.0e10, 780.0), ("galaxie - satellite", 6.0e10, 6.0e9, 50.0)]
P("\n=== Q2 point-selle ===")
Lc_univ = None
# equation universelle de coeur avec cohesion (regime profond, symetrie spherique, source lineaire g_b = lam r)
# W^2 - (W'' + 2W'/x - 2W/x^2) = x ; W(0)=0 ; W -> sqrt(x) - 5/(8 x^2)
def univ():
    x0, x1 = 1e-3, 40.0
    x = np.linspace(x0, x1, 4000)
    def f(x, Y):
        W, Wp = Y
        return np.vstack([Wp, W**2 - x - 2 * Wp / x + 2 * W / x**2])
    def bc(Ya, Yb):
        return np.array([Ya[0] - x0 * Ya[1], Yb[0] - (np.sqrt(x1) - 5 / (8 * x1**2))])
    Y0 = np.vstack([np.sqrt(x) * np.tanh(x), 0.5 / np.sqrt(x)])
    s = solve_bvp(f, bc, x, Y0, tol=1e-8, max_nodes=200000)
    return s
sU = univ()
cslope = sU.sol(1e-3)[1]
xx = np.linspace(1e-3, 40, 200000); WW = sU.sol(xx)[0]
x10 = xx[np.where(np.abs(WW / np.sqrt(xx) - 1) < 0.1)[0][0]]
P(f"coeur universel (cohesion, profond) : converge={sU.status==0}, W'(0)={cslope:.4f}, W/sqrt(x) a 10% pour x>{x10:.3f}")
def size_from_univ(ys, lam, L):
    # rayon ou q = 6 a0 ys ; q = sqrt(a0 lam L) W(r/L) ; lam en a0/kpc
    target = 6 * ys / np.sqrt(lam * L)
    if target > WW.max(): return np.nan
    return L * xx[np.argmax(WW >= target)]

for name, M1, M2, D in cases:
    r = M2 / M1; ratio_key = 0.6 if abs(r - 0.6) < 1e-6 else 0.1
    d1 = D / (1 + np.sqrt(r)); d2 = D - d1
    g1 = G * M1 * Msun / (d1 * kpc)**2 / a0       # en a0
    lamN = g1 * (1 / d1 + 1 / d2)                 # a0 / kpc ; T = lamN diag(-1,-1,2)
    f = f_aq[ratio_key]; lam = f * lamN
    P(f"\n{name}: M1={M1:.1e}, M2={M2:.1e}, D={D} kpc ; selle newtonien a {d1:.1f} kpc de M1 / {d2:.1f} kpc de M2")
    P(f"  champ d'un corps au selle g1 = {g1:.3e} a0 ; lam_N = {lamN:.3e} a0/kpc ; facteur AQUAL f = {f}")
    P(f"  zero de la loi (AQUAL profond) deplace de {shift[ratio_key]*D:.1f} kpc vers M2 (Newton -> loi)")
    Vdom = 4 / 3 * np.pi * (D / 2)**3
    L = (kap**2 / lam)**0.2   # kpc  (a0=1)
    qL = np.sqrt(lam * L)     # q a r=L en a0
    P(f"  cohesion : L=(kap^2 a0/lam)^(1/5) = {L:.2f} kpc ; q(L)~{qL:.3e} a0, y(L)~{gap_y(qL):.2e} ; regime lineaire pour r < ~{x10*L:.2f} kpc")
    for ys in (1e-3, 1e-4):
        gs = 36 * ys**2
        for lab, lm in (("Newton ponctuel", lamN), ("AQUAL profond", lam)):
            az = gs / (2 * lm); aR = gs / lm
            V = 4 / 3 * np.pi * aR**2 * az
            P(f"  y<{ys:g} sans cohesion [{lab}] : demi-axes a_z={az:.3g} kpc, a_R={aR:.3g} kpc ; V={V:.3g} kpc^3 ; fraction du volume (sphere de rayon D/2) = {V/Vdom:.2e}")
        rc = size_from_univ(ys, lam, L)
        P(f"  y<{ys:g} avec cohesion (modele spherique, lam_eff = f lam_N) : rayon ~ {rc:.3g} kpc ; fraction ~ {(rc/(D/2))**3:.2e}")
    # perturbation s : saut a la frontiere
    for s, lab, eps in ((1e-3, 'h', 6 * 1e-3), (1e-3, 'theta', 6 * 1e-3 * np.log(2)), (1e-3, 'w', 12 / np.pi * 1e-3)):
        gs = 36 * s**2
        P(f"  perturbation {lab}=s={s:g}: a la frontiere y=s, loi exacte q={6*s:.2e} a0 ; sous-critique g_b/eps_G={gs/eps:.2e} a0 (rapport {gs/eps/(6*s):.3f})")
    P(f"  ecart maximal du champ dans la bulle ~ 6 a0 s = {6e-3*a0:.2e} m/s^2 (s=1e-3), {6e-4*a0:.2e} (s=1e-4)")

# ---------- Q3 : centre des galaxies
P("\n=== Q3 centre ===")
Gk = 4.301e-3  # pc (km/s)^2 / Msun
kms2pc = 1e6 / pc   # (km/s)^2/pc -> m/s^2
def disk_center(Sig0, Rd, z0):
    # T_R = pi G Sig0 Rd^2 * int k^2/(1+k^2Rd^2)^1.5/(1+k z0) dk ; unites pc, Msun
    I = quad(lambda k: k**2 / (1 + (k * Rd)**2)**1.5 / (1 + k * z0), 0, np.inf, limit=400)[0]
    TR = np.pi * Gk * Sig0 * Rd**2 * I            # (km/s)^2/pc^2
    rho0 = Sig0 / (2 * z0)
    Tz = 4 * np.pi * Gk * rho0 - 2 * TR
    return TR * kms2pc / a0 * 1e3, Tz * kms2pc / a0 * 1e3, rho0   # en a0/kpc
for name, Sig0, Rd, z0 in (("disque LSB (Sig0=20 Msun/pc2, Rd=2 kpc, z0=0.3 kpc)", 20, 2000, 300),
                           ("disque type VL sans bulbe ni TN (Sig0=800, Rd=2.6 kpc, z0=0.3 kpc)", 800, 2600, 300)):
    TR, Tz, rho0 = disk_center(Sig0, Rd, z0)
    P(f"{name}: T_R={TR:.3e} a0/kpc, T_z={Tz:.3e} a0/kpc, rho0={rho0:.3f} Msun/pc3")
    for ys in (1e-3, 1e-4):
        gs = 36 * ys**2
        P(f"   y<{ys:g} sans cohesion : R<{gs/TR*1e3:.3g} pc, |z|<{gs/Tz*1e3:.3g} pc")
    lam = (TR**2 * Tz)**(1 / 3)
    L = (kap**2 / lam)**0.2
    P(f"   cohesion : lam_eff={lam:.3e} a0/kpc, L={L:.3f} kpc, g_b(L)~{lam*L:.3f} a0 (profond si <<1)")
    for ys in (1e-3, 1e-4):
        P(f"   y<{ys:g} avec cohesion (modele spherique profond) : r ~ {size_from_univ(ys, lam, L)*1e3:.3g} pc")
    # granularite stellaire (Holtsmark), etoiles de 0.5 Msun
    n = rho0 / 0.5
    FH = 2.60 * Gk * 0.5 * n**(2 / 3) * kms2pc / a0
    P(f"   champ granulaire de Holtsmark ~ {FH:.2e} a0 -> y_gran ~ {gap_y(np.sqrt(FH)):.2e} ; separation stellaire ~ {n**(-1/3):.2f} pc")

# cohesion pleine (V' complet) au centre d'une sphere homogene, pour verifier le regime non profond
def Vp(Pq): return 2 * Pq * ((1 - Pq)**-0.5 - 1)
def Vinv(g): return brentq(lambda p: Vp(p) - g, 0, 1 - 1e-15)
for rho in (0.01, 0.1, 1.0):   # Msun/pc3
    Lam = 4 * np.pi / 3 * Gk * rho * kms2pc / a0 * 1e3   # a0/kpc
    L = (kap**2 / Lam)**0.2
    x0, x1 = 1e-4 * L, 8 * L
    def f(r, Y):
        Pq, Pp = Y
        return np.vstack([Pp, (Vp(np.clip(Pq, 0, 0.999)) - Lam * r) / kap - 2 * Pp / r + 2 * Pq / r**2])
    def bc(Ya, Yb): return np.array([Ya[0] - x0 * Ya[1], Yb[0] - Vinv(Lam * x1)])
    rr = np.linspace(x0, x1, 3000)
    Y0 = np.vstack([np.array([Vinv(Lam * r) for r in rr]) * np.tanh(rr / L), np.full_like(rr, 0.1)])
    s = solve_bvp(f, bc, rr, Y0, tol=1e-7, max_nodes=200000)
    rf = np.linspace(x0, x1, 100000); Pf = s.sol(rf)[0]
    res = []
    for ys in (1e-3, 1e-4):
        qt = 6 * ys * (np.sqrt(1 + 9 * ys**2) - 3 * ys)
        rc = rf[np.argmax(Pf >= qt)] if Pf.max() > qt else np.nan
        r0 = gs_ = 36 * ys**2 / Lam
        res.append(f"y<{ys:g}: r={rc*1e3:.3g} pc (sans cohesion {36*ys**2/Lam*1e3:.3g} pc ; profond)")
    P(f"sphere homogene rho0={rho} Msun/pc3: Lam={Lam:.3e} a0/kpc, L={L:.3f} kpc, BVP ok={s.status==0}, pente centrale P'(0)={s.sol(x0)[1]:.3e} /kpc ; " + " ; ".join(res))

# trou noir central avec cohesion : q(0) = G M / (2 kappa)
for Mbh in (4.3e6, 1e8):
    A = G * Mbh * Msun / (2 * kap * kpc**2) / a0
    P(f"TN {Mbh:.1e} Msun : q(0)=GM/(2 kappa) = {A:.3e} a0 -> y(0) = {gap_y(A):.2e}")
Mcrit = 2 * kap * kpc**2 * a0 / G / Msun
P(f"masse centrale au-dela de laquelle q(0) atteindrait a0 : {Mcrit:.2e} Msun")
# rayon d'influence d'un TN de 4.3e6 sur un coeur de 0.1 Msun/pc3
P(f"rayon ou G M_TN / r^2 = (4pi/3) G rho0 r pour 4.3e6 Msun et rho0=0.1 : {(4.3e6/(4*np.pi/3*0.1))**(1/3):.0f} pc")

# ---------- Q4 : observabilite
P("\n=== Q4 ===")
Sc = c**2 / (4 * np.pi * G) / (340 * kpc)       # kg/m^2, D_s >> D_l
for s in (1e-3, 1e-4):
    dg = 6 * s * a0
    dSig = dg / (2 * np.pi * G)
    P(f"s={s:g}: ecart de champ ~{dg:.2e} m/s^2 ; densite surfacique equivalente ~{dSig/Msun*pc**2:.2e} Msun/pc^2 ; convergence ~{dSig/Sc:.1e} (Sigma_crit={Sc/Msun*pc**2:.2e} Msun/pc^2)")
    for L_, v in ((20.8, 100.0), (0.07, 200.0)):
        t = L_ * kpc / (v * 1e3)
        P(f"   traversee de {L_} kpc a {v} km/s : t={t/3.156e13:.2f} Myr ; Delta v ~ {dg*t/1e3:.2e} km/s")
P(f"Hubble : Delta v ~ 6e-3 a0 * 13.8 Gyr = {6e-3*a0*13.8e9*3.156e7/1e3:.1f} km/s (si le traceur restait au selle)")
# point-selle Terre-Soleil
GE = 3.986e14; GS = 1.327e20; AU = 1.496e11
rs = AU * np.sqrt(GE / GS) / (1 + np.sqrt(GE / GS))
lamS = 2 * GE / rs**3 + 2 * GS / (AU - rs)**3
P(f"selle Terre-Soleil a {rs/1e3:.3g} km de la Terre ; lam={lamS:.3e} s^-2 ; a0/lam = {a0/lamS:.2f} m ; region y<1e-3 (ponctuel) ~ {36e-6*a0/lamS*1e3:.3g} mm")
P(f"longueur de cohesion minimale sqrt(kappa/2) = {np.sqrt(kap/2):.3f} kpc = {np.sqrt(kap/2)*kpc/AU:.2e} UA")

# ---------- Q5 : reseau de tourbillons
P("\n=== Q5 ===")
r = 100 * kpc
for mc2 in (2.5, 3.0):
    m = mc2 * eV / c**2; circ = hP / m
    for Vf, vrot in ((200e3, 200e3), (200e3, 20e3)):
        Om = vrot / r
        nv = 2 * Om / circ
        b = 1 / np.sqrt(nv)
        rho_s = Vf**2 / (4 * np.pi * G * r**2)
        cs = np.sqrt(4 * np.pi * G * kap * kpc**2 * rho_s)
        xi = hbar / (np.sqrt(2) * m * cs)
        frac = np.pi * xi**2 * nv
        Nv = nv * np.pi * r**2
        lt = (hbar / m) * np.log(b / xi) / (Om * r**2)   # energie du reseau / energie cinetique (ordre)
        P(f"mc2={mc2} eV, h/m={circ:.1f} m^2/s, V_f={Vf/1e3:.0f}, v_rot={vrot/1e3:.0f} km/s : Omega={Om:.2e} s^-1, n_v={nv:.2e} m^-2, "
          f"espacement b={b:.2e} m ({b/AU:.1f} UA) ; rho_s={rho_s:.2e} kg/m^3, c_s={cs:.0f} m/s, xi={xi*100:.2f} cm ; "
          f"fraction des coeurs pi xi^2 n_v={frac:.1e} ; N(<100 kpc)~{Nv:.1e} ; E_reseau/E_cin~{lt:.0e} ; lambda_dB={hP/(m*vrot):.1e} m")

open('/home/claude/dossiers/1277_points_nuls_defauts/V/v1277_chiffres_out.txt', 'w').write("\n".join(out) + "\n")
