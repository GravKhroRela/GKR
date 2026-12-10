"""Dossier 1106, independent verifier V.
Units: km/s, kpc, Msun. Accelerations in (km/s)^2/kpc.
Run: python3 -I v1106.py
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

G = 4.30091e-6                      # kpc (km/s)^2 / Msun
A0 = 1.132e-10 * 3.0857e19 / 1e6    # a0 in (km/s)^2/kpc  (~3493)
SIG_STAR = 248.0
V_INF = 16.5
VH = 200.0                          # host isothermal circular speed
MB_MW = 6e10                        # MW baryons (variant b)
V_LMC = 92.0


def U1(p):
    """Rotor cost U1(p) (4 pi G units), p <= a0; +inf beyond."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.inf)
    ok = p <= A0
    s = np.sqrt(1 - p[ok] / A0)
    out[ok] = p[ok]**2 * (4 * (2 + s) / (3 * (1 + s)**2) - 0.5)
    return out


def dU1(p, h=1e-6):
    p = np.asarray(p, float)
    e = h * A0
    return (U1(p + e) - U1(p - e)) / (2 * e)


def U_lam(lam, p):
    """U_lambda(p) = lam U1(p/lam) + (1-lam) p^2/(2 lam)  (from U_l(l q) identity)."""
    return lam * U1(p / lam) + (1 - lam) * p**2 / (2 * lam)


# ---------------------------------------------------------------- A. algebra
def part_A():
    print("=== A. Algebra checks")
    q = np.linspace(0.01, 0.99, 50) * A0
    t = 1 - np.sqrt(1 - q / A0)            # q = a0 t (2 - t)
    for lam in (0.3, 0.7, 1.0):
        lhs = U_lam(lam, lam * q)
        rhs = lam * A0**2 * (4 / 3 * t**2 * (3 - t) - lam / 2 * t**2 * (2 - t)**2)
        print(f"  lam={lam}: max rel diff U_lam(lam q) vs appendix formula = "
              f"{np.max(np.abs(lhs - rhs) / rhs):.2e}")
    print(f"  U1(a0)/a0^2 = {U1(np.array([A0]))[0] / A0**2:.6f} (13/6 = {13/6:.6f})")
    # Jensen: joint (aligned) vs separable at Lambda = 1
    qs, qh = 0.3 * A0, 0.1 * A0
    w = np.linspace(0, 1, 11)
    joint = U1(w * qs + (1 - w) * qh)
    sep = w * U1(np.array([qs])) + (1 - w) * U1(np.array([qh])) \
        + (qs**2 + qh**2) / 2 * w * (1 - w)
    print("  w   joint(aligned)/a0^2   separable/a0^2")
    for wi, j, s in zip(w[::2], joint[::2], sep[::2]):
        print(f"  {wi:.1f}  {j / A0**2:.5f}   {s / A0**2:.5f}")
    # anti-aligned: min |X|
    wstar = qh / (qs + qh)
    print(f"  anti-aligned: w*={wstar:.3f}, |X|=0, joint cost 0 < min vertex "
          f"{min(U1(np.array([qs]))[0], U1(np.array([qh]))[0]) / A0**2:.4f} a0^2")


# ---------------------------------------------------------------- data
def load():
    rows = []
    with open("/home/claude/depot_gkr/data/astro/dsph_847.csv") as f:
        lines = [l for l in f if not l.startswith("#")]
    hdr = lines[0].strip().split(",")
    for l in lines[1:]:
        v = l.strip().split(",")
        d = dict(zip(hdr, v))
        rows.append(dict(name=d["nom"], D=float(d["dGC"]), rperi=float(d["rperi"]),
                         sig=float(d["sig"]), rh=float(d["rh_sph"]) / 1e3,
                         Ms=10**float(d["logMs"])))
    return rows


def qh_of(D, variant):
    q = VH**2 / D
    if variant == "b":
        q -= G * MB_MW / D**2
    return q


# ---------------------------------------------------------------- B. r_x, r_J
def part_B(rows):
    print("\n=== B/C. Crossing radius r_x (q_s = q_h) and Jacobi radius r_J")
    print("  isothermal satellite V_s^2 = 3 sigma^2, host isothermal 200 km/s;"
          " q_h variant a = V_h^2/D, b = minus MW baryons 6e10")
    print(f"  {'name':10s} {'D':>6s} {'V_s':>6s} {'r_x(a)':>7s} {'r_x(b)':>7s} "
          f"{'r_J':>6s} {'r_x/r_J':>7s} {'r_x/rh':>6s} {'M(<r_x)':>9s} {'M(<r_J)':>9s} "
          f"{'r_x@peri':>8s}")
    out = []
    for r in rows:
        Vs = np.sqrt(3) * r["sig"]
        D = r["D"]
        rxa = Vs**2 / qh_of(D, "a")
        rxb = Vs**2 / qh_of(D, "b")
        rJ = D * Vs / (np.sqrt(2) * VH)
        rxp = Vs**2 / qh_of(r["rperi"], "a")
        Mx = Vs**2 * rxa / G
        MJ = Vs**2 * rJ / G
        print(f"  {r['name']:10s} {D:6.1f} {Vs:6.1f} {rxa:7.3f} {rxb:7.3f} {rJ:6.2f} "
              f"{rxa / rJ:7.3f} {rxa / r['rh']:6.2f} {Mx:9.2e} {MJ:9.2e} {rxp:8.3f}")
        out.append(dict(r, Vs=Vs, rx=rxa, rJ=rJ))
    return out


def part_C():
    print("\n  LMC (V = 92 km/s isothermal; baryons 3.3e9 Hernquist a = 1.5 kpc variant)")
    Mb, ab = 3.3e9, 1.5
    for D in (50.0, 100.0, 150.0, 250.0):
        for var in ("a", "b"):
            qh = qh_of(D, var)
            # charge field only: V^2/r - baryon field
            rr = np.linspace(0.1, 300, 300000)
            qs_tot = V_LMC**2 / rr
            qs_ch = qs_tot - G * Mb / (rr + ab)**2
            rx_tot = rr[np.argmin(np.abs(qs_tot - qh))]
            rx_ch = rr[np.argmin(np.abs(qs_ch - qh))]
            rJ = D * V_LMC / (np.sqrt(2) * VH)
            Mx = V_LMC**2 * rx_ch / G - Mb * rx_ch**2 / (rx_ch + ab)**2
            MJ = V_LMC**2 * rJ / G - Mb * rJ**2 / (rJ + ab)**2
            print(f"  D={D:5.0f} q_h({var})  r_x={rx_tot:6.2f} (charge only {rx_ch:6.2f}) "
                  f"r_J={rJ:6.2f}  M_ch(<r_x)={Mx:8.2e}  M_ch(<r_J)={MJ:8.2e}  "
                  f"reflex(r_x)={21 * Mx / 1.4e11:4.1f}-{25 * Mx / 1.4e11:4.1f}  "
                  f"reflex(r_J)={21 * MJ / 1.4e11:4.1f}-{25 * MJ / 1.4e11:4.1f} km/s")
    # NFW LMC of 1.4e11 (c=10): self-consistent Jacobi radius at D = 50
    M200, c = 1.4e11, 10.0
    rho_c = 3 * 70.0**2 / (8 * np.pi * G) / 1e6   # Msun/kpc^3 (H0=70)
    r200 = (3 * M200 / (4 * np.pi * 200 * rho_c))**(1 / 3)
    rs = r200 / c
    mu = lambda x: np.log(1 + x) - x / (1 + x)
    Mnfw = lambda r: M200 * mu(r / rs) / mu(c)
    for D in (50.0, 100.0):
        r = np.linspace(0.1, r200, 200000)
        rJ = r[np.argmin(np.abs(r**3 - G * Mnfw(r) * D**2 / (2 * VH**2)))]
        qh = qh_of(D, "a")
        rx = r[np.argmin(np.abs(G * (Mnfw(r) - 0) / r**2 - qh))]
        print(f"  NFW LMC 1.4e11 c=10 (r200={r200:.0f}): D={D:.0f} r_J={rJ:.1f} "
              f"M(<r_J)={Mnfw(rJ):.2e}; r_x={rx:.1f} M(<r_x)={Mnfw(rx):.2e}; "
              f"reflex(r_J)~{21 * Mnfw(rJ) / 1.4e11:.0f}-{25 * Mnfw(rJ) / 1.4e11:.0f} km/s")


# ---------------------------------------------------------------- D. stability with K_u
def stability(Vs, rc, D, R, mode, qh_var="a", N=500, L=16, Mb=0.0, ab=1.0):
    """Quadratic form  2 sig*^2 Vinf^2 |grad u|^2 + c(r,mu)/4 u^2  on ball R, u(R)=0
    (energy x 4piG/pi^2; two state fields u_h = 1 - u_s -> doubled stiffness).
    Returns s_crit: factor by which the potential term must be multiplied to
    destabilise u_s = 0 (s_crit > 1 => u_s = 0 is the global minimum)."""
    h = R / N
    r = (np.arange(N) + 0.5) * h
    rf = np.arange(1, N + 1) * h
    qh = qh_of(D, qh_var)
    qs = Vs**2 * r / (r**2 + rc**2) - G * Mb / (r + ab)**2
    qs = np.maximum(qs, 0)
    K = 2 * SIG_STAR**2 * V_INF**2
    if mode == "sep":        # e'(0) lower bound U1(qs)-U1(qh), isotropic
        U1s = np.minimum(U1(qs), 1e3 * A0**2)
        A = U1s - U1(np.full(N, qh))
        B = np.zeros(N)
    elif mode == "vec":      # joint, X = sum lam_k P_k, c = U1'(qh)(qs mu - qh)
        d = dU1(np.array([qh]))[0]
        A = -d * qh * np.ones(N)
        B = d * qs
    elif mode == "P0":       # per-domain latent heat + separable cost
        U1s = np.minimum(U1(qs), 1e3 * A0**2)
        fpG_rho_s = Vs**2 * (r**2 + 3 * rc**2) / (r**2 + rc**2)**2
        A = U1s - U1(np.full(N, qh)) - SIG_STAR**2 * (fpG_rho_s - VH**2 / D**2)
        B = np.zeros(N)
    A = A / 4
    B = B / 4
    # radial stiffness (Dirichlet at R through half cell)
    main = np.zeros(N)
    off = np.zeros(N - 1)
    w = rf[:-1]**2 / h
    main[:-1] += w
    main[1:] += w
    off -= w
    main[-1] += 2 * R**2 / h
    S1 = sp.diags([main, off, off], [0, 1, -1])
    Mr = sp.diags(r**2 * h)
    blocksS, blocksV = [], []
    ang = np.array([2 / (2 * l + 1) for l in range(L)])
    S = sp.block_diag([K * ang[l] * (S1 + l * (l + 1) * sp.diags(h * np.ones(N)))
                       for l in range(L)]).tocsc()
    V = sp.block_diag([ang[l] * sp.diags(A * r**2 * h) for l in range(L)]).tolil()
    if np.any(B != 0):
        Bm = sp.diags(B * r**2 * h)
        V = V.tocsr()
        cpl = []
        for l in range(L - 1):
            m = 2 * (l + 1) / ((2 * l + 1) * (2 * l + 3))
            cpl.append((l, l + 1, m))
        Vb = sp.lil_matrix((N * L, N * L))
        for (l1, l2, m) in cpl:
            Vb[l1 * N:(l1 + 1) * N, l2 * N:(l2 + 1) * N] = m * Bm
            Vb[l2 * N:(l2 + 1) * N, l1 * N:(l1 + 1) * N] = m * Bm
        V = V + Vb.tocsr()
    V = sp.csc_matrix(V)
    # largest mu with  -V x = mu S x ; s_crit = 1/mu_max
    mu = spla.eigsh(-V, k=1, M=S, which="LA", return_eigenvectors=False)[0]
    return np.inf if mu <= 0 else 1 / mu


def part_D(sats):
    print("\n=== D. Global stability of 'satellite charge = dust everywhere' (u_s = 0 on r < r_J)"
          "\n  s_crit = factor on the gain needed to destabilise; > 1 means u_s = 0 is the"
          "\n  global minimum (P1 bounds) / stable (P0). Doubled stiffness K_u (u_h = 1 - u_s).")
    print(f"  {'name':10s} {'R=r_J':>6s} {'P1 sep':>8s} {'P1 vec':>8s} {'P1 vec(2R)':>10s} {'P0':>8s}")
    for s in sats:
        rc = s["rh"]
        R = s["rJ"]
        a = stability(s["Vs"], rc, s["D"], R, "sep")
        b = stability(s["Vs"], rc, s["D"], R, "vec")
        b2 = stability(s["Vs"], rc, s["D"], 2 * R, "vec")
        c = stability(s["Vs"], rc, s["D"], R, "P0")
        print(f"  {s['name']:10s} {R:6.2f} {a:8.2f} {b:8.2f} {b2:10.2f} {c:8.3f}")
    for D in (50.0, 100.0):
        R = D * V_LMC / (np.sqrt(2) * VH)
        for rc in (1.0, 3.0):
            a = stability(V_LMC, rc, D, R, "sep", Mb=3.3e9, ab=1.5)
            b = stability(V_LMC, rc, D, R, "vec", Mb=3.3e9, ab=1.5)
            b2 = stability(V_LMC, rc, D, 2 * R, "vec", Mb=3.3e9, ab=1.5)
            c = stability(V_LMC, rc, D, R, "P0", Mb=3.3e9, ab=1.5)
            print(f"  LMC D={D:3.0f} rc={rc:.0f} R={R:5.1f}  {a:8.2f} {b:8.2f} {b2:10.2f} {c:8.3f}")
    # convergence check
    s = sats[0]
    for N, L in ((250, 10), (500, 16), (800, 24)):
        print(f"  convergence Draco vec N={N} L={L}: "
              f"{stability(s['Vs'], s['rh'], s['D'], s['rJ'], 'vec', N=N, L=L):.3f}")
    # analytic estimate: separable, uniform gain U1(qh) on ball R: s = (q_h R/(4 pi sig V))^-2 approx
    print("  analytic ball bound (gain U1(q_h)~q_h^2/2 uniform): s_crit >= "
          "(4 pi sig* V_inf / (q_h R))^2 = (4 pi sig* V_inf sqrt2 / (V_h V_s))^2 for R=r_J")
    for name, Vs in [("Fornax", np.sqrt(3) * 12.1), ("Draco", np.sqrt(3) * 9.55), ("LMC", 92.0)]:
        print(f"    {name:7s} V_s={Vs:5.1f}: >= {(4 * np.pi * SIG_STAR * V_INF * np.sqrt(2) / (VH * Vs))**2:6.1f}"
              f"  (V_s crit ~ {4 * np.pi * SIG_STAR * V_INF * np.sqrt(2) / VH:.0f} km/s)")


if __name__ == "__main__":
    part_A()
    rows = load()
    sats = part_B(rows)
    part_C()
    part_D(sats)
