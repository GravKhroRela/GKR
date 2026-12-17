"""Q4: heating of a dwarf-spheroidal charge by a thermostat sigma^2 -> Theta.

(1) Theta imposed = host temperature at distance D (protocol premise).
(2) Local candidate Theta = a0 p^2 / (2 |grad p|), p = p(|b_host + b_sat|),
    computed in 3D (finite differences) inside the satellite.
Binding: SIS satellite with V_c^2 = 3 sigma_obs^2 truncated at the Jacobi
radius r_J = D V_c / (sqrt 3 V_h); v_esc^2(r) = 2 V_c^2 (1 + ln(r_J / r)).
Heating law (generic): d sigma^2/dt = (Theta - sigma^2)/tau_th.
Data (read only): /home/claude/depot_gkr/data/astro/dsph_847.csv (LVDB,
M/L_V = 2; Plummer a = rh_sph; r_1/2 = 4a/3), as in dossier 1100.
"""
import numpy as np
from core import G, A0, law_p, law_Vpp

DATA = "/home/claude/depot_gkr/data/astro/dsph_847.csv"
KMS_KPC_MYR = 977.8                     # 1 kpc/(km/s) in Myr


def load():
    with open(DATA) as f:
        lines = [l for l in f if not l.startswith("#") and l.strip()]
    hdr = lines[0].strip().split(",")
    rows = []
    for l in lines[1:]:
        v = l.strip().split(",")
        rows.append({h: (v[i] if i == 0 else float(v[i])) for i, h in enumerate(hdr)})
    return rows


def bvec(x, Mh, D, Ms, a):
    """baryonic field (vector, units a0) at positions x (N,3) in the satellite
    frame; host point mass at (-D,0,0); satellite Plummer (Ms, a) at origin."""
    xh = x + np.array([D, 0.0, 0.0])
    rh = np.linalg.norm(xh, axis=1)[:, None]
    gh = -G * Mh * xh / rh**3
    rs2 = np.sum(x**2, axis=1)[:, None]
    gs = -G * Ms * x / (rs2 + a * a) ** 1.5
    return (gh + gs) / A0


def theta_local(x, Mh, D, Ms, a, h=1e-4):
    """Theta = a0 p^2/(2|grad p|), p = p(|b|); grad by central differences."""
    def pfun(y):
        return law_p(np.linalg.norm(bvec(y, Mh, D, Ms, a), axis=1))
    p0 = pfun(x)
    grad = np.zeros_like(x)
    for k in range(3):
        e = np.zeros(3); e[k] = h
        grad[:, k] = (pfun(x + e) - pfun(x - e)) / (2 * h)
    return A0 * p0**2 / (2 * np.linalg.norm(grad, axis=1))


def theta_host(D, Mh):
    b = G * Mh / D**2 / A0
    db = -2 * b / D
    p = law_p(b)
    return float(A0 * p**2 / (2 * abs(db / law_Vpp(b))))


def rho_host_law(D, Mh):
    """charge density of the host at the law: 4piG rho = (1/r^2) d(r^2 a0 p)/dr"""
    h = 1e-4 * D
    f = lambda r: r**2 * A0 * law_p(G * Mh / r**2 / A0)
    return float((f(D + h) - f(D - h)) / (2 * h) / D**2 / (4 * np.pi * G))


def dirs():
    return np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)


def heating_time(theta, s0sq, s1sq, tau):
    """time for sigma^2 to go from s0sq to s1sq under relaxation to theta"""
    if theta <= s1sq:
        return np.inf
    return tau * np.log((theta - s0sq) / (theta - s1sq))


def report(name, Ms, a, sig, D, Vh, Mh):
    r12 = 4 * a / 3
    Vc2 = 3 * sig**2
    rJ = D * np.sqrt(Vc2) / (np.sqrt(3) * Vh)
    vesc2 = 2 * Vc2 * (1 + np.log(rJ / r12))
    th_h = theta_host(D, Mh)
    x12 = r12 * dirs()
    th_loc12 = theta_local(x12, Mh, D, Ms, a)
    th_loc0 = theta_local(np.array([[1e-3, 1e-3, 1e-3]]), Mh, D, Ms, a)[0]
    # isolated satellite (no host)
    th_iso12 = theta_local(x12, 0.0, D, Ms, a)
    rho_h = rho_host_law(D, Mh)
    rho_bar = 3 * (Vc2 * r12 / G) / (4 * np.pi * r12**3)
    tcross = r12 / np.sqrt(th_h) * KMS_KPC_MYR
    return dict(name=name, D=D, r12=r12, sig=sig, rJ=rJ, vesc=np.sqrt(vesc2),
                sig_h=np.sqrt(th_h), sig_loc0=np.sqrt(th_loc0),
                sig_loc12_min=np.sqrt(th_loc12.min()), sig_loc12_max=np.sqrt(th_loc12.max()),
                sig_iso12=np.sqrt(np.median(th_iso12)),
                f_unb_h=th_h / (vesc2 / 3), f_unb_loc=np.median(th_loc12) / (vesc2 / 3),
                t_heat_h=heating_time(th_h, sig**2, vesc2 / 3, 1.0),
                t_heat_loc=heating_time(np.median(th_loc12), sig**2, vesc2 / 3, 1.0),
                tcross=tcross, rho_h=rho_h, rho_bar=rho_bar,
                theta_ratio=th_h / np.median(th_loc12))


def show(rows, title):
    print(f"\n### {title}")
    print(" name        D    r1/2  sig_obs  r_J   v_esc | sig_host  sig_loc(0)  sig_loc(r1/2) [min,max]  sig_iso |"
          " Th_h/(v_esc^2/3)  Th_loc/(v_esc^2/3) | t_heat/tau (host, loc)  t_cross(Myr) | rho_h  rho_bar(<r1/2)")
    for o in rows:
        print(f" {o['name']:10s} {o['D']:5.0f} {o['r12']:5.2f} {o['sig']:6.1f} {o['rJ']:5.2f} {o['vesc']:6.1f} |"
              f" {o['sig_h']:7.1f}  {o['sig_loc0']:8.1f}   [{o['sig_loc12_min']:6.1f},{o['sig_loc12_max']:6.1f}]"
              f"   {o['sig_iso12']:6.1f} | {o['f_unb_h']:8.1f}  {o['f_unb_loc']:8.2f} |"
              f" {o['t_heat_h']:.4f}  {o['t_heat_loc']:.4f}   {o['tcross']:6.1f} |"
              f" {o['rho_h']:.2e} {o['rho_bar']:.2e}")


if __name__ == "__main__":
    for Vh in [200.0, 173.27]:
        Mh = Vh**4 / (G * A0)
        print(f"\n======== host: point mass M_b = {Mh:.3e} Msun (V_f = {Vh} km/s)")
        gen = []
        for D in [50.0, 75.0, 100.0]:
            for Ms in [1e5, 1e6, 1e7]:
                gen.append(report(f"M*={Ms:.0e}", Ms, 0.3 * 3 / 4, 10.0, D, Vh, Mh))
        show(gen, "generic sphéroïde: sigma = 10 km/s, r_1/2 = 0.3 kpc")
        uf = []
        for D in [30.0, 50.0, 100.0]:
            for Ms in [1e3, 1e4]:
                uf.append(report(f"UF M*={Ms:.0e}", Ms, 0.04 * 3 / 4, 4.0, D, Vh, Mh))
        show(uf, "generic ultra-faint: sigma = 4 km/s, r_1/2 = 0.04 kpc")
        ds = []
        for d in load():
            Ms = 10 ** d["logMs"]
            a = d["rh_sph"] / 1000.0
            for D, tag in [(d["dGC"], ""), (d["rperi"], "@peri")]:
                ds.append(report(d["nom"] + tag, Ms, a, d["sig"], D, Vh, Mh))
        show(ds, "8 classical dSph (LVDB, M/L=2) at d_GC and pericentre")
