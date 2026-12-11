"""Dossier 1136 (E): can the Bose condensate carry the law's phantom density? Degeneracy of the phantom
charge across SPARC and at lensing radii, for several boson masses m."""
import glob, os
import numpy as np

G = 4.30091e-6; A0 = 3493.0
H_ERG = 6.626e-27; EV_G = 1.783e-33; MSUN_KPC3 = 6.77e-32   # g/cm^3 per Msun/kpc^3
out = []
def say(s=""):
    print(s); out.append(s)

def psi(gb):
    gb = np.asarray(gb, float); lo = np.zeros_like(gb); hi = np.full_like(gb, A0 * (1 - 1e-13))
    for _ in range(90):
        mid = 0.5 * (lo + hi); f = 2 * mid * ((1 - mid / A0)**-0.5 - 1) - gb
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return 0.5 * (lo + hi)

def degeneracy(rho_msun_kpc3, sigma_kms, m_ev):
    rho = rho_msun_kpc3 * MSUN_KPC3; s = sigma_kms * 1e5; m = m_ev * EV_G
    return rho * H_ERG**3 / ((2 * np.pi)**1.5 * m**4 * s**3)

# quality selection from the MRT table
D = "/home/claude/depot_gkr/data/sparc"
mrt = open(f"{D}/SPARC_Lelli2016c.mrt").read().splitlines()
qual = {}
for l in mrt:
    t = l.split()
    if len(t) > 17 and t[0][0].isalpha():
        try:
            qual[t[0]] = (int(t[17]), float(t[5]))
        except ValueError:
            pass
files = sorted(glob.glob(f"{D}/rotmod/*_rotmod.dat"))
pts = []
for f in files:
    name = os.path.basename(f).replace("_rotmod.dat", "")
    if name not in qual or qual[name][0] > 2 or qual[name][1] < 30:
        continue
    a = np.loadtxt(f, comments="#")
    if a.ndim == 1 or len(a) < 4:
        continue
    r, vobs, err, vg, vd, vb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
    vb2 = np.abs(vg) * vg + 0.5 * np.abs(vd) * vd + 0.7 * np.abs(vb) * vb
    gb = np.clip(vb2, 1e-6, None) / r
    q = psi(gb)
    Mq = q * r**2 / G
    rho = np.gradient(Mq, r) / (4 * np.pi * r**2)
    for i in range(len(r)):
        if rho[i] > 0:
            pts.append((name, r[i], vobs[i], rho[i]))
say(f"SPARC points used: {len(pts)} from {len(set(p[0] for p in pts))} galaxies")
rho = np.array([p[3] for p in pts]); v = np.array([p[2] for p in pts])
for fac, lab in ((np.sqrt(2), "V/sqrt2"), (2.0, "V/2")):
    for m in (1.8, 10, 30, 100, 300):
        Dg = degeneracy(rho, v / fac, m)
        bad = np.mean(Dg < 2.612)
        say(f"sigma={lab} m={m:6.1f} eV: fraction of points where law cannot be carried (D<2.612) = {bad:.3f}; median D = {np.median(Dg):.2e}")
# largest m with >= 95% carried
for fac, lab in ((np.sqrt(2), "V/sqrt2"), (2.0, "V/2")):
    ms = np.logspace(-1, 3, 400)
    ok = [m for m in ms if np.mean(degeneracy(rho, v / fac, m) < 2.612) <= 0.05]
    say(f"sigma={lab}: m_max(95% of SPARC points) = {max(ok):.1f} eV")

say("")
say("=== large radii (deep law, isothermal phantom) ===")
for Mb in (1e9, 1e10, 1e11):
    Vf = (G * Mb * A0)**0.25
    for r in (100.0, 300.0):
        rho_ph = Vf**2 / (4 * np.pi * G * r**2)
        # m where D = 2.612
        mm = (rho_ph * MSUN_KPC3 * H_ERG**3 / (2.612 * (2 * np.pi)**1.5 * (Vf / np.sqrt(2) * 1e5)**3))**0.25 / EV_G
        say(f"M_b={Mb:.0e} (Vf={Vf:.0f}) r={r:.0f} kpc: rho_ph={rho_ph:.2e} Msun/kpc^3 -> law carried only for m < {mm:.2f} eV")
open("/home/claude/gkr/dossier_1136/E/out_e1136.txt", "w").write("\n".join(out) + "\n")
