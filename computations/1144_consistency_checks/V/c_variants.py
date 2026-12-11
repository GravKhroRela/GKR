"""Point C: sensitivity of the SPARC charge budget to the domain definition (to locate the article's 169/175)."""
import sys
sys.path.insert(0, "/home/claude/gkr/dossier_1144/V")
exec(open("/home/claude/gkr/dossier_1144/V/c_sparc_budget.py").read().split("tab = read_mrt()")[0])
tab = read_mrt()
data = []
for f in sorted(glob.glob(ROT + "*_rotmod.dat")):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    d = np.loadtxt(f)
    R, Vg, Vd, Vb = d[-1, 0], d[-1, 3], d[-1, 4], d[-1, 5]
    Vbar2 = Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)
    Mph = R**2 * law_q(np.array([max(Vbar2, 1e-9) / R]))[0] / G
    L, MHI, Q = tab[name]
    fb = Vb**2 / max(Vd**2 + Vb**2, 1e-9)
    Mb = (0.5 * (1 - fb) + 0.7 * fb) * L + 1.33 * MHI
    data.append((name, R, Mb, Mph, Q))
def wall_mass(h, thr):
    Rw = brentq(lambda r: h.rho_c(r) - thr * RHOBAR, 1e-3 * h.rs, 100 * h.R200)
    return h.Mc(Rw), Rw
for fac in (1, 2):
    hs = [domain(x[2], fac) for x in data]
    for thr in (12.55, 25.1, 50, 100, 200, 500, 1000, 2000):
        n = 0; bad = []
        for x, h in zip(data, hs):
            M, Rw = wall_mass(h, thr)
            if M >= x[3]: n += 1
            else: bad.append(x[0])
        print(f"x{fac} wall {thr:7.2f} rhobar: covered {n}/175  {bad[:8]}")
    n200 = sum(h.Mc(h.R200) >= x[3] for x, h in zip(data, hs))
    print(f"x{fac} charge inside R200: {n200}/175")
