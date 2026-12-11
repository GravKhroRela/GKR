"""Point C, complement: does the K_u layer (lam<0.9 from r_b = r_ex exp(-Delta), Delta = c(V) V_inf/V, as in 1114/V q2_scan)
reach the last measured SPARC point?  V = observed velocity at the last point; r_ex = radius where the law exhausts
the domain inventory (Hernquist baryons with the galaxy's Mb)."""
exec(open("/home/claude/gkr/dossier_1144/V/c_sparc_budget.py").read().split("tab = read_mrt()")[0])
VINF = 16.5
def cfac(V): return 4.4 if V >= 100 else 4.4 + (100 - V) / 50
tab = read_mrt()
for fac in (1, 2):
    n_in = 0; bad = []
    for f in sorted(glob.glob(ROT + "*_rotmod.dat")):
        name = os.path.basename(f).replace("_rotmod.dat", "")
        d = np.loadtxt(f); R, Vo, Vg, Vd, Vb = d[-1, 0], d[-1, 1], d[-1, 3], d[-1, 4], d[-1, 5]
        L, MHI, Q = tab[name]
        fb = Vb**2 / max(Vd**2 + Vb**2, 1e-9)
        Mb = (0.5 * (1 - fb) + 0.7 * fb) * L + 1.33 * MHI
        h = domain(Mb, fac)
        rex = brentq(lambda r: h.Mlaw(r)[0] - h.Mc_tot, 0.1, 1e6)
        rb = rex * np.exp(-cfac(Vo) * VINF / Vo)
        if R <= rb: n_in += 1
        else: bad.append((name, round(Vo), round(R, 1), round(rb, 1)))
    print(f"x{fac}: last point inside the fully polarised zone (R_last <= r_b): {n_in}/175")
    for b in bad: print("   ", b)
