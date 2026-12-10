"""1120 V -- Q5: trapped heat in the centre: normal fraction f_n and sigma_eff/V (1117 V eddington_profile)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1117/V")
import v1117 as M
out = []
for lab, V, L in (("MW bar, 1117 GKR braking", 200e3, 5.9e13), ("MW bar x3 (pessimistic)", 200e3, 1.8e14),
                  ("dwarf feedback 0.1 Gyr", 50e3, 2e11)):
    for m in (6e-3, 1e-2, 1.2e-2, 1.5e-2):
        rows = M.eddington_profile(m, V, L * M.UNIT_L, [x * M.kpc for x in (0.2, 0.5, 1, 3)], "")
        out.append(f"{lab:26s} m={m:7.4f}: " + "  ".join(
            f"r={r[0]:.1f}: f_n={r[3]:.1e} sqrt(kT/m)={r[1]:.0f}km/s sig_eff/V={r[5]:.3f}" for r in rows))
print("\n".join(out)); open("out_q5.txt", "w").write("\n".join(out) + "\n")
