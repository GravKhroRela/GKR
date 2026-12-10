"""1121 V -- selection-bias check: mock data V_sim = V_model + errV*N(0,1) (model = local law, or exact law),
then the cut errV/V_obs<0.1 vs errV/V_loc<0.1; slope of r on Delta at fixed x (no bootstrap)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1121/V")
from v1121_q4 import *
out = []
def P(s=""): print(s, flush=True); out.append(s)
rng = np.random.default_rng(7)
orig = [g["Vo"].copy() for g in gals]
for truth in ("local", "exact"):
    res = {"obs": [], "model": []}
    for it in range(30):
        for g, vo in zip(gals, orig):
            Vb2 = 0.5 * g["Vd"] * np.abs(g["Vd"]) + 0.7 * g["Vb"] ** 2 + g["Vg"] * np.abs(g["Vg"])
            gb = np.maximum(Vb2 / g["R"], 1e-30); gl = law(gb)
            if truth == "exact":
                gl = gl * 10 ** delta_cal(gb, 0.5 * g["SBd"] + g["SgA"], g["R"] / g["Rd"])
            g["Vo"] = np.sqrt(gl * g["R"]) + g["eV"] * rng.standard_normal(len(g["R"]))
        for mode in ("obs", "model"):
            T = build(ecut=0.1, emode=mode)
            res[mode].append(fe_slope(T["r"], T["D"], xbins(T["x"]), np.ones(len(T["r"]))))
    for mode in ("obs", "model"):
        a = np.array(res[mode])
        P(f"truth={truth:5s} cut errV/V_{mode:5s}<0.1: mock slope mean {a.mean():+.2f} (sd {a.std():.2f}, 30 mocks; expected {0 if truth=='local' else 1})")
for g, vo in zip(gals, orig): g["Vo"] = vo
open("/home/claude/gkr/dossier_1121/V/out_selbias.txt", "w").write("\n".join(out) + "\n")
