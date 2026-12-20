# v1276_grande_ourse.py -- V, dossier 1276 : regle "a l'interieur du r_f d'un voisin plus massif => non soutenu"
# testee sur un groupe synthetique type Grande Ourse (geometrie hypothetique, pas le catalogue reel).
import numpy as np
OUT = "/home/claude/dossiers/1276_coherence_condensats/V/v1276_grande_ourse_out.txt"
L = []
def p(*a):
    s = " ".join(str(x) for x in a); L.append(s); print(s)
rng = np.random.default_rng(1276)
def rf(V):  # kpc, interpolation r_f ~ 780 (V/50)^-0.497 (bornes du CONTEXTE : 780 kpc a 50 km/s, 320 kpc a 300 km/s)
    return 780 * (V / 50.0)**-0.497
def frac(N, R, nrep=400, rule="rf"):
    out = []
    for _ in range(nrep):
        u = rng.random(N)**(1 / 3) * R
        v = rng.normal(size=(N, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
        x = v * u[:, None]
        V = rng.uniform(50, 250, N)
        d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
        bigger = V[None, :] > V[:, None]          # j plus massif que i
        if rule == "rf":
            inside = (d < rf(V)[None, :]) & bigger
        elif rule == "rf_half":                  # variante : moitie de r_f
            inside = (d < 0.5 * rf(V)[None, :]) & bigger
        elif rule == "jacobi":                   # i a l'interieur du rayon ou j domine sa densite (r_i < d V_i/(V_i+V_j)?) -> jamais au centre
            inside = np.zeros_like(bigger)
        out.append(inside.any(axis=1).mean())
    return np.mean(out), np.percentile(out, [16, 84])
for N in (30, 79):
    for R in (700, 1000, 1500):
        for rule in ("rf", "rf_half"):
            m, (lo, hi) = frac(N, R, rule=rule)
            p("N=%2d R=%4d kpc regle=%-7s : fraction de membres non soutenus = %.2f [%.2f, %.2f]" % (N, R, rule, m, lo, hi))
# distance au plus proche voisin plus massif, mediane, N=79 R=1000
open(OUT, "w").write("\n".join(L) + "\n")
