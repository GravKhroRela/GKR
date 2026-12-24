"""1283 — Critère de rebroussement : trace contre trois axes (approximation de Zel'dovich).

Tenseur de déformation gaussien isotrope : <T_ij T_kl> = sigma^2/15 (d_ij d_kl + d_ik d_jl + d_il d_jk).
Rebroussement d'un axe : D lambda >= 1/(1+f).
Trace : sum_i [1 - f D lambda_i/(1 - D lambda_i)] <= 0, un axe déjà croisé (D lambda >= 1) comptant comme effondré.
(Convention décisive : si l'axe croisé compte pour 0, la trace ne retient que 11-13 % ; voir V/.)
"""
import numpy as np
rng = np.random.default_rng(1); N = 2_000_000; f = 0.52

def sample(sig):
    g = rng.standard_normal((N, 4)); o = rng.standard_normal((N, 3)) * np.sqrt(sig**2 / 15)
    dg = np.sqrt(2 * sig**2 / 15) * g[:, :3] + np.sqrt(sig**2 / 15) * g[:, [3]]
    T = np.zeros((N, 3, 3)); T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = dg.T
    T[:, 0, 1] = T[:, 1, 0] = o[:, 0]; T[:, 0, 2] = T[:, 2, 0] = o[:, 1]; T[:, 1, 2] = T[:, 2, 1] = o[:, 2]
    return np.sort(np.linalg.eigvalsh(T), axis=1)[:, ::-1]

lam = sample(1.0)
print("P(3 valeurs propres > 0) =", round(np.mean(lam[:, 2] > 0), 4), "(Doroshkevich : 0,08)")
thr = 1 / (1 + f)
for s in (0.5, 1.0, 1.5, 2.0, 3.0):
    L = lam * s; pre = L < 1
    term = np.where(pre, 1 - f * L / np.where(pre, 1 - L, 1), -np.inf)
    tr = term.sum(1) <= 0; t3 = (L >= thr).sum(1) == 3
    print(f"sigma={s}: trace {tr.mean():.3f} ; trois axes {t3.mean():.4f} ; part de la trace avec un axe non rebroussé {np.mean(tr & ~t3) / max(tr.mean(), 1e-9):.3f}")
