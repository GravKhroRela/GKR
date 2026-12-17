"""Runs for 1199 / E (Q1 checks, sector spectra, circulation coupling). Outputs are quoted in ANALYTIQUE.md."""
import sys
from collections import Counter
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1199/E")
import e1199 as E9  # noqa: E402

rng = np.random.default_rng(1199)
B, s = E9.singlet_basis()
X = E9.sp4_generator(rng)
print("rank", B.shape[1], "free fall", max(np.linalg.norm(E9.collective(B[:, k], X)) for k in range(B.shape[1])))
T = E9.two_body_sum(B, E9.ALL, "swap")
ev, V = np.linalg.eigh((T + T.conj().T) / 2)
P33 = V[:, np.isclose(ev, 3)]
C1 = E9.restrict(B, lambda v: E9.cycle(v, 0, 1, 2))
C2 = E9.restrict(B, lambda v: E9.cycle(v, 3, 4, 5))
Q1 = (C1 - C1.conj().T) / (1j * np.sqrt(3))
Q2 = (C2 - C2.conj().T) / (1j * np.sqrt(3))
Si, So = E9.two_body_sum(B, E9.INTRA, "swap"), E9.two_body_sum(B, E9.INTER, "swap")
Oi, Oo = E9.two_body_sum(B, E9.INTRA, "omega"), E9.two_body_sum(B, E9.INTER, "omega")
M = Q1 + 1.7 * Q2
w, U = np.linalg.eigh((M + M.conj().T) / 2)
lab = [(int(round(np.real(U[:, k].conj() @ Q1 @ U[:, k]))), int(round(np.real(U[:, k].conj() @ Q2 @ U[:, k])))) for k in range(14)]
Pq = {key: U[:, [k for k in range(14) if lab[k] == key]] for key in set(lab)}
K = Q1 @ Q2
for eta_on in (False, True):
    cnt = Counter()
    rng2 = np.random.default_rng(7 if not eta_on else 11)
    for t in range(2000):
        a, b, c, d = rng2.normal(size=4)
        H = a * Si + b * Oi + c * So + d * Oo + (-abs(rng2.normal()) * K if eta_on else 0)
        H = (H + H.conj().T) / 2
        sp = {k: np.linalg.eigvalsh(P.conj().T @ H @ P) for k, P in Pq.items()}
        e0 = min(v.min() for v in sp.values())
        cnt[tuple(sorted(k for k, v in sp.items() if abs(v.min() - e0) < 1e-9))] += 1
    print("eta" if eta_on else "no eta", cnt.most_common(4))
