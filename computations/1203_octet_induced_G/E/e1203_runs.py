"""Runs for 1203 / E: k-scan of the vacuum response for prescriptions A, B and B variants. Outputs in ANALYTIQUE.md."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1203/E")
import e1203 as E3  # noqa: E402

F = lambda u: (1 + u) / (1 - u)
ORIG = E3.weights


def variants(phi, presc):
    nxt = np.roll(phi, -1)
    if presc == "Bavgf":
        return 1 + phi, 0.5 * (F(phi) + F(nxt)), F(phi)
    if presc == "Bgeo":
        return 1 + phi, np.sqrt(F(phi) * F(nxt)), F(phi)
    if presc == "Blin":
        return 1 + phi, 1 + (phi + nxt), 1 + 2 * phi
    return ORIG(phi, presc)


E3.weights = variants
for M in (1.0, 0.1, 0.01):
    for presc in ("A", "B"):
        rows = np.array([E3.abar(M, presc, 48, 24, n, 1e-3)[:2] for n in (1, 2, 3, 4)])
        print(M, presc, np.polyfit(rows[:, 1] ** 2, rows[:, 0], 2))
for presc in ("Bavgf", "Bgeo", "Blin"):
    rows = np.array([E3.abar(0.1, presc, 48, 24, n, 1e-3)[:2] for n in (1, 2, 3, 4)])
    print(0.1, presc, np.polyfit(rows[:, 1] ** 2, rows[:, 0], 2))
