"""Q3: induced coupling g_ind^2/4pi = 1/(4 pi chi_vac) versus the target (m/M_P)^2.

chi_vac(M/b) = A ln(b/M) + C for M << b, A = 8/(6 pi^2), C fitted in q2 (0.092988),
exact small-M form checked there to 1e-8. M/b = m c d / hbar = d / lambdabar_C.
General Hamiltonian result (weak field, Coulomb regime): g_eff^2 = g0^2 / (1 + g0^2 chi),
so 1/g_eff^2 = 1/g0^2 + chi >= chi.
"""
import numpy as np

hbarc_eVm = 197.3269804e-9  # eV m
MP_eV = 1.220890e28
lP = 1.616255e-35
A = 8 / (6 * np.pi ** 2)
C = 0.092988
out = []


def P(s):
    print(s); out.append(s)


def chi_small(x):  # x = M/b << 1
    return A * np.log(1 / x) + C


P("Q3 - induced coupling vs target")
for m in [6e-3, 2.0]:
    lam = hbarc_eVm / m
    target = (m / MP_eV) ** 2
    P(f"m = {m} eV : lambdabar_C = {lam:.3e} m, target (m/M_P)^2 = {target:.3e}")
    for name, d in [("l_P", lP), ("1e-20 m", 1e-20), ("1 fm", 1e-15), ("1 nm", 1e-9), ("1 um", 1e-6)]:
        x = d / lam
        if x < 1e-2:
            chi = chi_small(x)
            g = 1 / (4 * np.pi * chi)
            P(f"   d = {name:9s}: M/b = {x:.3e}, chi = {chi:.4f}, g_ind^2/4pi = {g:.4e}, 1/(g^2/4pi) = {1/g:.1f}, ratio to target = {g/target:.2e}")
        else:
            P(f"   d = {name:9s}: M/b = {x:.3e} (not small; see q2 table)")
    # what ln(b/M) would be needed
    chi_need = 1 / (4 * np.pi * target)
    P(f"   chi needed for target: {chi_need:.3e} -> ln(b/M) = {(chi_need - C)/A:.3e}, i.e. b/M = exp({(chi_need - C)/A:.2e})")
    P(f"   bare coupling needed (1/g0^2 = 1/g^2 - chi): g0^2/4pi = {1/(4*np.pi*(chi_need - chi_small(lP/lam))):.4e} (= target to {abs(1 - 1/(4*np.pi*(chi_need - chi_small(lP/lam)))/target):.1e})")
P("Upper bound: for every g0, g_eff^2/4pi <= 1/(4 pi chi); the sea can only lower g^2 from g0^2,")
P("and cannot produce a value 1e-56..1e-61 unless g0^2/4pi itself is put equal to it.")
txt = "\n".join(out)
open("/home/claude/gkr/dossier_1202/V/q3_induced_coupling_output.txt", "w").write(txt + "\n")
