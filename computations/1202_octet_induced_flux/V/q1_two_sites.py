"""Q1 control: two sites, one link, Gauss law, U(1) link with integer electric flux E.

Matter: spinless fermions on sites 1,2 (occupations n1,n2 in {0,1}).
External static charges +q on site 1, -q on site 2, plus a background -1 on site 2
so that the sector with one fermion is neutral.
Gauss law at site 1 (flux E leaves site 1 towards site 2): E = q + n1  (sector N=n1+n2=1),
more generally E = q + n1 - n1_bg with n1_bg = 0.
Hamiltonian: H = -t (c1^dag c2 U + h.c.) + (g0^2/2) E^2, U raises E by one.
Stiffness: K(q) = (1/2) d^2 E0 / dq^2 (coefficient of q^2 in the ground energy).
"""
import numpy as np
import itertools

Emax = 40  # truncation of the electric flux
Evals = np.arange(-Emax, Emax + 1)


def build(t, g0sq, q):
    # basis: (n1, n2, E); keep only Gauss-allowed states E = q + n1 (any N)
    states = []
    for n1, n2 in itertools.product([0, 1], [0, 1]):
        for E in Evals:
            if E == q + n1:
                states.append((n1, n2, E))
    idx = {s: i for i, s in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    for s, i in idx.items():
        n1, n2, E = s
        H[i, i] += 0.5 * g0sq * E ** 2
        # c1^dag c2 U : needs n1=0, n2=1 ; sign: c1^dag c2 on |0,1> = |1,0> (ordering 1 before 2)
        if n1 == 0 and n2 == 1:
            s2 = (1, 0, E + 1)
            if s2 in idx:
                H[idx[s2], i] += -t
                H[i, idx[s2]] += -t
    return H, states


def ground_in_sector(t, g0sq, q, N=1):
    H, states = build(t, g0sq, q)
    sel = [i for i, s in enumerate(states) if s[0] + s[1] == N]
    Hs = H[np.ix_(sel, sel)]
    return np.linalg.eigvalsh(Hs)


out = []
t = 1.0
out.append("Q1 - two sites, one link, Gauss law")
out.append("Case A: no bare electric term (g0^2 = 0): spectrum vs external charge q")
for N in [0, 1, 2]:
    specs = [ground_in_sector(t, 0.0, q, N) for q in range(-5, 6)]
    same = all(np.allclose(s, specs[0]) for s in specs)
    out.append(f"  sector N={N}: spectrum {np.round(specs[0], 12)} identical for q=-5..5 : {same}")
out.append("  => ground energy independent of q => stiffness K = 0 exactly")

out.append("Case B: bare term g0^2, static charges only (t = 0): E0(q) = g0^2 q^2 / 2 for N=0")
for g0sq in [0.3, 1.0, 2.5]:
    e = [ground_in_sector(0.0, g0sq, q, 0)[0] for q in (-1, 0, 1)]
    K = 0.5 * (e[0] - 2 * e[1] + e[2])
    out.append(f"  g0^2={g0sq}: K = {K:.12f}  (g0^2/2 = {g0sq/2:.12f})")

out.append("Case C: bare term g0^2 plus one dynamical fermion hopping (N=1)")
out.append("  exact: E0(q) = g0^2(2q^2+2q+1)/4 - sqrt(g0^4(2q+1)^2/16 + t^2)")
out.append("  K(q) = g0^2/2 - g0^4 t^2 / (8 s^3),  s = sqrt(g0^4(2q+1)^2/16 + t^2)")
for g0sq in [0.3, 1.0]:
    for qc in [0, 3, 10]:
        # finite difference on integer q is coarse; use continuous q via analytic 2x2
        def E0(q):
            a = 0.5 * g0sq * (q + 1) ** 2
            b = 0.5 * g0sq * q ** 2
            return 0.5 * (a + b) - np.sqrt((0.5 * (a - b)) ** 2 + t ** 2)
        h = 1e-3
        Kn = 0.5 * (E0(qc + h) - 2 * E0(qc) + E0(qc - h)) / h ** 2
        s = np.sqrt(g0sq ** 2 * (2 * qc + 1) ** 2 / 16 + t ** 2)
        Ka = g0sq / 2 - g0sq ** 2 * t ** 2 / (8 * s ** 3)
        # check the 2x2 against the truncated matrix at integer q
        ed = ground_in_sector(t, g0sq, qc, 1)[0]
        out.append(f"  g0^2={g0sq}, q={qc}: K_num={Kn:.8f} K_formula={Ka:.8f} g0^2/2={g0sq/2:.4f} "
                   f"| E0 matrix={ed:.10f} E0 2x2={E0(qc):.10f}")
out.append("  => with hopping matter the stiffness is g0^2/2 minus a polarization term of order g0^4/t;")
out.append("     it vanishes identically when g0 = 0 (case A).")
txt = "\n".join(out)
print(txt)
open("/home/claude/gkr/dossier_1202/V/q1_two_sites_output.txt", "w").write(txt + "\n")
