"""Virtual cells of the note's hopping processes, with the author's H_c and the note's additivity rule
('le Hamiltonien des six rotors agit entre A et chacun des B presents', p.4; 'chaque A interagit avec chaque
B present', p.12). Nine rotors: trios at sites (0,1,2), (3,4,5), (6,7,8).
(a) A + two B (B+ and B-): lowest energies, to compare with the penalty >= 1271/1800 J_c (p.4);
(b) two A + one B, all charges +: lowest energies, to compare with 1.816422204 J_c (p.13);
(c) rule 3 separated energy (only the zero-partial-trace part of the mixed contact switched off)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from libcell_sp import *

out = []; p = out.append
T1, T2, T3 = (0, 1, 2), (3, 4, 5), (6, 7, 8)
S9 = Space(9)
I9 = sp.identity(S9.dim, format='csr')


def sector_low(H, charges, k=8, pen=6.0):
    """lowest eigenvalues of H restricted to given cycle charges via penalty pen*(Q-q)^2."""
    Hp = H.astype(complex)
    for trio, q in charges:
        Q = S9.Q(S9.cyc(*trio))
        Hp = Hp + pen * ((Q - q * I9) @ (Q - q * I9))
    w = spl.eigsh(Hp.tocsr(), k=k, which='SA', tol=1e-10, return_eigenvectors=False)
    return np.sort(w.real)

Ha = Hpair(S9, T1, T2) + Hpair(S9, T1, T3)          # A on T1, B1 on T2, B2 on T3
for lab, ch in (("A+, B+, B-", [(T1, 1), (T2, 1), (T3, -1)]), ("A+, B+, B+", [(T1, 1), (T2, 1), (T3, 1)])):
    w = sector_low(Ha, ch)
    p(f"(a) A + 2B additive, charges {lab}: lowest {', '.join(f'{x:.6f}' for x in w)}")
p(f"    note: penalty >= 1271/1800 = {1271/1800:.6f} ; relative to the m f pair energy 1/5: lowest - 1/5 shown below")
w = sector_low(Ha, [(T1, 1), (T2, 1), (T3, -1)], k=3)
p(f"    lowest - 0.2 = {w[0]-0.2:.6f} ; lowest = {w[0]:.6f} ; 1271/1800 = {1271/1800:.6f}")

Hb = Hpair(S9, T1, T3) + Hpair(S9, T2, T3)          # A_i on T1, A_j on T2, B on T3
w = sector_low(Hb, [(T1, 1), (T2, 1), (T3, 1)], k=10)
p(f"(b) 2A + B additive, all charges +: lowest {', '.join(f'{x:.6f}' for x in w)} ; note first reached 1.816422204")
open("v6_virtual_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
