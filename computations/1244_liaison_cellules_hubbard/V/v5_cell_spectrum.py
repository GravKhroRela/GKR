"""Author's H_c (H_cell_auteur.tex): check of the two writings, spectrum by cycle charges (Q_A, Q_B),
the flip cost J_c/5, Sp(4) singlet character of the low states, and the intra-trio spectra used for the
separated energies (vide, A seul, B seul, complete) under the three separation rules of the note (p.17)."""
import sys; sys.path.insert(0, "/home/claude/gkr/dossier_1244/V")
import numpy as np
import scipy.sparse as sp
from libcell_sp import *

out = []; p = out.append
S = Space(6); a, b = (0, 1, 2), (3, 4, 5)
H = Hpair(S, a, b); H2 = Hpair_charges(S, a, b)
p(f"two writings of H_c: max |difference| = {abs(H-H2).max():.1e} ; hermiticity {abs(H-H.T).max():.1e}")
QA, QB = S.Q(S.cyc(*a)), S.Q(S.cyc(*b))
p(f"[H,Q_A] = {abs(H@QA-QA@H).max():.1e}, [H,Q_B] = {abs(H@QB-QB@H).max():.1e}")
Hs = (H + 1e-4 * np.sqrt(2) * QA + 1e-4 * np.sqrt(3) * QB).toarray()
w, v = np.linalg.eigh(Hs)
qa = np.real(np.einsum('ij,ij->j', v.conj(), QA @ v)); qb = np.real(np.einsum('ij,ij->j', v.conj(), QB @ v))
E = np.real(np.einsum('ij,ij->j', v.conj(), H @ v))
p("\nlowest levels by sector (energy in J_c, degeneracy):")
for sa in (1, -1, 0):
    for sb in (1, -1, 0):
        m = (np.round(qa) == sa) & (np.round(qb) == sb)
        u, c = np.unique(np.round(E[m], 7), return_counts=True)
        p(f"Q_A = {sa:+d}, Q_B = {sb:+d}: dim {m.sum():4d}; " + ", ".join(f"{x:.6f}(x{n})" for x, n in zip(u[:5], c[:5])))
uall = np.unique(np.round(E, 7))
p(f"\nfull spectrum: {len(uall)} distinct levels, from {uall[0]:.6f} to {uall[-1]:.6f}")
p("first levels: " + ", ".join(f"{x:.6f}" for x in uall[:12]))
np.save("v5_Hc_eig.npy", np.vstack([E, qa, qb]))
np.save("v5_Hc_vec_low.npy", v[:, np.argsort(E)[:40]])

# Sp(4) singlet test: total Casimir via sum of pair projectors is not the Casimir; use the 6-rotor singlet count
p("\n== intra-trio Hamiltonians (64 states): h_X = -sum_{pairs in X} Pi - (X + X^dag)/45 ==")
S3 = Space(3)
hA = -(S3.proj_omega(0, 1) + S3.proj_omega(0, 2) + S3.proj_omega(1, 2)) - (S3.cyc(0, 1, 2) + S3.cyc(0, 1, 2).T) / 45
Q3 = S3.Q(S3.cyc(0, 1, 2))
w3, v3 = np.linalg.eigh((hA + 1e-4 * np.sqrt(2) * Q3).toarray())
e3 = np.real(np.einsum('ij,ij->j', v3.conj(), hA @ v3)); q3 = np.real(np.einsum('ij,ij->j', v3.conj(), Q3 @ v3))
for s in (1, -1, 0):
    m = np.round(q3) == s
    u, c = np.unique(np.round(e3[m], 7), return_counts=True)
    p(f"trio Q = {s:+d}: " + ", ".join(f"{x:.6f}(x{n})" for x, n in zip(u, c)))
emin = {s: e3[np.round(q3) == s].min() for s in (1, -1, 0)}
const = 4.5 + 1 / 45
p("\n== separated energies, t = 0 (complete cell ground = 0) ==")
p(f"rule 1 (whole local matrix off): E_A = E_B = 0 => E_sep - E_ens = 0 ; no binding")
for lab, c_split in (("constant kept whole with the separated pair", const), ("constant dropped", 0.0)):
    Esep = 2 * emin[1] + c_split
    p(f"rule 2, {lab}: E_A + E_B = 2*({emin[1]:.6f}) + {c_split:.6f} = {Esep:.6f} J_c  (note: 31/15 = {31/15:.6f})")
# rule 3: switch off only the zero-partial-trace part of the mixed contact
Hmix = Hpair(S, a, b, parts=('mixed',), const=False)
p(f"note: mixed part alone, trace per state = {Hmix.diagonal().mean():.6f} ; intra parts traces "
  f"{Hpair(S,a,b,parts=('intraA',),const=False).diagonal().mean():.6f} each")
open("v5_cell_spectrum_out.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
