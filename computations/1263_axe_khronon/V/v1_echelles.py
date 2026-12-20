"""V1263 Q4 part 1: |a| in the wall (profile D, law ending at the matter edge) and with the law continued; candidate
scales of CANDIDATS.md (written before this run)."""
import sys; sys.dont_write_bytecode = True
from lib1263 import *
from lib1255 import G, C_LIGHT, A0, PI0, KU27, SIGS, KPC, MSUN, w_law
r = X * U.Lkpc
print(f'L = {U.Lkpc:.3f} kpc, B = {Bc:.2f}, charge edge x_c = {Pr.xc:.4f} ({Pr.xc*U.Lkpc:.1f} kpc), Mtot(red) = {Pr.Mtot:.5f} '
      f'-> M_c = {U.msun(Pr.Mtot):.3e} Msun ; M_b = 6e10')
wlaw = w_law(wb) + wb          # law continued beyond matter (charge field from v'(w)=y_b, plus baryons)
print(' r[kpc]   lam      w_charge   w_b        w_total    w_total(law continued)  sqrt(w_b) (deep law)')
for rk in (100, 172.5, 250, 300, 391, 450, 550, 700, 1000):
    i = np.argmin(abs(r - rk))
    print(f'{rk:7.1f} {lam[i]:.4f}  {w[i]:.3e}  {wb[i]:.3e}  {wt[i]:.3e}  {wlaw[i]:.3e}             {np.sqrt(wb[i]):.3e}')
H0 = 67.4e3 / (3.0856775814913673e22)
alpha = 3e-6
L = U.L
cand = {
 'C1 a0': A0, 'C2 alpha a0': alpha * A0, 'C3 sqrt(alpha) a0': np.sqrt(alpha) * A0, 'C4 c H0': C_LIGHT * H0,
 'C5 c H_Lambda = sqrt(24) a0': np.sqrt(24) * A0, 'C6 a_s -> 0': 0.0,
 'C7 sqrt(8 pi G Pi0) = a0 sqrt(2/B)': np.sqrt(8 * np.pi * G * PI0), 'C8 sqrt(4 pi G K_u)/L = a0/sqrt(B)': np.sqrt(4 * np.pi * G * KU27) / L,
 'C9 sigma*^2/L': SIGS**2 / L, 'C10 c^2/L': C_LIGHT**2 / L}
print('\ncandidates (CANDIDATS.md):')
for k_, v_ in cand.items():
    print(f'  {k_:38s} a_s = {v_:.3e} m/s^2 = {v_/A0:.3e} a0')
print(f'\ncheck: a0 sqrt(2/B) = {A0*np.sqrt(2/Bc):.3e} ; a0/sqrt(B) = {A0/np.sqrt(Bc):.3e}')
print(f'K_u G/c^4 = {KU27*G/C_LIGHT**4:.2e} ; |a| L at w_t=0.01: {0.01*A0*L/C_LIGHT**2:.2e} ; '
      f'ratio K_u G/(c^4 (|a|L)^2) = 4 pi G K_u/(L^2 g^2)/(4 pi) at w_t=0.01 -> {KU27*G/(L**2*(0.01*A0)**2):.3f}')
