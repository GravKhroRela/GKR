"""Dossier 1141 (V), complement: charge shares over the grid, ELN crossings, Sigma0 thresholds,
area-law cap vs an inherited cosmological (NFW-like, illustrative) central content."""
import numpy as np
from scipy.optimize import brentq
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from v1141 import Galaxy, eln_and_fd, q_of_gb, nu, G, A0

out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))

P('== charge share f_c = 1 - g_b/g (field law, in plane) and area-law ceiling a0/(g_b+a0) ==')
P('logM BT Reb fg gs | f_c(R_e) f_c(2.25) f_c(2.2Rd) f_c(4.5) | ceil(2.2Rd) | M_c(<Re) law [1e9] cap a0 Re^2/G [1e9] | eps_N eps_F')
rows = []
for logM in [10.30, 10.45, 10.60]:
    for BT in [0.0, 0.2, 0.35, 0.5]:
        for Reb in ([0.6, 1.0] if BT > 0 else [0.6]):
            for fg in [0.0, 0.2, 0.4, 0.6]:
                for gs in ([1.0, 1.5] if fg > 0 else [1.0]):
                    gal = Galaxy(logM=logM, BT=BT, Reb=Reb, fg=fg, gas_scale=gs)
                    Rs = np.array([2.61, 2.25, 2.2 * gal.Rd, 4.5])
                    gb = gal.gb(Rs)
                    gF = gal.g_law_field(Rs)[0]
                    fc = 1 - gb / gF
                    ceil = A0 / (gb + A0)
                    qRe = q_of_gb(gb[0])[0]
                    Mc = qRe * 2.61 ** 2 / G / 1e9
                    cap = A0 * 2.61 ** 2 / G / 1e9
                    eN = eln_and_fd(gal, 'newton')[0]
                    eF = eln_and_fd(gal, 'field')[0]
                    rows.append([logM, BT, Reb, fg, gs, *fc, ceil[2], Mc, eN, eF])
                    if logM == 10.45:
                        P(f'{logM:5.2f} {BT:4.2f} {Reb:3.1f} {fg:3.1f} {gs:3.1f} | {fc[0]:.3f} {fc[1]:.3f} {fc[2]:.3f} {fc[3]:.3f} | {ceil[2]:.3f} | {Mc:5.2f} {cap:5.2f} | {eN:.3f} {eF:.3f}')
rows = np.array(rows)
P('ranges over all logM: f_c(R_e)', rows[:, 5].min().round(3), rows[:, 5].max().round(3),
  '; f_c(2.2Rd)', rows[:, 7].min().round(3), rows[:, 7].max().round(3),
  '; f_c(2.25 kpc)', rows[:, 6].min().round(3), rows[:, 6].max().round(3))
cross = (rows[:, 11] < 1.1) & (rows[:, 12] >= 1.1)
P('rows where the law moves eps across 1.1 (eps_N<1.1<=eps_F):', int(cross.sum()), 'of', len(rows))
for r in rows[cross]:
    P('   ', r[[0, 1, 2, 3, 4, 11, 12]].round(3))
cross9 = (rows[:, 11] < 0.9) & (rows[:, 12] >= 0.9)
P('rows where the law moves eps across 0.9:', int(cross9.sum()))
for r in rows[cross9]:
    P('   ', r[[0, 1, 2, 3, 4, 11, 12]].round(3))
P('fraction eps_F<1.1 by B/T (all logM):', {bt: round(float(np.mean(rows[rows[:, 1] == bt, 12] < 1.1)), 2) for bt in [0, .2, .35, .5]})
P('fraction eps_N<1.1 by B/T (all logM):', {bt: round(float(np.mean(rows[rows[:, 1] == bt, 11] < 1.1)), 2) for bt in [0, .2, .35, .5]})


# ---------- Sigma0 thresholds for pure exponential discs ----------
def eps_pure(S0, law='field'):
    Rd = 2.0
    gal = Galaxy(logM=np.log10(S0 * 1e6 * 2 * np.pi * Rd ** 2), BT=0.0, Re=1.678 * Rd)
    return eln_and_fd(gal, law)[0]


for thr in [1.1, 0.9]:
    S = brentq(lambda s: eps_pure(s) - thr, 20, 5000, xtol=0.5)
    P(f'pure exponential disc, field law: eps = {thr} at Sigma0 = {S:.0f} Msun/pc2 ; 2piG Sigma0/a0 = {2*np.pi*G*S*1e6/A0:.2f}')

# ---------- inherited cosmological content (illustrative, assumption) ----------
P('\n== illustrative: NFW-like inherited content within R_e vs area-law cap (z=5.1) ==')
H0 = 0.0674  # km/s/kpc
Om = 0.315
Hz = H0 * np.sqrt(Om * (1 + 5.102) ** 3 + 1 - Om)
for Mh, c in [(3e11, 4), (1e12, 4), (1e12, 3)]:
    R200 = (G * Mh / (100 * Hz ** 2)) ** (1 / 3)
    rs = R200 / c
    m = lambda x: np.log(1 + x) - x / (1 + x)
    for r in [2.61, 4.5]:
        M = Mh * m(r / rs) / m(c)
        P(f' Mh={Mh:.0e} c={c} R200={R200:.0f} kpc: M_inh(<{r})={M/1e9:.1f}e9 ; cap a0 r^2/G = {A0*r*r/G/1e9:.1f}e9')

txt = '\n'.join(out)
print(txt)
open('out_v1141b.txt', 'w').write(txt + '\n')
