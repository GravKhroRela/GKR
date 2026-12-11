"""Dossier 1141 (V): early giant bar M1149-BSG-z5 under the GKR law.

Units: kpc, km/s, Msun. a0 = 3493 (km/s)^2/kpc, G = 4.30091e-6.
Law: g = g_b + q, with V'(q) = g_b, V'(p) = 2p[(1-p/a0)^(-1/2) - 1].
"""
import numpy as np
from scipy.special import i0, i1, k0, k1
from scipy.optimize import brentq

G = 4.30091e-6
A0 = 3493.0
KPC_KMS_GYR = 0.9778  # 1 kpc/(km/s) in Gyr


def Vp(p):
    x = p / A0
    return 2 * p * ((1 - x) ** -0.5 - 1)


def Vpp(p):
    x = p / A0
    return 2 * ((1 - x) ** -0.5 - 1) + x * (1 - x) ** -1.5


def q_of_gb(gb):
    gb = np.atleast_1d(np.asarray(gb, float))
    out = np.empty_like(gb)
    for i, g in enumerate(gb):
        if g <= 0:
            out[i] = 0.0
            continue
        out[i] = brentq(lambda p: Vp(p) - g, 1e-12 * A0, A0 * (1 - 1e-15), xtol=1e-12)
    return out


def nu(x):
    return 1 + q_of_gb(x) / np.asarray(x, float)


# ---------------- baryon components ----------------
def disc_gR(R, M, Rd):
    y = R / (2 * Rd)
    S0 = M / (2 * np.pi * Rd ** 2)
    V2 = 4 * np.pi * G * S0 * Rd * y ** 2 * (i0(y) * k0(y) - i1(y) * k1(y))
    return V2 / R


def disc_Sigma(R, M, Rd):
    return M / (2 * np.pi * Rd ** 2) * np.exp(-R / Rd)


def hern_gR(R, M, a):
    return G * M / (R + a) ** 2


def hern_Sigma_proj(s_arr, M, a):
    s = np.asarray(s_arr, float) / a
    X = np.where(s < 1, np.arccosh(1 / np.minimum(s, 1 - 1e-12)) / np.sqrt(np.abs(1 - s ** 2) + 1e-300),
                 np.arccos(1 / np.maximum(s, 1 + 1e-12)) / np.sqrt(np.abs(s ** 2 - 1) + 1e-300))
    return M / (2 * np.pi * a ** 2 * (1 - s ** 2) ** 2) * ((2 + s ** 2) * X - 3)


RGRID = np.linspace(1e-4, 60, 120001)


def proj_mass_frac(R, comps):
    """Projected enclosed stellar mass fraction at R for list of ('d',M,Rd) / ('b',M,a)."""
    Mtot = sum(c[1] for c in comps)
    m = 0
    for c in comps:
        if c[0] == 'd':
            x = R / c[2]
            m += c[1] * (1 - (1 + x) * np.exp(-x))
        else:
            r = RGRID[RGRID < R]
            S = hern_Sigma_proj(r, c[1], c[2])
            m += np.trapezoid(2 * np.pi * r * S, r)
    return m / Mtot


def solve_Rd(Mstar, BT, Reb, Re=2.61):
    if BT == 0:
        return Re / 1.678
    a = Reb / 1.8153
    f = lambda Rd: proj_mass_frac(Re, [('d', (1 - BT) * Mstar, Rd), ('b', BT * Mstar, a)]) - 0.5
    return brentq(f, 0.3, 30)


class Galaxy:
    def __init__(self, logM=10.45, BT=0.0, Reb=0.6, fg=0.0, gas_scale=1.0, Re=2.61):
        self.Ms = 10 ** logM
        self.BT, self.fg = BT, fg
        self.Mg = fg / (1 - fg) * self.Ms
        self.Rds = solve_Rd(self.Ms, BT, Reb, Re)
        self.Mds = (1 - BT) * self.Ms
        self.Mb_bul = BT * self.Ms
        self.a = Reb / 1.8153
        self.Rdg = gas_scale * self.Rds
        self.Md = self.Mds + self.Mg
        self.Mb = self.Ms + self.Mg
        # effective disc scale length: half-mass radius of stellar+gas disc / 1.678
        if self.Mg > 0:
            f = lambda R: (self.Mds * (1 - (1 + R / self.Rds) * np.exp(-R / self.Rds))
                           + self.Mg * (1 - (1 + R / self.Rdg) * np.exp(-R / self.Rdg))) / self.Md - 0.5
            self.Rd = brentq(f, 0.01, 50) / 1.678
        else:
            self.Rd = self.Rds

    def g_disc(self, R):
        g = disc_gR(R, self.Mds, self.Rds)
        if self.Mg > 0:
            g = g + disc_gR(R, self.Mg, self.Rdg)
        return g

    def g_bul(self, R):
        return hern_gR(R, self.Mb_bul, self.a) if self.Mb_bul > 0 else 0 * R

    def gb(self, R):
        return self.g_disc(R) + self.g_bul(R)

    def Sigma_d(self, R):
        s = disc_Sigma(R, self.Mds, self.Rds)
        if self.Mg > 0:
            s = s + disc_Sigma(R, self.Mg, self.Rdg)
        return s

    def g_law_alg(self, R):
        gb = self.gb(R)
        return gb + q_of_gb(gb)

    def g_law_field(self, R):
        gb = self.gb(R)
        W0 = np.sqrt(gb ** 2 + (2 * np.pi * G * self.Sigma_d(R)) ** 2)
        return nu(W0) * gb, W0


def eln_and_fd(gal, law='field'):
    R = np.linspace(0.05, 20, 1200)
    if law == 'newton':
        g = gal.gb(R)
    elif law == 'alg':
        g = gal.g_law_alg(R)
    else:
        g = gal.g_law_field(R)[0]
    V = np.sqrt(R * g)
    Vmax = V.max()
    eps = Vmax / np.sqrt(G * gal.Md / gal.Rd)
    R22 = 2.2 * gal.Rd
    if law == 'newton':
        gt = gal.gb(np.array([R22]))
    elif law == 'alg':
        gt = gal.g_law_alg(np.array([R22]))
    else:
        gt = gal.g_law_field(np.array([R22]))[0]
    fd = (gal.g_disc(np.array([R22])) / gt)[0]
    return eps, fd, Vmax, R[np.argmax(V)], np.sqrt(R22 * gt[0])


def main():
    out = []
    P = lambda *a: out.append(' '.join(str(x) for x in a))

    # ---------- checks of the law ----------
    P('== Law checks ==')
    for gb in [0.01 * A0, 0.1 * A0, A0, 3 * A0, 10 * A0]:
        q = q_of_gb(gb)[0]
        P(f'g_b/a0={gb/A0:6.2f}  q/a0={q/A0:.4f}  nu={1+q/gb:.4f}  deepMOND sqrt(a0 gb)/a0={np.sqrt(A0*gb)/A0:.4f}')
    P(f'a0/2piG = {A0/(2*np.pi*G)/1e6:.1f} Msun/pc2 ; a0/4piG = {A0/(4*np.pi*G)/1e6:.1f} Msun/pc2')

    # ---------- reference model ----------
    P('\n== Decompositions (stars only, logM*=10.45) ==')
    for BT, Reb in [(0, 0.6), (0.2, 0.6), (0.35, 0.6), (0.5, 0.6), (0.35, 1.0)]:
        gal = Galaxy(BT=BT, Reb=Reb)
        P(f'B/T={BT:.2f} Reb={Reb}: R_d*={gal.Rds:.3f} kpc, check Re -> frac={proj_mass_frac(2.61, [("d",gal.Mds,gal.Rds),("b",gal.Mb_bul,gal.a)] if BT>0 else [("d",gal.Mds,gal.Rds)]):.3f}')

    # ---------- Q2: charge share ----------
    P('\n== Q2: charge share of gravity in the plane (fg=0, B/T=0.35) ==')
    gal = Galaxy(BT=0.35)
    P(f'R_d={gal.Rd:.3f}; Sigma_d(0) = {gal.Sigma_d(np.array([0.0]))[0]/1e6:.0f} Msun/pc2')
    P(' R    gb/a0   q/g(alg)  (nu_W-1)/nu(field)  arealaw_ceiling a0/(gb+a0)  Sigma_d   Sigma_c(field)  cap129')
    for R in [0.5, 1.0, 1.5, 2.25, 2.61, 2.2 * gal.Rd, 4.5, 6.0, 10.0]:
        Ra = np.array([R])
        gb = gal.gb(Ra)[0]
        q = q_of_gb(gb)[0]
        gf, W0 = gal.g_law_field(Ra)
        nuW = gf[0] / gb
        Sd = gal.Sigma_d(Ra)[0]
        Sc = (nu(W0)[0] - 1) * Sd
        P(f'{R:5.2f} {gb/A0:7.3f} {q/(gb+q):8.3f} {(nuW-1)/nuW:12.3f} {A0/(gb+A0):18.3f} {Sd/1e6:9.0f} {Sc/1e6:12.1f} {A0/(2*np.pi*G)/1e6:6.0f}')

    # ---------- Q3: grid ----------
    P('\n== Q3: ELN epsilon and disc fraction at 2.2 R_d ==')
    P('logM  B/T  Reb fg  gs |  Rd_eff  Md/1e10 | eps_N  eps_alg eps_field | fd_N fd_alg fd_field | Vmax(field) R(Vmax) V(2.2Rd) | T_rot(2.2Rd) Myr')
    rows = []
    for logM in [10.30, 10.45, 10.60]:
        for BT in [0.0, 0.2, 0.35, 0.5]:
            for Reb in ([0.6, 1.0] if BT > 0 else [0.6]):
                for fg in [0.0, 0.2, 0.4, 0.6]:
                    for gs in ([1.0, 1.5] if fg > 0 else [1.0]):
                        gal = Galaxy(logM=logM, BT=BT, Reb=Reb, fg=fg, gas_scale=gs)
                        eN, fN, _, _, _ = eln_and_fd(gal, 'newton')
                        eA, fA, _, _, _ = eln_and_fd(gal, 'alg')
                        eF, fF, Vm, RVm, V22 = eln_and_fd(gal, 'field')
                        Trot = 2 * np.pi * 2.2 * gal.Rd / V22 * KPC_KMS_GYR * 1e3
                        rows.append((logM, BT, Reb, fg, gs, gal.Rd, eN, eA, eF, fN, fA, fF, Vm, Trot))
                        P(f'{logM:5.2f} {BT:4.2f} {Reb:3.1f} {fg:3.1f} {gs:3.1f} | {gal.Rd:6.3f} {gal.Md/1e10:6.2f} | '
                          f'{eN:5.3f} {eA:6.3f} {eF:6.3f} | {fN:4.2f} {fA:5.2f} {fF:5.2f} | {Vm:6.1f} {RVm:5.2f} {V22:6.1f} | {Trot:5.1f}')
    rows = np.array(rows)
    P('\nSummary over all rows: eps_field min/med/max =', np.round(np.percentile(rows[:, 8], [0, 50, 100]), 3),
      '; fd_field min/med/max =', np.round(np.percentile(rows[:, 11], [0, 50, 100]), 3),
      '; eps_field-eps_N max =', np.round((rows[:, 8] - rows[:, 6]).max(), 3),
      '; T_rot min/max =', np.round([rows[:, 13].min(), rows[:, 13].max()], 1))
    for BT in [0, 0.2, 0.35, 0.5]:
        m = rows[:, 1] == BT
        P(f'  B/T={BT}: eps_field range {rows[m,8].min():.3f}-{rows[m,8].max():.3f}; '
          f'fd_field {rows[m,11].min():.2f}-{rows[m,11].max():.2f}; frac eps<1.1: {np.mean(rows[m,8]<1.1):.2f}; eps<0.9: {np.mean(rows[m,8]<0.9):.2f}')

    # ---------- Q1: frequencies ----------
    P('\n== Q1: charge oscillator frequencies vs bar forcing (charge at rest: forcing 2*Omega_p) ==')
    for BT, fg in [(0.0, 0.0), (0.35, 0.0), (0.35, 0.4), (0.5, 0.6)]:
        gal = Galaxy(BT=BT, fg=fg)
        for Rbar in [2.25, 4.5]:
            RCR = 1.2 * Rbar
            gCR = gal.g_law_field(np.array([RCR]))[0][0]
            Om_p = np.sqrt(gCR / RCR)
            P(f' B/T={BT} fg={fg} Rbar={Rbar} R_CR={RCR:.2f}: Omega_p={Om_p:.1f} km/s/kpc, 2Omega_p={2*Om_p:.1f}, '
              f'P_pattern={2*np.pi/Om_p*KPC_KMS_GYR*1e3:.0f} Myr, g(R_CR)/a0={gCR/A0:.2f}')
        r = np.linspace(0.2, 12, 2000)
        gb = gal.gb(r)
        q = q_of_gb(gb)
        # round part of charge: rho_c = (1/4piG r^2) d(r^2 q)/dr
        four_pi_G_rho = np.gradient(r ** 2 * q, r) / r ** 2
        w_perp = np.sqrt(np.maximum(four_pi_G_rho * Vp(q) / q, 0))
        w_par = np.sqrt(np.maximum(four_pi_G_rho * Vpp(q), 0))
        Om = np.sqrt((gb + q) / r)
        gf, W0 = gal.g_law_field(r)
        Sc = (nu(W0) - 1) * gal.Sigma_d(r)
        qW = q_of_gb(W0)
        k2 = 2 / r
        wL_par = np.sqrt(Vpp(qW) * 2 * np.pi * G * Sc * k2)
        wL_perp = np.sqrt(Vp(qW) / qW * 2 * np.pi * G * Sc * k2)
        P('   r   Omega  w_perp  w_par  wL_perp wL_par  rho_c[Msun/pc3]  rho_b,disc-mid(h=0.1Rd)')
        for rr in [0.5, 1.0, 2.0, 2.7, 3.5, 5.4, 8.0]:
            i = np.argmin(abs(r - rr))
            rho_c = four_pi_G_rho[i] / (4 * np.pi * G) / 1e9
            rho_b = gal.Sigma_d(np.array([rr]))[0] / (2 * 0.1 * gal.Rd) / 1e9
            P(f'  {r[i]:4.1f} {Om[i]:6.1f} {w_perp[i]:6.1f} {w_par[i]:6.1f} {wL_perp[i]:6.1f} {wL_par[i]:6.1f}   {rho_c:8.4f}  {rho_b:8.3f}')
        # resonances w = 2 Omega_p for Rbar=2.25
        for Rbar in [2.25, 4.5]:
            RCR = 1.2 * Rbar
            Om_p = np.sqrt(gal.g_law_field(np.array([RCR]))[0][0] / RCR)
            def res(w):
                s = np.sign(w - 2 * Om_p)
                idx = np.where(np.diff(s) != 0)[0]
                return [round(r[j], 2) for j in idx]
            P(f'   Rbar={Rbar}: resonances w=2Om_p at r: perp {res(w_perp)}, par {res(w_par)}, layer perp {res(wL_perp)}, layer par {res(wL_par)}')
        # ghost amplification factors at bar radius
        for rr in [1.0, 2.25, 4.5]:
            gbr = gal.gb(np.array([rr]))[0]
            qq = q_of_gb(gbr)[0]
            P(f'   ghost amplification at r={rr}: longitudinal 1+1/V\'\'={1+1/Vpp(qq):.3f}, transverse nu={1+qq/gbr:.3f}')

    # ---------- Q3: Toomre / swing ----------
    P('\n== Q3: Toomre Q and swing X_2 at 2.2 R_d (field law), for sigma_R/V_c ==')
    for BT, fg in [(0.0, 0.0), (0.35, 0.0), (0.35, 0.4), (0.35, 0.6)]:
        gal = Galaxy(BT=BT, fg=fg)
        R = 2.2 * gal.Rd
        rr = np.linspace(R * 0.95, R * 1.05, 21)
        for lab, gfun in [('newton', gal.gb), ('law', lambda x: gal.g_law_field(x)[0])]:
            gg = gfun(rr)
            Om2 = gg / rr
            kap2 = rr * np.gradient(Om2, rr) + 4 * Om2
            kap = np.sqrt(kap2[10]); V = np.sqrt(R * gg[10]); Sig = gal.Sigma_d(np.array([R]))[0]
            X2 = kap ** 2 * R / (2 * np.pi * G * Sig * 2)
            Qs = {s: s * V * kap / (3.36 * G * Sig) for s in [0.1, 0.2, 0.3, 0.4]}
            P(f' B/T={BT} fg={fg} {lab:6s}: kappa/Omega={kap/np.sqrt(Om2[10]):.3f}  X_2={X2:.2f}  Q(sigma/V=.1,.2,.3,.4)=' +
              ', '.join(f'{v:.2f}' for v in Qs.values()))

    # ---------- Q4: friction slow-down (1115 scaling) ----------
    P('\n== Q4: GKR bar braking from 1115 scaling eta = 0.026 (g/a0)^-0.61 ==')
    for BT, fg in [(0.0, 0.0), (0.35, 0.0), (0.35, 0.4), (0.5, 0.6)]:
        gal = Galaxy(BT=BT, fg=fg)
        for Rbar in [2.25, 4.5]:
            RCR = 1.2 * Rbar
            gCR = gal.g_law_field(np.array([RCR]))[0][0]
            gbCR = gal.gb(np.array([RCR]))[0]
            fph = 1 - gbCR / gCR
            Om_p = np.sqrt(gCR / RCR)
            eta = 0.026 * (gCR / A0) ** -0.61
            eta_f = 0.0128 * (fph / 0.32) ** 1.1
            tsl = 1 / (eta * Om_p) * KPC_KMS_GYR
            R05 = [1.2 * (1 + eta * Om_p * t / KPC_KMS_GYR) ** b for t in [0.3, 0.6] for b in [0.5, 1.0]]
            P(f' B/T={BT} fg={fg} Rbar={Rbar}: g/a0={gCR/A0:.2f} f_ph={fph:.3f} eta={eta:.4f} (f_ph scaling {eta_f:.4f}) '
              f'1/(eta Om_p)={tsl:.2f} Gyr; R(0.3Gyr) b=.5/1: {R05[0]:.2f}/{R05[1]:.2f}; R(0.6Gyr): {R05[2]:.2f}/{R05[3]:.2f}')

    # ---------- Q4: universal threshold for pure exponential discs ----------
    P('\n== Q4: pure exponential disc under the law: eps vs Sigma_0 (field law) ==')
    for S0 in [30, 50, 100, 150, 200, 300, 500, 1000, 3000]:
        Rd = 2.0
        Md = S0 * 1e6 * 2 * np.pi * Rd ** 2
        gal = Galaxy(logM=np.log10(Md), BT=0.0, Re=1.678 * Rd)
        eF, fF, Vm, _, _ = eln_and_fd(gal, 'field')
        eA, fA, _, _, _ = eln_and_fd(gal, 'alg')
        Rd2 = 1.0
        gal2 = Galaxy(logM=np.log10(S0 * 1e6 * 2 * np.pi * Rd2 ** 2), BT=0.0, Re=1.678 * Rd2)
        eF2, fF2, _, _, _ = eln_and_fd(gal2, 'field')
        P(f' Sigma0={S0:5d} Msun/pc2: eps_field={eF:.3f} (Rd=1: {eF2:.3f}) eps_alg={eA:.3f} fd_field={fF:.2f}')
    P(f' M1149 Sigma_0 (stellar disc, B/T=0..0.5): ' + ', '.join(
        f'{Galaxy(BT=b).Mds/(2*np.pi*Galaxy(BT=b).Rds**2)/1e6:.0f}' for b in [0, 0.2, 0.35, 0.5]))

    txt = '\n'.join(out)
    print(txt)
    with open('out_v1141.txt', 'w') as f:
        f.write(txt + '\n')


if __name__ == '__main__':
    main()
