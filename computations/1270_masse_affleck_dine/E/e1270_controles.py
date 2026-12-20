# Dossier 1270, contrôles E : départ H_i, fin h_f, tolérance, balayage continu en c_H, g*, M_UV = M_Pl, T_osc
import numpy as np, os
exec(open('/home/claude/dossiers/1270_masse_affleck_dine/E/e1270_ad.py').read().split("if __name__")[0])
OUT = 'e1270'
rho_c_over_s = 0.120*1.05368e-5*1e9/2891.2
cs = C_s()
L = []
# 1. convergence (c_H, A, th0) représentatifs
for cH, A, th in [(1.0, 0.3, 0.3), (10.0, 1.0, 0.2), (10.0, 0.3, 0.7)]:
    base = run(cH, A, th)
    hi = run(cH, A, th, h_i=100.0)
    hf = run(cH, A, th, h_f=3e-4)
    tl = run(cH, A, th, rtol=1e-12, atol=1e-14)
    L.append(f"conv c_H={cH} A={A} th0={th}: J base {base['J']:.6f} | h_i=100 {hi['J']:.6f} ({hi['J']/base['J']-1:+.2e}) | h_f=3e-4 {hf['J']:.6f} ({hf['J']/base['J']-1:+.2e}, std {hf['Jstd']:.1e}) | rtol 1e-12 {tl['J']:.6f} ({tl['J']/base['J']-1:+.2e})")
# 2. balayage continu en c_H (A = 0,3 ; moyenne sur 8 phases)
th8 = (np.arange(8)+0.5)*(np.pi/3)/8
cHs = np.array([1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30], float)
Kmed = []
for cH in cHs:
    Ks = [run(cH, 0.3, th)['J']/cs for th in th8]
    Kmed.append(np.median(Ks))
Kmed = np.array(Kmed); mmed = rho_c_over_s/Kmed
p = np.polyfit(np.log(cHs), np.log(Kmed), 1)
L.append("c_H : " + " ; ".join(f"{c:g}→K {k:.4f}, m {m:.2f} eV" for c, k, m in zip(cHs, Kmed, mmed)))
L.append(f"ajustement K ∝ c_H^{p[0]:.3f} (1 ≤ c_H ≤ 30)")
c25 = np.exp((np.log(rho_c_over_s/2.5) - p[1])/p[0]); c30 = np.exp((np.log(rho_c_over_s/3.0) - p[1])/p[0]); c34 = np.exp((np.log(rho_c_over_s/3.4) - p[1])/p[0]); c20 = np.exp((np.log(rho_c_over_s/2.0) - p[1])/p[0])
L.append(f"c_H qui donne m = 3,4 / 3,0 / 2,5 / 2,0 eV (A = 0,3, ajustement) : {c34:.1f} / {c30:.1f} / {c25:.1f} / {c20:.1f}")
# 3. g* et M_UV
for g in (106.75, 228.75):
    L.append(f"g* = {g}: C_s = {C_s(g):.4f} → m multiplié par {C_s(g)/cs:.3f}")
MPl, Mred = 1.22089e19, 2.43536e18
L.append(f"M_UV = M_Pl (non réduite) : m divisée par (M_Pl/M_réd)^(3/2) = {(MPl/Mred)**1.5:.2f}")
# 4. T_osc (3H = m) pour 2,5 et 3 eV
for mc2 in (2.5, 3.0):
    H = mc2*1e-9/3
    T = (90/(np.pi**2*106.75))**0.25*np.sqrt(H*Mred)
    L.append(f"T_osc(m = {mc2} eV) = {T/1e3:.1f} TeV")
txt = "\n".join(L); open(os.path.join(OUT, 'controles_out.txt'), 'w').write(txt+"\n"); print(txt)
