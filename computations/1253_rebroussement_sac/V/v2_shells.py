"""Dossier 1253 - verifier V - Q2: does the accretion caustic (splashback) hold the wall?

A. LCDM check of the shell model (no GKR): splashback estimates vs More, Diemer & Kravtsov 2015.
B. GKR, wall growing with the halo (r0, w proportional to R200m(t), today's values given).  Labelled inventory frozen at
   z_lab (the action conserves N_k; rule 3 off): mass collapsed before z_lab plus every shell inside the wall at z_lab.
   Charge arriving later is unlabelled dust: collisionless, unsupported, feels the latent potential -sig*^2 lam(r,t).
   Push of the dust on the wall P = sig*^2 int rho_d |lam'| dr (1217 identity), split into
     trapped (orbital energy below the outside potential: the step reflects it), crossing, first infall only,
   compared with the deficit F = Pi0/2 + B + C - J_c of the same wall today (lib1250.path_terms, N = N_lab).
   Variant rule 3'': dust takes the label after its 2nd pericentre (Deason+2020 inner caustic = >= 2 pericentres).
C. Time series P(t)/F(t), F(t) = F(0) + (E^2(z) - 1) Pi0/2.
D. Price on the law: unsupported dust inside the domain (Delta log g at 10/30/100/250 kpc), and lensing mass.
E. Where would the wall settle?  Same runs with the wall scaled by s (0.6, 0.8, 1, 1.2): P(s)/F(s).
Run: python3 -I -B v2_shells.py > v2_shells_out.txt
"""
import sys
sys.path.insert(0, '/home/claude/gkr/dossier_1253/V')
sys.path.append('/home/claude/gkr/dossier_1250/V')
import numpy as np
from lib1253 import (run, rsp_estimates, build_mah, Interior, T0, TU_GYR, a_of_t, t_of_a)
from lib1229 import G, A0, SIGS, PI0, KU, Ez, q_law, RHOCRIT0, OM
from lib1250 import path_terms

M0 = 1.3 * 1.2e12          # MAH normalised to M200m (M200c = 1.2e12 -> M200m ~ 1.55e12, v1)
MB = 6e10
EPS = (0.02, 0.4)          # spread of specific angular momentum j^2 = eps G M r_ta
qlv = np.vectorize(q_law)
def g_law(gN): return gN + qlv(gN)


def gamma_hist(t_mah, M_mah):
    M1 = np.interp(t_of_a(1 / 1.5), t_mah, M_mah); Mn = np.interp(T0, t_mah, M_mah)
    return np.log(Mn / M1) / np.log(1.5)


def rsp_more(G_, z=0.0):
    Om = 0.315 * (1 + z)**3 / Ez(z)**2
    return 0.54 * (1 + 0.53 * Om) * (1 + 1.36 * np.exp(-G_ / 3.04))


print("=== A. Shell model, LCDM only (M0 = %.2e) ===" % M0)
for kind in ["median", "mean"]:
    for eps, sp in [(0.2, None), (0.1, None), (None, EPS)]:
        out = run(M0=M0, kind=kind, nsh=2500, eps=eps if eps else 0.2, eps_spread=sp, M_start=M0 * 0.03, dt=3e-4)
        mn, md, p75, n = rsp_estimates(out, 2.5)
        Gm = gamma_hist(out['t_mah'], out['M_mah'])
        print(f" {kind:6s} eps={eps if eps else sp}: Gamma={Gm:.2f} ; first apocentres of the last 2.5 Gyr: mean {mn:.0f}, "
              f"median {md:.0f}, 75th pct {p75:.0f} kpc (n={n}) ; More+15 (R200m = 360 kpc): {rsp_more(Gm)*360:.0f} kpc")

ks = [0.125, 0.3, 0.42, 1.0]
store = {}


def one(kind, zlab, x0, xw, label_nper=None, s=1.0, nsample=700):
    t_mah, M_mah = build_mah(M0, kind)
    def R200m(t):
        a = a_of_t(t); M = np.interp(t, t_mah, M_mah)
        return (3 * M / (4 * np.pi * 200 * OM * RHOCRIT0 / a**3))**(1 / 3)
    tlab = float(t_of_a(1 / (1 + zlab)))
    Mlab = float(np.interp(tlab, t_mah, M_mah)) - MB
    inter = Interior(N=Mlab, Mb=MB)
    wf = lambda t: (s * x0 * R200m(t), s * xw * R200m(t))
    out = run(M0=M0, kind=kind, nsh=2000, eps_spread=EPS, t_start=tlab, interior=inter, wall=wf, dt=3e-4,
              measure_from=tlab, nsample=nsample, t_init=tlab, r_label='wall', label_nper=label_nper)
    ts = out['ts']; late = ts >= T0 - 1.0 / TU_GYR
    r0, w = out['wall_end']
    Nl = out['interior'].N
    res = dict(out=out, r0=r0, w=w, N=Nl, rex=out['interior'].rex, tlab=tlab, wf=wf,
               P=out['P'][late].mean() / PI0, Ptr=out['Ptr'][late].mean() / PI0, Pcr=out['Pcr'][late].mean() / PI0,
               Pf=out['Pfirst'][late].mean() / PI0, Mtr=out['Mtrap'][late].mean(), Min=out['Mdust_in'][late].mean())
    res['F'] = [path_terms(r0, w, N=Nl, K=k * KU)['F'] for k in ks]
    return res


def show(tag, d):
    print(f" {tag}: wall {d['r0']:.0f}+{d['w']:.0f} kpc ; N_lab={d['N']:.2e} (r_ex={d['rex']:.0f}) ; "
          f"dust inside={d['Min']:.2e}, trapped={d['Mtr']:.2e}")
    print(f"     P = {d['P']:.3f} Pi0  [trapped {d['Ptr']:.3f}, crossing {d['Pcr']:.3f}, first infall {d['Pf']:.3f}] ; "
          "F(k=0.125,0.3,0.42,1) = " + ", ".join(f"{f:.2f}" for f in d['F'])
          + " ; P/F = " + ", ".join(f"{d['P']/f:.2f}" for f in d['F']))


print("\n=== B. GKR, wall growing with R200m(t); all charge arriving after z_lab stays unlabelled ===")
walls = [(410, 300), (410, 100), (300, 300), (250, 600)]
for kind in ["median", "mean"]:
    for zlab in [1.0, 2.0]:
        for (r0, w) in walls:
            d = one(kind, zlab, r0 / 360.0, w / 360.0)
            store[(kind, zlab, r0, w, None)] = d
            show(f"{kind:6s} z_lab={zlab}", d)
print("\n--- B'. rule 3'': unlabelled dust takes the label after its 2nd pericentre (z_lab = 1) ---")
for kind in ["median", "mean"]:
    for (r0, w) in [(410, 300), (300, 300)]:
        d = one(kind, 1.0, r0 / 360.0, w / 360.0, label_nper=2)
        store[(kind, 1.0, r0, w, 2)] = d
        show(f"{kind:6s} rule3'' n=2", d)

print("\n=== C. Time series, P(t)/F(t) at k = 0.3 ; F(t) = Pi0(z)/2 + B + C of the wall at time t (units Pi0 today) ===")
def F_at(d, t, k=0.3):
    out = d['out']
    # wall at time t: same self-similar law (r0, w scale with R200m)
    r0t, wt = d['wf'](t)
    z = 1 / a_of_t(t) - 1
    return path_terms(r0t, wt, N=d['N'], K=k * KU)['F'] + (Ez(z)**2 - 1) * 0.5, r0t, wt
for key in [("median", 1.0, 410, 300, None), ("mean", 1.0, 410, 300, None), ("mean", 1.0, 300, 300, None),
            ("median", 2.0, 300, 300, None)]:
    d = store[key]; out = d['out']; ts = out['ts']
    pts = []
    for dt_g in [0.5, 1, 2, 3, 4, 6, 8, 10, 99]:
        tg = min(d['tlab'] + dt_g / TU_GYR, T0 - 0.02)
        if dt_g != 99 and tg >= T0 - 0.02:
            continue
        i = np.argmin(abs(ts - tg)); j = slice(max(i - 15, 0), i + 15)
        Ft, r0t, wt = F_at(d, ts[i])
        pts.append(f"{(ts[i]-d['tlab'])*TU_GYR:4.1f} Gyr (wall {r0t:.0f}+{wt:.0f}): P={out['P'][j].mean()/PI0:.2f} F={Ft:.2f} P/F={out['P'][j].mean()/PI0/Ft:.2f}")
    print(f" {key[0]} z_lab={key[1]} wall(today) {key[2]}+{key[3]}:\n   " + "\n   ".join(pts))

print("\n=== D. Price on the law and lensing (dust mass inside the domain, time-averaged over the last Gyr) ===")
print("  Delta log g = log g_law(g_b + g_dust) - log g_law(g_b): what an observer counting only baryons would see")
for key in [("median", 1.0, 410, 300, None), ("mean", 1.0, 410, 300, None), ("mean", 1.0, 300, 300, None),
            ("median", 2.0, 300, 300, None), ("median", 1.0, 410, 300, 2)]:
    d = store[key]; out = d['out']
    rb = out['rbins']; Md = out['Mdust_prof']
    inter = Interior(N=d['N'], Mb=MB)
    txt = []
    for rr in [10, 30, 100, 250, 400]:
        mdr = np.interp(rr, rb, Md)
        gb = G * MB / (rr + 3.0)**2
        dlg = np.log10(g_law(gb + G * mdr / rr**2) / g_law(gb))
        txt.append(f"r={rr}: M_dust={mdr:.1e} ({100*mdr/inter.M(rr):.0f}% of labelled+baryons), dlog g={dlg:+.3f}")
    Mv27 = Interior(1.21e12, MB)
    txt.append(f"lensing mass M(<300)/M_v27(<300) = {(inter.M(300)+np.interp(300, rb, Md))/Mv27.M(300):.2f}, "
               f"M(<500)/M_v27 = {(inter.M(500)+np.interp(500, rb, Md))/Mv27.M(500):.2f}")
    print(f" {key}:\n   " + "\n   ".join(txt))

print("\n=== E. Where would the wall settle? (wall scaled by s; P(s)/F(s), k = 0.125 / 0.3) ===")
for kind in ["median", "mean"]:
    for (r0, w) in [(410, 300), (300, 300)]:
        line = []
        for s in [0.6, 0.8, 1.0, 1.25]:
            d = one(kind, 1.0, r0 / 360.0, w / 360.0, s=s, nsample=300)
            line.append(f"s={s}: wall {d['r0']:.0f}+{d['w']:.0f}, P={d['P']:.2f}, P/F={d['P']/d['F'][0]:.2f} / {d['P']/d['F'][1]:.2f}")
        print(f" {kind} base {r0}+{w}:\n   " + "\n   ".join(line))
