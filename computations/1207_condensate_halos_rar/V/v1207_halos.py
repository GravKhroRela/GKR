"""V-1207 step 2: Q2 + robustness. Condensate halos (fraction F of a LCDM halo) added to g_N
of the hybrid H1; shift and added dispersion of the RAR expressed in baryonic g_bar."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1207/V")
sys.dont_write_bytecode = True
import v1207_core as C

names, R, gobs, gbar, sobs, tab = C.load_points()
arot0, sint0, lnL0 = C.fit(gbar, gobs, sobs)
print(f"no-halo H1 fit: a_rot={arot0:.4e} ({arot0/C.A0:.3f} a0) sigma_int={sint0:.4f} lnL={lnL0:.2f}  N={len(gobs)}")
gals = sorted(set(names))
low = gbar < 0.1 * C.A0
print(f"points with g_bar<0.1 a0: {low.sum()}  galaxies with such points: {len(set(names[low]))}")


def halo_props(shmr="moster", rng=None, sig_ms=0.0, sig_c=0.0):
    P = {}
    for g in gals:
        Ms = 0.5 * tab[g]["L36"]
        if rng is not None and sig_ms > 0:
            Ms = Ms * 10 ** rng.normal(0, sig_ms)
        if shmr == "moster":
            M200 = C.mh_moster(Ms)
        else:
            M200 = C.mvir_to_m200(C.mh_behroozi(Ms))
        c = C.c200_dm14(M200)
        if rng is not None and sig_c > 0:
            c = c * 10 ** rng.normal(0, sig_c)
        P[g] = dict(Ms=Ms, M200=M200, c=c, rs=C.r200_kpc(M200) / c, Rd=tab[g]["Rdisk"])
    return P


def g_halo(P, profile="nfw"):
    gh = np.empty_like(gbar)
    for i, (g, r) in enumerate(zip(names, R)):
        p = P[g]
        if profile == "nfw":
            M = C.menc_nfw(r, p["M200"], p["c"])
        elif profile == "burkert":
            M = C.menc_burkert(r, p["M200"], p["rs"])
        elif profile == "corenfw":
            rc = 1.75 * 1.68 * p["Rd"]   # Read+16: r_c = 1.75 R_e, R_e = 1.68 R_d
            M = C.menc_corenfw(r, p["M200"], p["c"], rc)
        gh[i] = C.g_of_menc(M, r)
    return gh


def bins_report(x, y, label):
    edges = [-12.5, -11.5, -11.0, -10.5, -10.0, -9.5, -9.0, -8.0]
    lg = np.log10(gbar)
    s = "    " + label + " by log g_bar bin: "
    for a, b in zip(edges[:-1], edges[1:]):
        m = (lg >= a) & (lg < b)
        if m.sum():
            s += f"[{a},{b}):{np.median(y[m]):+.3f} "
    print(s)


def analyse(gh, F, label, refit=True, verbose=True):
    gN = gbar + F * gh
    f = F * gh / gbar
    d = np.log10(C.a_of_gN(gN, arot0) / C.a_of_gN(gbar, arot0))
    r0 = np.log10(gobs / C.a_of_gN(gbar, arot0))
    r1 = np.log10(gobs / C.a_of_gN(gN, arot0))
    out = dict(F=F, f_med=np.median(f), f_med_low=np.median(f[low]), d_med=np.median(d),
               d_med_low=np.median(d[low]), d_std=np.std(d), d_std_low=np.std(d[low]),
               sres0=np.std(r0), sres1=np.std(r1))
    # per-galaxy mean shift scatter (galaxy-to-galaxy component)
    gm = np.array([np.mean(d[names == g]) for g in gals])
    out["d_galstd"] = np.std(gm)
    if refit:
        a1, s1, l1 = C.fit(gN, gobs, sobs)
        out.update(arot1=a1, sint1=s1, dlnL=l1 - lnL0,
                   sadd=np.sqrt(max(s1 ** 2 - sint0 ** 2, 0.0)) * np.sign(s1 - sint0))
        rr = np.log10(gobs / C.a_of_gN(gN, a1))
        out["res_low_refit"] = np.median(rr[low])
        out["res_high_refit"] = np.median(rr[gbar > C.A0])
    if verbose:
        print(f"  [{label}] F={F:4.2f}  f median={out['f_med']:.3f} (g_bar<0.1a0: {out['f_med_low']:.3f})"
              f"  shift median={out['d_med']:+.3f} dex (low: {out['d_med_low']:+.3f})"
              f"  std(shift)={out['d_std']:.3f} (low {out['d_std_low']:.3f}; gal-to-gal {out['d_galstd']:.3f})")
        print(f"      fixed a_rot: rms resid {out['sres0']:.4f} -> {out['sres1']:.4f}")
        if refit:
            print(f"      refit: a_rot={out['arot1']:.3e} ({out['arot1']/C.A0:.3f} a0, x{out['arot1']/arot0:.3f})"
                  f"  sigma_int {sint0:.4f} -> {out['sint1']:.4f}  added (quadr.) {out['sadd']:+.4f} dex"
                  f"  dlnL={out['dlnL']:+.1f}  median resid low/high g_bar after refit {out['res_low_refit']:+.3f}/{out['res_high_refit']:+.3f}")
            bins_report(gbar, np.log10(gobs / C.a_of_gN(gN, out['arot1'])), "refit residual")
        bins_report(gbar, d, "shift (fixed a_rot)")
    return out


print("\n== halo properties (Moster+13, DM14, h=0.7)")
P = halo_props("moster")
lMs = np.log10([P[g]["Ms"] for g in gals])
lMh = np.log10([P[g]["M200"] for g in gals])
cc = np.array([P[g]["c"] for g in gals])
print(f"  log M*: min {lMs.min():.2f} median {np.median(lMs):.2f} max {lMs.max():.2f}")
print(f"  log M200c: min {lMh.min():.2f} median {np.median(lMh):.2f} max {lMh.max():.2f}; c200 median {np.median(cc):.1f}")
print(f"  galaxies with M* < 10^8.3 (below Li&White range) : {(lMs < 8.3).sum()} ; < 10^7.4 (below Baldry ext.): {(lMs < 7.4).sum()}")
for g in ["DDO154", "NGC2403", "NGC3198", "UGC02885", "NGC6503"]:
    if g in P:
        p = P[g]
        print(f"   {g:9s} log M*={np.log10(p['Ms']):.2f} log M200={np.log10(p['M200']):.2f} c={p['c']:.1f} rs={p['rs']:.1f} kpc")

gh_nfw = g_halo(P, "nfw")
print("\n== Q2: Moster + NFW")
res_main = {}
for F in [0.1, 0.3, 1.0]:
    res_main[F] = analyse(gh_nfw, F, "Moster-NFW")
print(f"\n  with cosmic baryon fraction removed (condensate = (1-f_b) M200, f_b={C.FB}):")
analyse(gh_nfw, 1 - C.FB, "Moster-NFW x(1-fb)")

print("\n  F needed for median shift = 0.03 / 0.05 dex (fixed a_rot), Moster-NFW:")
for target in [0.03, 0.05]:
    Fs = C.brentq(lambda F: np.median(np.log10(C.a_of_gN(gbar + F * gh_nfw, arot0) / C.a_of_gN(gbar, arot0))) - target, 1e-4, 5)
    print(f"    target {target}: F = {Fs:.3f}")
for target in [0.03, 0.05]:
    Fs = C.brentq(lambda F: np.std(np.log10(C.a_of_gN(gbar + F * gh_nfw, arot0) / C.a_of_gN(gbar, arot0))) - target, 1e-4, 5)
    print(f"    std(shift) = {target}: F = {Fs:.3f}")

print("\n== robustness 1: Behroozi+13 SHMR (Mvir->M200c), NFW")
PB = halo_props("behroozi")
lMhB = np.log10([PB[g]["M200"] for g in gals])
print(f"  log M200c (Behroozi): median {np.median(lMhB):.2f}  median diff vs Moster {np.median(lMhB-lMh):+.2f} dex (range {np.min(lMhB-lMh):+.2f}..{np.max(lMhB-lMh):+.2f})")
ghB = g_halo(PB, "nfw")
for F in [0.1, 0.3, 1.0]:
    analyse(ghB, F, "Behroozi-NFW")

print("\n== robustness 2: cored halos (same M200)")
ghBu = g_halo(P, "burkert")
ghCN = g_halo(P, "corenfw")
for F in [0.1, 0.3, 1.0]:
    analyse(ghBu, F, "Moster-Burkert(r0=rs)")
for F in [0.1, 0.3, 1.0]:
    analyse(ghCN, F, "Moster-coreNFW(rc=1.75Re)")

print("\n== robustness 3: scatter of SHMR (0.15 dex in M*) and of c (0.11 dex), 10 realisations, NFW")
rng = np.random.default_rng(1207)
for F in [0.3, 1.0]:
    acc = []
    for k in range(10):
        Pk = halo_props("moster", rng=rng, sig_ms=0.15, sig_c=0.11)
        acc.append(analyse(g_halo(Pk, "nfw"), F, "MC", refit=True, verbose=False))
    print(f"  F={F}: shift median {np.mean([a['d_med'] for a in acc]):+.3f}, low {np.mean([a['d_med_low'] for a in acc]):+.3f},"
          f" std(shift) {np.mean([a['d_std'] for a in acc]):.3f}, sigma_int refit {np.mean([a['sint1'] for a in acc]):.4f}"
          f" (added {np.mean([a['sadd'] for a in acc]):+.4f}), dlnL {np.mean([a['dlnL'] for a in acc]):+.1f}")

print("\n== C2 verdict table (Moster-NFW): OUI if |median shift|>0.05 or added dispersion>0.05")
for F, o in res_main.items():
    verdict = "OUI" if (abs(o['d_med']) > 0.05 or o['d_std'] > 0.05 or o['sadd'] > 0.05) else "NON"
    print(f"  F={F}: median {o['d_med']:+.3f}, low {o['d_med_low']:+.3f}, std(shift) {o['d_std']:.3f},"
          f" added sigma_int (refit) {o['sadd']:+.3f}  -> {verdict}")

print("\n== reference: pure Newtonian + full halo (LCDM-like, no rotor modification), sigma_int fitted")
from scipy.optimize import minimize_scalar
for lab, gh in [("Moster-NFW", gh_nfw), ("Behroozi-NFW", ghB), ("Moster-coreNFW", ghCN)]:
    for F in [1.0, 1 - C.FB]:
        r = np.log10(gobs / (gbar + F * gh))
        nll = lambda s: 0.5 * np.sum(r * r / (sobs ** 2 + s ** 2) + np.log(2 * np.pi * (sobs ** 2 + s ** 2)))
        o = minimize_scalar(nll, bounds=(0.01, 0.6), method="bounded")
        print(f"  {lab} F={F:.2f}: median resid {np.median(r):+.3f} (low {np.median(r[low]):+.3f}), sigma_int {o.x:.4f}, dlnL vs H1 no-halo {-o.fun-lnL0:+.1f}")
