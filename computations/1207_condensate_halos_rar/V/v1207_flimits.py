"""V-1207 step 3: largest halo fraction F compatible with 0.03 / 0.05 dex (median shift, std of shift,
and added sigma_int after refit of a_rot), for each SHMR/profile variant."""
import sys
import numpy as np
sys.path.insert(0, "/home/claude/gkr/dossier_1207/V")
sys.dont_write_bytecode = True
import warnings
warnings.filterwarnings("ignore")
import v1207_core as C
exec(open("/home/claude/gkr/dossier_1207/V/v1207_halos.py").read().split('print("\\n== halo properties')[0])
P = halo_props("moster"); PB = halo_props("behroozi")
variants = [("Moster-NFW", g_halo(P, "nfw")), ("Behroozi-NFW", g_halo(PB, "nfw")),
            ("Moster-Burkert", g_halo(P, "burkert")), ("Moster-coreNFW", g_halo(P, "corenfw"))]
for lab, gh in variants:
    med = lambda F: np.median(np.log10(C.a_of_gN(gbar + F * gh, arot0) / C.a_of_gN(gbar, arot0)))
    medlow = lambda F: np.median(np.log10(C.a_of_gN(gbar[low] + F * gh[low], arot0) / C.a_of_gN(gbar[low], arot0)))
    sd = lambda F: np.std(np.log10(C.a_of_gN(gbar + F * gh, arot0) / C.a_of_gN(gbar, arot0)))
    def sadd(F):
        a1, s1, l1 = C.fit(gbar + F * gh, gobs, sobs)
        return np.sqrt(max(s1 ** 2 - sint0 ** 2, 0)), a1, l1 - lnL0
    s = f"  {lab:15s}"
    for t in [0.03, 0.05]:
        s += f" | t={t}: F(median)={C.brentq(lambda F: med(F)-t,1e-4,10):.3f} F(med low)={C.brentq(lambda F: medlow(F)-t,1e-4,10):.3f} F(std)={C.brentq(lambda F: sd(F)-t,1e-4,10):.3f}"
    print(s)
    for F in [0.03, 0.05, 0.2]:
        sa, a1, dl = sadd(F)
        print(f"      F={F}: added sigma_int after refit {sa:.4f}, a_rot refit {a1/C.A0:.3f} a0 (x{a1/arot0:.3f}), dlnL {dl:+.1f}")
