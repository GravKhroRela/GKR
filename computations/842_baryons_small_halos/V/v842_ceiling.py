"""V-842, reading outside the protocol : M_b(b) capped at f_b M200 (gas completes the stars)."""
import sys; sys.path.insert(0, 'computations/842_baryons_small_halos/V')
import numpy as np, v842 as V
old = V.Mb_of
def Mb_cap(M200, z, model, halo_z=False):
    return min(old(M200, z, 'b', halo_z), V.FB * M200) if model == 'bcap' else old(M200, z, model, halo_z)
V.Mb_of = Mb_cap
ZG = [0, 0.5, 1, 2, 3, 5, 6, 8, 10]
eb = np.array([V.ebar(z, 'bcap')[0] for z in ZG]); o = V.grow(ZG, eb)
s = ("(b) capped at f_b M200 : eps(1e12, z=0) = %+.3f ; ebar = " % V.eps(1e12, 0, 'bcap')[0] + " ".join(f"{x:+.4f}" for x in eb)
     + f"\n  s8r = {o['s8r']:.4f} ; fs8(0,3) = {o[0.3]:.4f} ; fs8(0,5) = {o[0.5]:.4f}")
print(s); open('ceiling.out', 'w').write(s + '\n')
