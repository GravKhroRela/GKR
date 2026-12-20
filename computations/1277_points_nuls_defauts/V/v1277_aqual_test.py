# v1277_aqual_test.py -- controles du solveur AQUAL profond (v1277_aqual_selle.py)
# 1) masse unique (rapport 1e-8) : on doit trouver |q|q = g_N partout (S = 0 en symetrie spherique)
# 2) deux masses : rapport |S|/|g_N| loin du point-selle, et |q| ~ sqrt(G M a0)/r au loin
import numpy as np
NO_MAIN = True; RETURN_FIELDS = True
exec(open('/home/claude/dossiers/1277_points_nuls_defauts/V/v1277_aqual_selle.py').read())
out = []
def report(ratio, h):
    try:
        r = solve(ratio, h=h, niter=40, verbose=False)
    except IndexError:
        return None
    return r
# test 1 : masse unique -- on contourne la recherche de zero en appelant avec rapport tres petit
import numpy as np
RETURN_FIELDS = True
r = solve(1e-6, h=0.01, niter=40, verbose=False)
Rc, zc, uR, uz, masses = r['Rc'], r['zc'], r['uR'], r['uz'], r['masses']
RR, ZZ = np.meshgrid(Rc, zc, indexing='ij')
gR, gz = gN(RR, ZZ, masses)
sel = (RR < 0.8) & (np.abs(ZZ + 0.5) > 0.1) & (np.abs(ZZ - 0.5) > 0.1) & (np.abs(ZZ) < 0.95)
err = np.hypot(uR - gR, uz - gz)[sel] / np.hypot(gR, gz)[sel]
s = f"test masse unique : |u - g_N|/|g_N| median {np.median(err):.2e}, 95% {np.percentile(err,95):.2e}"
print(s); out.append(s)
for ratio in (0.6, 0.1):
    r = solve(ratio, h=0.01, niter=40, verbose=False)
    Rc, zc, uR, uz, masses = r['Rc'], r['zc'], r['uR'], r['uz'], r['masses']
    RR, ZZ = np.meshgrid(Rc, zc, indexing='ij')
    gR, gz = gN(RR, ZZ, masses)
    SR, Sz = uR - gR, uz - gz
    ratioS = np.hypot(SR, Sz) / np.hypot(gR, gz)
    for (Rp, zp) in [(0.005, 1.5), (0.005, -1.5), (0.5, 0.0), (1.0, 0.0), (0.005, r['zN'])]:
        i = np.argmin(abs(Rc - Rp)); j = np.argmin(abs(zc - zp))
        s = (f"rapport {ratio}: point (R={Rc[i]:.3f}, z={zc[j]:.3f}) : |S|/|g_N| = {ratioS[i,j]:.3f} ; "
             f"S_z = {Sz[i,j]:.3f}, g_Nz = {gz[i,j]:.3f}")
        print(s); out.append(s)
    # champ lointain
    for Rp in (20.0, 100.0):
        i = np.argmin(abs(Rc - Rp)); j = np.argmin(abs(zc))
        qm = np.sqrt(np.hypot(uR[i, j], uz[i, j]))
        s = f"rapport {ratio}: R={Rc[i]:.1f} : |q| r / sqrt(G M a0) = {qm*Rc[i]:.4f}"
        print(s); out.append(s)
    # gradient de S_z le long de l'axe au point-selle newtonien (contribution du rotationnel au tenseur)
    j = np.argmin(abs(zc - r['zN']))
    dSz = (Sz[0, j+2] - Sz[0, j-2]) / (zc[j+2] - zc[j-2])
    s = f"rapport {ratio}: dS_z/dz au selle = {dSz:.3f} ; 2 lam_N = {2*r['lamN']:.3f}"
    print(s); out.append(s)
open('/home/claude/dossiers/1277_points_nuls_defauts/V/v1277_aqual_test_out.txt', 'w').write("\n".join(out) + "\n")
