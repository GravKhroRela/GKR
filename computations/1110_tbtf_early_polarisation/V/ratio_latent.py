"""Ratio of the latent-heat force sigma*^2 |dlam/dr| (potential -sigma*^2 lam in eq:gp) to the Newtonian field,
for the LCDM NFW charge at polarisation (u minimised at K_u, relaxed penalty), before any rearrangement."""
from common import *
for (V0, z) in ((30, 4.0), (40, 4.0), (40, 2.0), (60, 3.0)):
    M = hist_fakhouri(M200_of_Vmax(V0))(z)
    p, r200, c = nfw_at(M, z); R = edge(p, z); o = make(p, R, z, 400)
    f, u = o.minimise(K_U); lam = np.sin(np.pi * np.append(u, 0) / 2)**2
    dl = np.gradient(lam, o.r); g = o.q
    out = []
    for x in (0.3, 1, 2, 5, 10):
        i = np.searchsorted(o.r, x); out.append(f"r={x}: lam={lam[i]:.2f} F_lat={SIGS**2*abs(dl[i]):7.0f} g={g[i]:6.0f} ratio={SIGS**2*abs(dl[i])/g[i]:5.1f}")
    k = np.argmax(SIGS**2 * np.abs(dl) / np.maximum(g, 1e-9))
    print(f"V0={V0} z={z} M={M:.2e} R_edge={R:.1f} Ksp/Ku={o.K_spont()/K_U:.2f} | max ratio {SIGS**2*abs(dl[k])/g[k]:.1f} at r={o.r[k]:.1f} kpc (lam={lam[k]:.2f})\n   " + "\n   ".join(out))
