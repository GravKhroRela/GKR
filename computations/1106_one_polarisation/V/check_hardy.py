"""Sanity check: isolated cored isothermal domain, single stiffness K_u/2, gain = latent heat only.
Critical V should be V_inf * [1 + 4 pi^2/(ln(R/rc)+1.4)^2]^(1/2) (article) -> V_inf for R/rc -> inf."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
SIG, VINF = 248.0, 16.5
def scrit(V, rc, R, N=2000):
    h = R/N; r = (np.arange(N)+0.5)*h; rf = np.arange(1, N+1)*h
    K = SIG**2*VINF**2              # single field: half of the doubled 2 sig^2 Vinf^2
    main = np.zeros(N); w = rf[:-1]**2/h
    main[:-1] += w; main[1:] += w; main[-1] += 2*R**2/h
    S = K*sp.diags([main, -w, -w], [0, 1, -1]).tocsc()
    A = -SIG**2*V**2*(r**2+3*rc**2)/(r**2+rc**2)**2/4
    Vm = sp.diags(A*r**2*h).tocsc()
    mu = spla.eigsh(-Vm, k=1, M=S, which="LA", return_eigenvectors=False)[0]
    return 1/mu
for Rrc in (10, 25, 100, 1e3, 1e5):
    s = scrit(1.0, 1.0, Rrc)
    art = VINF*np.sqrt(1+4*np.pi**2/(np.log(Rrc)+1.4)**2)
    print(f"R/rc={Rrc:8.0f}: V_crit={np.sqrt(s):6.2f}  article formula {art:6.2f}")
