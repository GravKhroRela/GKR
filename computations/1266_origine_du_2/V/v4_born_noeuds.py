# 1266 / V -- v4 : codimension des noeuds et ordre d'annulation ; lecture "probabilite de Born"
# Regle : si Delta s'annule a l'ordre s sur un ensemble de codimension k, P(Delta<e) ~ e^(k/s), rho ~ Delta^(k/s-1),
#         N = xi*rho ~ xi^(k/s)  =>  reponse ~ g_b^(1/(k/s+1)).  Loi profonde (p=1) <=> k = s.
import numpy as np
rng = np.random.default_rng(66)
n = 2_000_000
def iso(n, d=3):
    v = rng.standard_normal((n, d)); return v/np.linalg.norm(v, axis=1)[:, None]
def haar_state(n, N):
    z = rng.standard_normal((n, N)) + 1j*rng.standard_normal((n, N)); return z/np.linalg.norm(z, axis=1)[:, None]
a, b = iso(n), iso(n)
t = np.sum(a*b, axis=1)
cas = {
  "|n.m|            (ligne de noeuds, k=1, s=1)": np.abs(t),
  "(n.m)^2          (ligne, ordre 2 : k=1, s=2)": t**2,
  "(1-n.m)/2 = |<n|m>|^2 qubit (point, k=2, s=2)": (1-t)/2,
  "|n x m|          (deux points, k=2, s=1)": np.sqrt(np.maximum(1-t*t, 0)),
}
for N in (2, 4):
    u, v = haar_state(n, N), haar_state(n, N)
    cas[f"|<a|b>|^2 etats de Haar dans C^{N}"] = np.abs(np.sum(np.conj(u)*v, axis=1))**2
bins = np.linspace(0, 1, 11)
for k, x in cas.items():
    x = x/ x.max()
    e1, e2 = 0.02, 0.1
    expo = np.log(np.mean(x < e2)/np.mean(x < e1))/np.log(e2/e1)
    h, _ = np.histogram(x, bins=bins, density=True)
    print(f"{k:50s} P(x<e)~e^{expo:.2f} -> N~xi^{expo:.2f} -> g_b^(1/{expo+1:.2f}) | dens.: " + " ".join(f"{v:4.2f}" for v in h))
print("\nHaar C^N : |<a|b>|^2 ~ Beta(1,N-1), densite (N-1)(1-x)^(N-2) : rho(0)=N-1 fini pour tout N ; uniforme seulement pour N=2 (CP^1 = S^2).")
for N in (2, 3, 4):
    r0 = N-1; mean = 1/N
    print(f"N={N}: a_sat/a_prof = 2 rho(0) <x> = {2*r0*mean:.4f} ; rho'(0) = {-(N-1)*(N-2)} (non nul => terme g_b ln g_b dans la correction)")
