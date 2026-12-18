"""Q1-Q2: Gauss counting and the 1/k^2 cost on a lattice.
 - Link field E = -D phi with lattice Poisson Delta phi = n - nbar (periodic box, neutralising background).
 - Flux of E out of any box = -(Q_enc - nbar*V_box): states with 2 and 4 charges are distinguished.
 - Parseval: (1/2) sum_links E^2 = (1/2) sum_k |n_k|^2 / khat^2   (coefficient 1/khat^2 -> 1/k^2)
 - Helmholtz: adding any divergence-free link field leaves the flux unchanged and raises the energy.
 - Integer (U(1) rotor, L in Z) vs Z2 link variables: integer flux counts Q, Z2 flux counts Q mod 2.
 - Site-local model (charges carried by sites, finite range couplings): K(k) bounded at k->0.
"""
import numpy as np
rng = np.random.default_rng(7)
N = 24
out = []; P = out.append

k1 = 2*np.pi*np.fft.fftfreq(N)
KX, KY, KZ = np.meshgrid(k1, k1, k1, indexing='ij')
khat2 = 4*(np.sin(KX/2)**2 + np.sin(KY/2)**2 + np.sin(KZ/2)**2)

def solve_links(n):
    nk = np.fft.fftn(n - n.mean())
    phik = np.zeros_like(nk); m = khat2 > 0
    phik[m] = -nk[m]/khat2[m]          # Delta_lat phi = n - nbar
    phi = np.real(np.fft.ifftn(phik))
    E = [-(np.roll(phi, -1, axis=a) - phi) for a in range(3)]   # E_a(x) on link x -> x+e_a
    return phi, E

def box_flux(E, lo, hi):
    """outward flux of link field through the surface of box [lo,hi)^3 (sites)"""
    f = 0.0
    sl = slice(lo, hi)
    for a in range(3):
        idx_out = [sl, sl, sl]; idx_out[a] = hi-1          # links from inside site hi-1 to hi
        idx_in = [sl, sl, sl]; idx_in[a] = lo-1            # links from lo-1 to lo (pointing inward)
        f += E[a][tuple(idx_out)].sum() - E[a][tuple(idx_in)].sum()
    return f

def divergence(E):
    return sum(E[a] - np.roll(E[a], 1, axis=a) for a in range(3))

lo, hi = 6, 14
V = (hi-lo)**3
P("Lattice N=%d, box [%d,%d)^3 (V=%d sites)" % (N, lo, hi, V))
configs = {
  'A (2 charges)': [(8, 8, 8), (11, 12, 9)],
  'B (4 charges)': [(8, 8, 8), (11, 12, 9), (9, 13, 12), (12, 7, 10)],
  'B2 (4 charges, other placement)': [(7, 7, 7), (12, 12, 12), (7, 12, 7), (12, 7, 12)],
}
for name, pos in configs.items():
    n = np.zeros((N, N, N))
    for p in pos: n[p] += 1
    # compensating charges outside the box so that only the inside differs
    n[(20, 20, 20)] += 1; n[(2, 20, 3)] += 1
    phi, E = solve_links(n)
    Qin = n[lo:hi, lo:hi, lo:hi].sum()
    fl = box_flux(E, lo, hi)
    P(f"  {name:34s} Q_enc={Qin:.0f}  flux={fl:+.10f}  -(Q_enc - nbar V)={-(Qin - n.mean()*V):+.10f}"
      f"   max|div E + (n-nbar)|={np.abs(divergence(E) + n - n.mean()).max():.1e}")
    # Parseval
    Elink = 0.5*sum((Ea**2).sum() for Ea in E)
    nk = np.fft.fftn(n - n.mean()); m = khat2 > 0
    Ek = 0.5*(np.abs(nk[m])**2/khat2[m]).sum()/N**3
    # Helmholtz: add a random divergence-free link field (lattice curl of random A)
    A = [rng.normal(size=(N, N, N)) for _ in range(3)]
    def curl(A):
        # B on links: B_a(x) = sum eps_abc (A_c(x) - A_c(x-e_b))
        B = []
        for a in range(3):
            b, c = (a+1) % 3, (a+2) % 3
            # backward differences: div B = sum eps_abc (1-T_a)(1-T_b) A_c = 0 identically
            B.append((A[c] - np.roll(A[c], 1, axis=b)) - (A[b] - np.roll(A[b], 1, axis=c)))
        return B
    Bc = curl(A)
    # place curl so that it is a link field with zero lattice divergence: check
    E2 = [E[a] + 0.3*Bc[a] for a in range(3)]
    dv = np.abs(divergence(Bc)).max()
    P(f"      energy links={Elink:.10f}  Parseval sum_k |n_k|^2/(2 khat^2)={Ek:.10f};"
      f" +curl field: |div curl|max={dv:.1e}, flux={box_flux(E2, lo, hi):+.10f}, energy={0.5*sum((x**2).sum() for x in E2):.4f} (higher)")

# integer (U(1) rotor) link fluxes: build an integer solution of div L = -(n - n_sink) with strings to a sink
P("\nInteger link variables (rotor angular momenta L in Z) vs Z2 reduction (convention div L = +n, flux outward):")
def string_solution(pos, sink=(0, 0, 0)):
    L = [np.zeros((N, N, N), dtype=int) for _ in range(3)]
    for p in pos:
        x = list(p)
        # walk from charge to sink along axes; each step carries one unit of flux pointing away from the charge
        for a in range(3):
            while x[a] != sink[a]:
                if x[a] > sink[a]:
                    L[a][tuple(x[:a] + [x[a]-1] + x[a+1:])] -= 1  # link x-e_a -> x, flux toward -a
                    x[a] -= 1
                else:
                    L[a][tuple(x)] += 1
                    x[a] += 1
    return L
for name, pos in configs.items():
    n = np.zeros((N, N, N), dtype=int)
    for p in pos: n[p] += 1
    L = string_solution(pos)
    n_sink = np.zeros_like(n); n_sink[0, 0, 0] = len(pos)
    div = sum(L[a] - np.roll(L[a], 1, axis=a) for a in range(3))
    okG = np.array_equal(div, n - n_sink)
    fl = int(round(box_flux([x.astype(float) for x in L], lo, hi)))
    flZ2 = sum(int(x) for x in [box_flux([np.mod(x, 2).astype(float) for x in L], lo, hi)]) % 2
    P(f"  {name:34s} Gauss law exact: {okG}; integer outward flux = {fl:+d}; Z2 flux (mod 2) = {flZ2}")
P("  -> integer flux distinguishes 2 from 4; Z2 flux gives 0 for both (only parity), as found for R57.")

# site-local model
P("\nSite-local energy E = sum_x [a n_x^2 + b sum_nn n_x n_y]: K(k) = 2a + 2b sum_i cos k_i (bounded)")
for kk in [1e-3, 1e-2, 0.1, 1.0]:
    a, b = 1.0, -0.1
    K = 2*a + 2*b*(2 + np.cos(kk))
    P(f"  k={kk:6g}: K_local={K:.6f}   K_Gauss=1/khat^2={1/(4*np.sin(kk/2)**2):.6e}   1/k^2={1/kk**2:.6e}")
open('/home/claude/gkr/dossier_1200/V/q1q2_gauss_lattice_output.txt', 'w').write("\n".join(out) + "\n")
print("\n".join(out))
