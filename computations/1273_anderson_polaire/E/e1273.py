# E 1273 — théorème d'Anderson polaire traduit : eps_G des perturbations P1-P4 (theta = 0, nu = 1)
# eps_G = 2 [1 - K(0)] au premier ordre (convention v28, nu = 1/(1+eps/2)).
import numpy as np
from scipy.integrate import quad, dblquad
XM = 1/3
out = []; P = out.append

# P1 : élargissement lorentzien (pôle 1/xi -> Re 1/(xi + i Gamma) = xi/(xi^2+Gamma^2))
def K_P1(G):
    v, _ = quad(lambda x: 3*x*x/(x*x+G*G), 0, XM, epsabs=1e-15, epsrel=1e-13, points=[G])
    return v
P("P1 élargissement : K(0) = 1 - 3G arctan(1/3G) [D dans le modèle] ; eps_G ≈ 3 pi G")
for G in [1e-6, 1e-5, 1e-4, 1e-3]:
    k = K_P1(G); ke = 1 - 3*G*np.arctan(1/(3*G))
    P(f"   G={G:.0e}: K num={k:.14f} exact={ke:.14f} ; eps_G={2*(1-k):.6e} ; 3piG={3*np.pi*G:.6e} ; rapport={2*(1-k)/(3*np.pi*G):.6f}")

# P2 : décalage ±h des pseudo-spins ; à T=0 les couches E<h sont retournées : K(0) = int_h^{1/3} N/xi
def K_P2(h, th=1e-9):
    f = lambda x: 3*0.5*(np.tanh((x+h)/th) + np.tanh((x-h)/th))
    v, _ = quad(f, 0, XM, points=[h], limit=400, epsabs=1e-15, epsrel=1e-13)
    return v
P("P2 décalage h : K(0) = 1 - 3h ; eps_G = 6h [D dans le modèle]")
for h in [1e-6, 1e-5, 1e-4, 1e-3]:
    k = K_P2(h)
    P(f"   h={h:.0e}: K num={k:.14f} 1-3h={1-3*h:.14f} ; eps_G/(6h)={2*(1-k)/(6*h):.8f}")

# P3 : Doppler delta = w (cos a cos th + sin a sin th cos ph) ; xi = |cos th|/3 ; couches avec xi < |delta| retournées
def K_P3(w, a):
    # moyenne sur la sphère : (1/4pi) int dOmega ; N(xi) d xi = 3 xi d xi <-> mesure uniforme en cos th sur [0,1] (xi = ct/3)
    # K(0) = int 3 dxi * <Theta(xi - |delta|)>_phi = int_0^1 d ct * <Theta(ct/3 - |delta|)>_phi  (dxi = dct/3, 3*dxi = dct)
    def inner(ct):
        st = np.sqrt(1-ct*ct); xi = ct/3
        g = lambda ph: 1.0 if xi > abs(w*(np.cos(a)*ct + np.sin(a)*st*np.cos(ph))) else 0.0
        phs = np.linspace(0, 2*np.pi, 4001)[:-1]
        return np.mean([g(p) for p in phs])
    cts = np.linspace(0, 1, 2001)
    vals = np.array([inner(c) for c in cts])
    return np.trapezoid(vals, cts)
def K_P3_fast(w, a, n_ct=20001, n_ph=4000):
    ct = (np.arange(n_ct)+0.5)/n_ct
    ph = (np.arange(n_ph)+0.5)/n_ph*2*np.pi
    CT, PH = np.meshgrid(ct, ph, indexing="ij")
    ST = np.sqrt(1-CT**2)
    d = np.abs(w*(np.cos(a)*CT + np.sin(a)*ST*np.cos(PH)))
    return np.mean(CT/3 > d)
P("P3 Doppler : eps_G ≈ (12/pi) w sin a ; nul au premier ordre pour a = 0 (le long de l'axe) [Ca]")
for w in [1e-4, 1e-3, 1e-2]:
    for a in [0.0, np.pi/4, np.pi/2]:
        k = K_P3_fast(w, a)
        pred = 12/np.pi*w*np.sin(a)
        P(f"   w={w:.0e} a={a:.3f}: eps_G={2*(1-k):.5e} ; (12/pi) w sin a={pred:.5e}" + (f" ; rapport={2*(1-k)/pred:.4f}" if pred > 0 else ""))
P("   a=0 : seuil attendu w = 1/3 (delta = 3 w xi < xi tant que w < 1/3) :")
for w in [0.2, 0.3, 0.34, 0.4]:
    P(f"     w={w}: eps_G={2*(1-K_P3_fast(w,0.0)):.4e}")

# P4 : N = 3 xi (1 + eps xi) ; K(0) = 1 + eps/6 ; eps_G = -eps/3
P("P4 contrôle : eps_G = -eps/3")
for e in [1e-3, 1e-2]:
    v, _ = quad(lambda x: 3*(1+e*x), 0, XM)
    P(f"   eps={e}: eps_G={2*(1-v):.6e} ; -eps/3={-e/3:.6e}")
# exposant 1/(p+1) : N = (p+1) xi^p / xm^(p+1) * (normalisé à int N/xi = 1 -> N = p xi^(p-1)... ) ; critique : 1 - int N/E ~ C y^p
P("   exposant : N(xi) = p * 3^p * xi^p (int N/xi = 1) ; deficit 1 - int N/E ∝ y^p -> q ∝ g_b^{1/(p+1)}")
for p in [0.5, 1.0, 1.5]:
    Nf = lambda x: p*3**p*x**p
    ys = np.array([1e-5, 1e-4])
    dfs = []
    for y in ys:
        v, _ = quad(lambda x: Nf(x)/np.sqrt(x*x+y*y), 0, XM, epsabs=1e-15, epsrel=1e-12, points=[y], limit=400)
        dfs.append(1-v)
    s = np.log(dfs[1]/dfs[0])/np.log(10)
    P(f"   p={p}: pente du déficit = {s:.4f} (attendu {p}) ; réponse q ∝ g_b^{1/(s+1):.4f}")

# bornes |eps_G| <= 1.3e-4
eb = 1.3e-4
P(f"Bornes pour |eps_G| <= {eb} : Gamma_max = {eb/(3*np.pi):.3e} ; h_max = {eb/6:.3e} ; w_max (a = pi/2) = {eb*np.pi/12:.3e} ; (rappel température : theta_max = {eb/(6*np.log(2)):.3e})")
txt = "\n".join(out); print(txt)
open("/home/claude/dossiers/1273_anderson_polaire/E/e1273_out.txt","w").write(txt+"\n")
