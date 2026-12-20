#!/usr/bin/env python3
# 1259 / V : tests chiffrés des dictionnaires GKR <-> BCS (P1..P5 de PROPOSITIONS.md)
# Lancer : python3 -I -B v1_dictionnaires.py > v1_out.txt
import itertools, math
import numpy as np

# ---------------- constantes SI ----------------
c = 2.99792458e8; G = 6.674e-11; hbar = 1.054571817e-34; eV = 1.602176634e-19
kpc = 3.0857e19; Mpc = 1e3*kpc; Msun = 1.989e30
zeta3 = 1.2020569031595942
H0 = 67.4e3/Mpc
a0 = 1.132e-10
sig = 248e3; sig2 = sig**2
Ku = 4e29
Pi0 = 3.45e-15
eps_L = 5.50e-10
alpha = 3e-6; lam_kh = alpha/(1-2*alpha)
m = 1.0*eV/c**2                      # m c^2 = 1 eV (décision de l'auteur)
rho_crit = 3*H0**2/(8*math.pi*G)
rho_nais = Pi0/sig2
ell = math.sqrt(Ku/Pi0)
kwin = (0.125, 0.42)
ell_win = (ell*math.sqrt(kwin[0]), ell*math.sqrt(kwin[1]))

def pr(*a): print(*a)
pr("=== 0. Grandeurs GKR de référence ===")
pr(f"rho_crit = {rho_crit:.4e} kg/m3 ; rho_nais = Pi0/sig*^2 = {rho_nais:.4e} = {rho_nais/rho_crit:.3f} rho_crit")
pr(f"ell = sqrt(Ku/Pi0) = {ell/kpc:.2f} kpc ; fenêtre 1247 : {ell_win[0]/kpc:.1f}-{ell_win[1]/kpc:.1f} kpc")
pr(f"Pi0/(rho_crit c^2) = {Pi0/(rho_crit*c**2):.4e} ; 1.5*lam_kh = {1.5*lam_kh:.4e}  (Pi0 fixé par alpha et H)")
pr(f"Pi0/(a0^2/4piG) = {Pi0/(a0**2/(4*math.pi*G)):.4e}")
pr(f"sig*^2/c^2 = {sig2/c**2:.4e} ; 1.5 lam_kh/(rho_nais/rho_crit) = {1.5*lam_kh/(rho_nais/rho_crit):.4e}  (=> '6,6' n'est que 1,5 lam_kh c^2/sig*^2)")
Vinf = math.sqrt(2*G*Ku/(math.pi*sig2))
pr(f"V_inf = {Vinf/1e3:.2f} km/s ; sig*^4/(4piG Ku) = {sig2**2/(4*math.pi*G*Ku):.3f}")
pr(f"ell*H0/sig* = {ell*H0/sig:.4f}  (1243 : c'est Ku réécrit tant que rien ne fixe ce nombre)")

# ---------------- P1 : Clogston prolongé — lois d'échelle ----------------
pr("\n=== P1. Clogston prolongé : lois d'échelle en densité ===")
# Gaz de Fermi libre de masse mf, densité n : N_f = mf kF/(2 pi^2 hbar^2) par spin.
# Pauli : E_P = N_f h^2 (chi=2 N_f mu^2) ; condensation : E_c = N_f Delta^2/2.
# Rapport E_c/E_P = Delta^2/(2h^2) : indépendant de n à (Delta, h) fixés.
# GKR : gain/coût = sig*^2 rho/(Pi0/2) prop. à rho.
for name, expo_gain, expo_cost in [("BCS faible (Delta,h fixés)", 1/3, 1/3),
                                   ("GKR", 1.0, 0.0)]:
    pr(f"  {name:28s}: gain ~ rho^{expo_gain:.3f}, coût ~ rho^{expo_cost:.3f}, rapport ~ rho^{expo_gain-expo_cost:.3f}")
# Lois de gap connues -> exposant de la condensation par unité de masse f_c/rho
# f_c = N_f Delta^2/2 ~ rho^{1/3} Delta^2 ; f_c/rho ~ rho^{-2/3} Delta^2
laws = {"couplage faible, a fixé (Delta ~ E_F e^{-pi/2kF|a|})": None,
        "unitarité (Delta = 0,46 E_F ~ rho^{2/3})": 2/3,
        "Delta ~ p_F (exigé par sig* constant, P3)": 1/3,
        "côté BEC (f_c/n -> E_b/2)": "const"}
for k, v in laws.items():
    if v is None:
        pr(f"  {k}: f_c/rho non puissance (exponentielle en rho^-1/3)")
    elif v == "const":
        pr(f"  {k}: f_c/rho = E_b/(2 m_f) constant  -> seul régime où sig*^2 constant est naturel")
    else:
        pr(f"  {k}: f_c/rho ~ rho^{(-2/3+2*v):+.3f}")
pr("  Pauli des porteurs côté BEC : susceptibilité de spin à T=0 ~ exp(-E_b/2kT) -> 0 : Pi0 ne peut pas être leur énergie de Pauli.")

# ---------------- P2 : condensat du vide, xi = C hbar v/Delta_v, Delta_v = g hbar H ----------------
pr("\n=== P2. Condensat du vide : ell_pred = (C/g) v / H0 ===")
Cset = {"1/pi (Pippard)": 1/math.pi,
        "1/(2pi*1.764) (xi0 3He)": 1/(2*math.pi*1.764),
        "sqrt(7z3/20)/(2pi*1.764) (xi_GL)": math.sqrt(7*zeta3/20)/(2*math.pi*1.764),
        "1/sqrt2 (cicatrisation)": 1/math.sqrt(2),
        "1": 1.0}
gset = {"1": 1.0, "3/2": 1.5, "3 (K=3H)": 3.0, "2pi": 2*math.pi, "3*1.764": 3*1.764}
vset = {"c": c, "sig*": sig, "sig*/sqrt2": sig/math.sqrt(2), "V_inf": Vinf,
        "a0/H0": a0/H0, "sqrt3 sig*/2": math.sqrt(3)*sig/2}
rows = []
for (cn, cv), (gn, gv), (vn, vv) in itertools.product(Cset.items(), gset.items(), vset.items()):
    lp = cv/gv*vv/H0
    rows.append((cn, gn, vn, lp))
nP2 = len(rows)
inwin = [r for r in rows if ell_win[0] <= r[3] <= ell_win[1]]
near349 = [r for r in rows if abs(math.log(r[3]/ell)) < math.log(1.15)]
pr(f"  combinaisons essayées : {nP2} (5 C x 5 g x 6 v)")
pr(f"  dans la fenêtre 123-226 kpc : {len(inwin)} ; à ±15 % de 349 kpc : {len(near349)}")
for r in sorted(rows, key=lambda r: abs(math.log(r[3]/ell)))[:12]:
    tag = "FEN" if ell_win[0] <= r[3] <= ell_win[1] else ""
    pr(f"    C={r[0]:34s} g={r[1]:8s} v={r[2]:12s} ell={r[3]/kpc:10.1f} kpc {tag}")
for vn in vset:
    sub = [r[3] for r in rows if r[2] == vn]
    pr(f"  v={vn:12s}: ell de {min(sub)/kpc:.3g} à {max(sub)/kpc:.3g} kpc")
pr(f"  v=c : facteur manquant min = {min(r[3] for r in rows if r[2]=='c')/ell:.0f}")
# dispersion en log de la grille (largeur de la loi 'au hasard')
logs = np.log10([r[3]/kpc for r in rows])
pr(f"  grille : log10(ell/kpc) de {logs.min():.2f} à {logs.max():.2f}, écart-type {logs.std():.2f}")
# Delta_v requis pour v=c
for C in (1/math.pi, 1/(2*math.pi*1.764)):
    Dv = C*hbar*c/ell
    pr(f"  v=c, C={C:.4f}: Delta_v = {Dv/eV:.3e} eV = {Dv/(hbar*H0):.0f} hbar H0 ; N_v(0) = 2Pi0/Delta_v^2 = {2*Pi0/Dv**2:.3e} /(J m3)")

# ---------------- P3 : porteurs BCS (m c^2 = 1 eV) ----------------
pr("\n=== P3. Porteurs en BCS de couplage faible, m c^2 = 1 eV ===")
Mb = 6e10*Msun
Vf = (G*Mb*a0)**0.25
dens = {"rho_nais": rho_nais}
for rk in (8, 50, 172.5):
    dens[f"loi profonde r={rk} kpc"] = Vf**2/(4*math.pi*G*(rk*kpc)**2)
pr(f"  V_f (M_b=6e10) = {Vf/1e3:.1f} km/s")
for k, rho in dens.items():
    n = rho/m
    kF = (3*math.pi**2*n)**(1/3)
    vF = hbar*kF/m
    EF = 0.5*m*vF**2
    Nf = m*kF/(2*math.pi**2*hbar**2)
    Delta = (2/math.sqrt(3))*sig*m*vF          # sig* = (sqrt3/2) Delta/p_F
    xi0 = hbar*vF/(math.pi*Delta)
    Tc = Delta/1.764
    xi03 = hbar*vF/(2*math.pi*Tc)
    Kgl = 7*zeta3/60*Nf*xi03**2               # 3He faible, unités 1/(J m)
    Ku_map = 2*Kgl*Delta**2                    # u <-> A/Delta
    Kphase = hbar**2*n/(4*m)
    pr(f"  [{k}] rho={rho:.3e} n={n:.3e} m^-3 vF={vF/1e3:.1f} km/s EF={EF/eV:.3e} eV Delta={Delta/eV:.3e} eV Delta/EF={Delta/EF:.3f}")
    pr(f"      xi0=hbar vF/(pi Delta)={xi0:.3e} m (ell/xi0={ell/xi0:.2e}) ; 2 K_GL Delta^2={Ku_map:.3e} J/m ; hbar^2 n/4m={Kphase:.3e} J/m ; Ku/(hbar^2 n/4m)={Ku/Kphase:.2e}")
pr(f"  hbar/(m c) = {hbar/(m*c):.3e} m")
pr(f"  Masse qui donnerait hbar^2 rho_nais/(4 m^2) = Ku : m c^2 = {hbar*math.sqrt(rho_nais/(4*Ku))*c**2/eV:.3e} eV")
heff = m*math.sqrt(4*Ku/rho_nais)
pr(f"  hbar_eff qui donnerait Ku à m=1 eV, rho_nais : hbar_eff/hbar = {heff/hbar:.3e} ; comparer |eta|m/hbar = 5,379e22 : rapport {heff/hbar/5.379e22:.0f}")

# ---------------- P4 : côté BEC ----------------
pr("\n=== P4. Côté BEC : sig*^2 <-> E_b/m (par unité de masse), constituants m_f = m/2 ===")
Eb = m*sig2
mf = m/2
apair = hbar/math.sqrt(mf*Eb)
pr(f"  E_b = m sig*^2 = {Eb/eV:.3e} eV ; taille de paire a = {apair:.3e} m = {apair/(hbar/(m*c)):.1f} hbar/mc")
for k, rho in dens.items():
    nf = 2*rho/m
    kF = (3*math.pi**2*nf)**(1/3)
    pr(f"  [{k}] k_F a = {kF*apair:.3f} ; 1/(k_F a) = {1/(kF*apair):.3f} ; espacement des paires / a = {(rho/m)**(-1/3)/apair:.2f}")
# dépendance en m : k_F a ~ m^{-4/3} à rho fixé
for mc2 in (0.1, 0.3, 1, 3, 10):
    mm = mc2*eV/c**2
    a_ = hbar/math.sqrt(mm/2*mm*sig2); kF_ = (3*math.pi**2*2*rho_nais/mm)**(1/3)
    pr(f"    m c^2={mc2:5.1f} eV : k_F a(rho_nais) = {kF_*a_:.3f}")
# masse qui mettrait 1/(kF a)=0 n'existe pas (kF a fini) ; masse pour kF a = 1 :
# kF a = (3pi^2 2 rho/m)^{1/3} * sqrt2 hbar/(m sig) -> m^{-4/3}
k1 = (3*math.pi**2*2*rho_nais/m)**(1/3)*apair
m_kFa1 = m*k1**(3/4)
pr(f"  m c^2 pour k_F a = 1 à rho_nais : {m_kFa1*c**2/eV:.3f} eV (relation m <-> sig*, Pi0 ; pas une dérivation : m est posé)")

# ---------------- P5 : paramètre d'ordre tensoriel, anisotropie de gradient ----------------
pr("\n=== P5. ³He : anisotropie de la raideur (K1=K2=K3=1, couplage faible) ===")
def fgrad(A0, grad_dir):
    # A_{alpha i}(x) = Delta(x) A0 ; Delta varie le long de grad_dir (vecteur unitaire)
    # A_{alpha i, j} = A0_{alpha i} g_j
    g = np.asarray(grad_dir, float)
    D = np.einsum('ai,j->aij', A0, g)
    K1 = np.einsum('aij,aij->', D.conj(), D).real
    K2 = np.einsum('aii,akk->', D.conj(), D).real
    K3 = np.einsum('aij,aji->', D.conj(), D).real
    return K1 + K2 + K3
z = np.array([0, 0, 1.]); x = np.array([1., 0, 0])
d = np.array([0, 0, 1.])
phases = {
    "polaire (axe orbital = q^)": np.outer(d, z),
    "A (l^ = q^, m+in dans le plan)": np.outer(d, x + 1j*np.array([0, 1., 0])) / math.sqrt(2),
    "B (isotrope)": np.eye(3)/math.sqrt(3),
}
for k, A0 in phases.items():
    KL = fgrad(A0, z); KT = fgrad(A0, x)
    pr(f"  {k:32s}: K_long(le long de q^)={KL:.4f} K_trans={KT:.4f}  k_perp = K_trans/K_long - 1 = {KT/KL-1:+.4f}")
# superflux dans A : phase exp(i phi) -> même structure => rho_s,par/rho_s,perp
A0 = phases["A (l^ = q^, m+in dans le plan)"]
pr(f"  contrôle : phase A, rho_s(par l^)/rho_s(perp l^) près de Tc = {fgrad(A0, z)/fgrad(A0, x):.4f} (valeur connue 1/2)")
pr("  1255 demande k_perp >= 0,23-0,29.")
# quartique faible
b = np.array([-1, 2, 2, 2, -2.])
b12 = b[0]+b[1]; b345 = b[2]+b[3]+b[4]; b245 = b[1]+b[3]+b[4]
pr(f"  quartiques (unités beta0) : beta_B = b12 + b345/3 = {b12+b345/3:.4f} ; beta_A = b245 = {b245:.4f} ; polaire = b12+b345 = {b12+b345:.4f}  (toutes > 0 : transitions continues)")
pr("  GKR : beta/2 = -(Pi0 + q^2/8piG) < 0 (premier ordre) -> pas un coefficient BCS de couplage faible.")

# ---------------- anti-numérologie globale ----------------
pr("\n=== Q4. Anti-numérologie : grille aléatoire de monômes ===")
# On tire des monômes c^a G^b hbar^c H0^d m^e sig*^f a0^g * nombre BCS, dimension longueur.
# Résolution exacte : on parcourt les exposants entiers et demi-entiers petits et garde ceux de dimension L.
# dimensions (M, L, T) :
dims = {"c": (0, 1, -1), "G": (-1, 3, -2), "hbar": (1, 2, -1), "H0": (0, 0, -1),
        "m": (1, 0, 0), "sig": (0, 1, -1), "a0": (0, 1, -2)}
vals = {"c": c, "G": G, "hbar": hbar, "H0": H0, "m": m, "sig": sig, "a0": a0}
names = list(dims)
ex = [-2, -1, -0.5, 0, 0.5, 1, 2]
nums = [1, 1/math.pi, 1/(2*math.pi*1.764), 1/1.764, 2, 1/2, 3, 1/3, math.pi, 7*zeta3/20]
lengths = []
for e in itertools.product(ex, repeat=len(names)):
    M = sum(e[i]*dims[n][0] for i, n in enumerate(names))
    L = sum(e[i]*dims[n][1] for i, n in enumerate(names))
    T = sum(e[i]*dims[n][2] for i, n in enumerate(names))
    if abs(M) < 1e-12 and abs(L-1) < 1e-12 and abs(T) < 1e-12:
        v = math.prod(vals[n]**e[i] for i, n in enumerate(names))
        lengths.append((e, v))
pr(f"  monômes de dimension longueur (exposants dans {ex}) : {len(lengths)}")
allv = np.array([v*k for (_, v) in lengths for k in nums])
pr(f"  avec {len(nums)} préfacteurs : {allv.size} candidats ; log10(L/kpc) médiane {np.median(np.log10(allv/kpc)):.1f}")
fw = np.mean((allv >= ell_win[0]) & (allv <= ell_win[1]))
f15 = np.mean(np.abs(np.log(allv/ell)) < math.log(1.15))
pr(f"  fraction dans la fenêtre 123-226 kpc : {fw:.4f} ; à ±15 % de 349 kpc : {f15:.4f}")
# restreint aux monômes 'galactiques' (entre 1 kpc et 1 Gpc), pour une probabilité conditionnelle honnête
gal = allv[(allv > kpc) & (allv < 1e6*kpc)]
pr(f"  parmi les {gal.size} candidats entre 1 kpc et 1 Gpc : fenêtre {np.mean((gal>=ell_win[0])&(gal<=ell_win[1])):.3f} ; ±15 % de 349 : {np.mean(np.abs(np.log(gal/ell))<math.log(1.15)):.3f}")
# monômes sans hbar ni m (les seuls que la GKR macroscopique contient)
mac = [(e, v) for (e, v) in lengths if e[names.index('hbar')] == 0 and e[names.index('m')] == 0]
pr(f"  monômes sans hbar ni m : {len(mac)} ; exemples proches de 349 kpc :")
cand = sorted(((e, v*k, k) for (e, v) in mac for k in nums), key=lambda t: abs(math.log(t[1]/ell)))[:8]
for e, v, k in cand:
    s = " ".join(f"{n}^{x:g}" for n, x in zip(names, e) if x != 0)
    pr(f"    {k:.4f} x {s:40s} = {v/kpc:9.1f} kpc")
